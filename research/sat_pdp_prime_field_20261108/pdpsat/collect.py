"""Faster relation collection for m = 2, and a way to compare the speed-ups fairly.

Index calculus spends nearly all its time asking the SAT solver for
decompositions R = +-P_1 +- P_2 of random targets R = a G + b Q. This module
keeps the pipeline of index_calculus.py and changes how the solver is used:

* batching      k targets share one formula (batch.py), one solver call;
* harvesting    after a SAT answer the solver keeps going under blocking
                clauses until UNSAT, so every decomposition becomes a relation;
* early stop    after every `check_every` new relations the linear system is
                solved, and collection stops as soon as k is determined, rather
                than after |F| + 1 + extra relations;
* budgets       a decomposition gets a conflict budget (interruptible backends,
                default glucose4) or a wall-time budget (any backend, by running
                the solve in a forked child process that is killed at the
                deadline); on exhaustion the target is abandoned.

`collect()` runs the whole collection and returns a statistics dict;
`compare()` runs several named configurations on the same curve, the same Q
and the same random walk, and prints one line each. Every relation is checked
by point arithmetic before it is used and the recovered k is checked against Q.

The named modes (see MODES) fix batch_size, harvest_all and early_stop;
"custom" takes those from the keyword arguments instead.

The budget rule used by the "budget" mode: solve 4 random SAT targets of the
same size with glucose4 and no limit, take the median conflict count, and
allow 2x that (at least 100) per decomposition. See calibrate_budget().
"""

from __future__ import annotations

import multiprocessing
import statistics
import time
from dataclasses import dataclass, field
from typing import Callable

from .batch import encode_batch
from .ecc import Curve, Point, factor_base
from .encode import Options, encode
from .linalg import solve_mod_prime
from .rng import Rng
from .solve import INCREMENTAL, INTERRUPTIBLE, make_solver
from .truth import signed_decomposition

MAX_RETRIES = 5

# mode -> (batch_size, harvest_all, early_stop)
MODES: dict[str, tuple[int, bool, bool]] = {
    "baseline": (1, False, False),
    "early-stop": (1, False, True),
    "harvest": (1, True, False),
    "batch4": (4, False, False),
    "batch8": (8, False, False),
    "budget": (1, False, False),
    "all": (4, True, True),
}
CONFIG_NAMES = list(MODES)

Solution = tuple[int, tuple[int, ...]]  # (index of the target in the call, (x1, x2))


class _Single:
    """encode() seen through the same interface as a BatchEncoding with one target."""

    def __init__(self, E: Curve, R: Point, ell: int, options: Options) -> None:
        self.enc = encode(E, R, ell, 2, options)
        self.cnf = self.enc.cnf

    def decode(self, model: set[int]) -> Solution:
        return 0, self.enc.decode(model)

    def block(self, j: int, xs: tuple[int, ...]) -> list[int]:
        return self.enc.block(xs)


def build_problem(E: Curve, Rs: list[Point], ell: int, options: Options):
    return _Single(E, Rs[0], ell, options) if len(Rs) == 1 else encode_batch(E, Rs, ell, options)


def _search(problem, solver: str, harvest: bool, conflict_budget: int | None,
            verify: Callable[[Solution], bool], emit: Callable[[Solution, int], None]) -> tuple[str, int]:
    """Solve; call emit(solution, conflicts_so_far) for each genuine solution.

    Stops at the first genuine solution, or with `harvest` continues under blocking
    clauses. Returns (status, conflicts) with status "sat" (stopped at the first
    solution), "unsat" (search space exhausted) or "budget" (conflict budget used up).
    The budget is for the whole call, shared by all its solves.
    """
    if solver not in INCREMENTAL:
        raise ValueError(f"solver {solver!r} is not incremental")
    if conflict_budget is not None and solver not in INTERRUPTIBLE:
        raise ValueError(f"a conflict budget needs an interruptible backend, not {solver!r}")
    s = make_solver(solver, problem.cnf.clauses, None)
    conflicts, status = 0, "unsat"
    try:
        while True:
            if conflict_budget is None:
                ok = s.solve()
            else:
                left = conflict_budget - conflicts
                if left <= 0:
                    status = "budget"
                    break
                s.conf_budget(left)
                ok = s.solve_limited()
            conflicts = (s.accum_stats() or {}).get("conflicts", 0)
            if ok is None:
                status = "budget"
                break
            if not ok:
                break
            sol = problem.decode({lit for lit in s.get_model() if lit > 0})
            s.add_clause(problem.block(*sol))
            if verify(sol):
                emit(sol, conflicts)
                if not harvest:
                    status = "sat"
                    break
    finally:
        s.delete()
    return status, conflicts


@dataclass
class Outcome:
    """What one decomposition call produced."""
    solutions: list[Solution] = field(default_factory=list)
    status: str = "unsat"  # "sat", "unsat", "budget" (conflicts) or "timeout" (wall time)
    conflicts: int = 0
    first_time: float | None = None  # seconds from the start of the solve to the first solution
    total_time: float = 0.0
    first_conflicts: int = 0


def _decompose(problem, solver: str, harvest: bool, conflict_budget: int | None,
               time_budget: float | None, verify: Callable[[Solution], bool]) -> Outcome:
    out = Outcome()
    t0 = time.perf_counter()

    def note(sol: Solution, conflicts: int) -> None:
        out.solutions.append(sol)
        out.conflicts = conflicts
        if out.first_time is None:
            out.first_time, out.first_conflicts = time.perf_counter() - t0, conflicts

    if time_budget is None:
        out.status, out.conflicts = _search(problem, solver, harvest, conflict_budget, verify, note)
    else:
        # A forked child runs the solver and reports each solution as it is found;
        # the parent kills it at the deadline. Conflicts of a killed child are known
        # only up to its last reported solution.
        ctx = multiprocessing.get_context("fork")
        recv, send = ctx.Pipe(duplex=False)

        def child() -> None:
            recv.close()
            st, c = _search(problem, solver, harvest, conflict_budget, verify,
                            lambda sol, conf: send.send(("sol", sol, conf)))
            send.send(("done", st, c))
            send.close()

        proc = ctx.Process(target=child, daemon=True)
        proc.start()
        send.close()
        deadline = t0 + time_budget
        out.status = "timeout"
        try:
            while True:
                remaining = deadline - time.perf_counter()
                if remaining <= 0 or not recv.poll(remaining):
                    break
                try:
                    msg = recv.recv()
                except EOFError:  # the child died without a word
                    break
                if msg[0] == "sol":
                    note(msg[1], msg[2])
                else:
                    out.status, out.conflicts = msg[1], msg[2]
                    break
        finally:
            if proc.is_alive():
                proc.kill()
            proc.join()
            recv.close()
    out.total_time = time.perf_counter() - t0
    return out


def calibrate_budget(E: Curve, N: int, G: Point, Q: Point, ell: int, options: Options, rng: Rng,
                     solver: str = "glucose4", samples: int = 4, factor: float = 2.0) -> tuple[int, list[int]]:
    """Conflict budget = factor x the median conflict count of `samples` SAT targets (at least 100).

    Random targets R = a G + b Q are tried one at a time with no limit; those with no
    decomposition are skipped (they are what the budget is meant to cut short).
    Returns (budget, the observed conflict counts).
    """
    seen: list[int] = []
    for _ in range(50 * samples):
        if len(seen) == samples:
            break
        R = E.add(E.mul(rng.between(1, N - 1), G), E.mul(rng.between(1, N - 1), Q))
        if R is None or R[1] == 0:
            continue
        out = _decompose(build_problem(E, [R], ell, options), solver, False, None, None,
                         lambda sol: signed_decomposition(E, R, sol[1]) is not None)
        if out.solutions:
            seen.append(out.conflicts)
    if not seen:
        raise RuntimeError("no SAT warm-up instance found")
    return max(100, int(factor * statistics.median(seen))), seen


def collect(E: Curve, N: int, G: Point, Q: Point, ell: int, *, mode: str = "custom",
            solver: str = "cadical195", options: Options = Options(), rng: Rng,
            batch_size: int = 1, harvest_all: bool = False, early_stop: bool = True,
            conflict_budget: int | None = None, time_budget: float | None = None,
            log: Callable[[str], None] | None = None,
            check_every: int = 4, extra_relations: int = 8, max_attempts: int | None = None) -> dict:
    """Collect relations until k (with Q = k G) is determined; return statistics.

    `mode` is one of MODES, which fixes batch_size, harvest_all and early_stop (those
    keyword arguments are then ignored), or "custom". Without early stop, |F| + 1 +
    extra_relations relations are collected, then the system is solved and, if k is
    still free, extra_relations more are added, up to MAX_RETRIES times: this is
    exactly index_calculus.py. With early stop the system is solved after every
    `check_every` new relations and collection ends as soon as k is determined.
    `mode="budget"` switches to glucose4 and, without a conflict_budget, calibrates one.
    Collection also ends when `max_attempts` targets (default 100 per wanted relation)
    have been drawn. `time_budget` (seconds per call) works for every backend.
    """
    start = time.perf_counter()
    if mode != "custom":
        if mode not in MODES:
            raise ValueError(f"unknown mode {mode!r}; known: {', '.join(MODES)} and custom")
        batch_size, harvest_all, early_stop = MODES[mode]
    if mode == "budget":
        if solver not in INTERRUPTIBLE:
            solver = "glucose4"
        if conflict_budget is None:
            conflict_budget, _ = calibrate_budget(E, N, G, Q, ell, options, Rng(f"collect-warmup/{rng.label.decode()}"), solver)
    base = factor_base(E, ell)
    column = {P[0]: i for i, P in enumerate(base)}
    ncols = len(base) + 1  # the last column is k
    need = ncols + extra_relations
    cap = max_attempts if max_attempts is not None else 100 * need

    rows: list[list[int]] = []
    rhs: list[int] = []
    st = dict(attempts=0, sat_calls=0, unsat_calls=0, abandoned_calls=0, abandoned=0, solves_conflicts=0,
              spurious=0, decomposition_time=0.0, encode_time=0.0, solve_time=0.0,
              harvest_extra_relations=0, harvest_extra_time=0.0, harvest_extra_conflicts=0, solver_calls=0)

    def draw() -> tuple[int, int, Point]:
        while True:
            a, b = rng.between(1, N - 1), rng.between(1, N - 1)
            R = E.add(E.mul(a, G), E.mul(b, Q))
            if R is not None and R[1] != 0:
                st["attempts"] += 1
                return a, b, R

    def add_relation(a: int, b: int, R: Point, xs: tuple[int, ...]) -> bool:
        signs = signed_decomposition(E, R, xs)
        if signs is None:
            st["spurious"] += 1
            return False
        total: Point = None
        for x, s in zip(xs, signs):
            P = E.lift_x(x)
            total = E.add(total, P if s == 1 else E.neg(P))
        if total != R:  # point arithmetic is the judge, not the solver
            st["spurious"] += 1
            return False
        row = [0] * ncols
        for x, s in zip(xs, signs):
            row[column[x]] += s
        row[-1] = (-b) % N
        if not any(v % N for v in row):
            return False
        rows.append(row)
        rhs.append(a % N)
        return True

    def call(targets: list[tuple[int, int, Point]]) -> int:
        """One decomposition call on a group of targets; returns the number of new relations."""
        Rs = [R for _, _, R in targets]
        t0 = time.perf_counter()
        problem = build_problem(E, Rs, ell, options)
        t1 = time.perf_counter()
        verify = lambda sol: signed_decomposition(E, Rs[sol[0]], sol[1]) is not None
        out = _decompose(problem, solver, harvest_all, conflict_budget, time_budget, verify)
        st["encode_time"] += t1 - t0
        st["solve_time"] += out.total_time
        st["decomposition_time"] += time.perf_counter() - t0
        st["solver_calls"] += 1
        st["solves_conflicts"] += out.conflicts
        added = 0
        for j, xs in out.solutions:
            a, b, R = targets[j]
            added += add_relation(a, b, R, xs)
        if added:
            st["sat_calls"] += 1
        elif out.status == "unsat":
            st["unsat_calls"] += 1
        else:
            st["abandoned_calls"] += 1
            st["abandoned"] += len(targets)
        if harvest_all and out.solutions:
            st["harvest_extra_relations"] += max(0, added - 1)
            st["harvest_extra_time"] += out.total_time - (out.first_time or 0.0)
            st["harvest_extra_conflicts"] += out.conflicts - out.first_conflicts
        return added

    la_time = 0.0
    values: list[int | None] = [None] * ncols
    rank = 0

    def solve_system() -> bool:
        nonlocal values, rank, la_time
        t0 = time.perf_counter()
        values, rank = solve_mod_prime(rows, rhs, N)
        la_time += time.perf_counter() - t0
        return bool(values) and values[-1] is not None

    solved, retries, fresh = False, 0, 0
    while not solved:
        while len(rows) < need and st["attempts"] < cap and not solved:
            got = call([draw() for _ in range(batch_size)])
            fresh += got
            if log is not None and got:
                log(f"{len(rows)}/{need} relations after {st['attempts']} attempts")
            if early_stop and fresh >= check_every:
                fresh = 0
                solved = solve_system()
        if solved:
            break
        solved = solve_system()
        fresh = 0
        if solved or st["attempts"] >= cap or retries >= MAX_RETRIES:
            break
        retries += 1
        need = len(rows) + extra_relations
        if log is not None:
            log(f"k undetermined (rank {rank}/{ncols}); collecting more relations")

    k = values[-1] if values else None
    k_verified = k is not None and E.mul(k, G) == Q
    for P, v in zip(base, values):
        if v is not None:
            assert E.mul(v, G) == P, "wrong factor-base logarithm"

    relations, calls = len(rows), st["solver_calls"]
    return {
        "mode": mode, "solver": solver, "options": options, "batch_size": batch_size,
        "harvest_all": harvest_all, "early_stop": early_stop, "check_every": check_every,
        "conflict_budget": conflict_budget, "time_budget": time_budget, "extra_relations": extra_relations,
        "p": E.p, "N": N, "ell": ell, "factor_base_size": len(base),
        "relations": relations, "attempts": st["attempts"],
        "sat_calls": st["sat_calls"], "unsat_calls": st["unsat_calls"],
        "abandoned": st["abandoned"], "abandoned_calls": st["abandoned_calls"],
        "solver_calls": calls, "total_conflicts": st["solves_conflicts"], "spurious": st["spurious"],
        "decomposition_time": st["decomposition_time"], "encode_time": st["encode_time"],
        "solve_time": st["solve_time"], "linear_algebra_time": la_time,
        "harvest_extra_relations": st["harvest_extra_relations"],
        "harvest_extra_time": st["harvest_extra_time"],
        "harvest_extra_conflicts": st["harvest_extra_conflicts"],
        "rank": rank, "hit_attempt_cap": st["attempts"] >= cap and not k_verified,
        "k": k, "k_verified": k_verified,
        "relations_per_call": relations / calls if calls else 0.0,
        "cost_per_relation": st["decomposition_time"] / relations if relations else 0.0,
        "total_time": time.perf_counter() - start,
    }


def compare(bits: int, ell: int, configs: list[str], label: str) -> list[dict]:
    """Run the named configurations on one curve, one Q and one random walk; print a line each."""
    from .instances import curve_for

    E, N, G = curve_for(bits)
    k = Rng(f"{label}/k").between(2, N - 1)
    Q = E.mul(k, G)
    print(f"{E}, N = {N}, ell = {ell}, m = 2, secret k = {k}, label {label}", flush=True)
    print(f"{'config':<11}{'rel':>5}{'att':>6}{'calls':>6}{'aband':>6}{'conflicts':>10}"
          f"{'dec.time':>10}{'s/rel':>8}{'extra':>6}  k_ok", flush=True)
    results = []
    for name in configs:
        if name not in MODES:
            raise ValueError(f"unknown config {name!r}; known: {', '.join(MODES)}")
        kw: dict = {}
        warm = ""
        if name == "budget":
            budget, seen = calibrate_budget(E, N, G, Q, ell, Options(), Rng(f"{label}/warmup"))
            kw["conflict_budget"] = budget
            warm = f"  (budget {budget} = 2 x median of warm-up conflicts {seen})"
        r = collect(E, N, G, Q, ell, mode=name, rng=Rng(f"{label}/walk"), **kw)
        r["name"] = name
        results.append(r)
        print(f"{name:<11}{r['relations']:>5}{r['attempts']:>6}{r['solver_calls']:>6}{r['abandoned']:>6}"
              f"{r['total_conflicts']:>10}{r['decomposition_time']:>9.2f}s{r['cost_per_relation']:>7.3f}s"
              f"{r['harvest_extra_relations']:>6}  {r['k_verified']}{warm}", flush=True)
    return results
