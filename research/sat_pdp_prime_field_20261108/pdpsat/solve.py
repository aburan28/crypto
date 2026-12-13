"""Run a SAT solver on an encoding, verify every model, and report statistics.

A model is decoded to x-coordinates, each is lifted to a point, and the signs
are searched; only a sum that really equals R counts. A model that fails this
check (it cannot happen for the chain encoding unless an intermediate point
has order 2, but the solver is not trusted on that) is blocked with a clause
over the x bits and the solver is run again.
"""

from __future__ import annotations

import threading
import time
from dataclasses import asdict, dataclass, field

from pysat.solvers import Solver

from .encode import Encoding
from .truth import signed_decomposition

INCREMENTAL = {"cadical103", "cadical153", "cadical195", "glucose3", "glucose4", "glucose42",
               "lingeling", "maplechrono", "maplecm", "maplesat", "mergesat3", "minisat22", "minisatgh",
               "cryptominisat", "cms"}
# Backends whose solve_limited() can be interrupted from another thread. CaDiCaL,
# Lingeling and Kissat cannot, so their timeouts are enforced by the benchmark
# harness at the process level instead.
INTERRUPTIBLE = {"glucose3", "glucose4", "glucose42", "maplechrono", "maplecm", "maplesat",
                 "mergesat3", "minisat22", "minisatgh"}


@dataclass
class Result:
    status: str  # "sat", "unsat", "timeout"
    xs: tuple[int, ...] | None = None
    signs: tuple[int, ...] | None = None
    solutions: list[tuple[int, ...]] = field(default_factory=list)
    spurious: int = 0
    nvars: int = 0
    nclauses: int = 0
    solve_time: float = 0.0
    conflicts: int = 0
    decisions: int = 0
    propagations: int = 0
    restarts: int = 0

    def as_dict(self) -> dict:
        d = asdict(self)
        d["solutions"] = [list(s) for s in self.solutions]
        return d


def _stats(s) -> dict:
    try:
        return s.accum_stats() or {}
    except Exception:  # pragma: no cover - a backend without statistics
        return {}


class CryptoMiniSat:
    """A minimal pysat-like wrapper over pycryptosat (pysat's own binding is not
    importable against the pycryptosat wheel installed here)."""

    def __init__(self, bootstrap_with, timeout: float | None) -> None:
        import pycryptosat

        self.timeout = timeout
        self.s = pycryptosat.Solver(threads=1, **({} if timeout is None else {"time_limit": timeout}))
        self.s.add_clauses([list(c) for c in bootstrap_with])
        self.model: list[int] = []

    def solve(self):
        sat, model = self.s.solve()
        if sat is None:  # the time limit was hit
            return None
        if sat:
            self.model = [i if v else -i for i, v in enumerate(model) if i > 0]
        return sat

    def get_model(self):
        return self.model

    def add_clause(self, clause):
        self.s.add_clause(list(clause))

    def accum_stats(self):
        return {}

    def delete(self):
        pass


def make_solver(name: str, clauses, timeout: float | None):
    if name in ("cryptominisat", "cms"):
        return CryptoMiniSat(clauses, timeout)
    return Solver(name=name, bootstrap_with=clauses)


def solve(enc: Encoding, solver: str = "cadical195", timeout: float | None = None,
          all_solutions: bool = False) -> Result:
    """Decide the instance. With `all_solutions`, enumerate every decomposition."""
    res = Result(status="unsat", nvars=enc.cnf.nvars, nclauses=len(enc.cnf.clauses))
    clauses = list(enc.cnf.clauses)
    incremental = solver in INCREMENTAL
    start = time.perf_counter()
    deadline = None if timeout is None else start + timeout

    def run(s):
        """One solver call, interrupted at the deadline when the backend allows it."""
        if deadline is None or solver not in INTERRUPTIBLE:
            return s.solve()  # CryptoMiniSat enforces its own time limit; CaDiCaL/Kissat run to completion
        remaining = deadline - time.perf_counter()
        if remaining <= 0:
            return None
        timer = threading.Timer(remaining, s.interrupt)
        timer.start()
        try:
            return s.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()

    s = make_solver(solver, clauses, timeout)
    try:
        while True:
            ok = run(s)
            if ok is None:
                res.status = "timeout"
                break
            if not ok:
                res.status = "unsat" if not res.solutions else "sat"
                break
            model = {lit for lit in s.get_model() if lit > 0}
            xs = enc.decode(model)
            signs = signed_decomposition(enc.E, enc.R, xs)
            block = enc.block(xs)
            if signs is None:
                res.spurious += 1
            else:
                if res.xs is None:
                    res.xs, res.signs = xs, signs
                res.solutions.append(xs)
                res.status = "sat"
                if not all_solutions:
                    break
            clauses.append(block)
            if incremental:
                s.add_clause(block)
            else:
                stats = _stats(s)
                s.delete()
                s = make_solver(solver, clauses, timeout)
                res.conflicts += stats.get("conflicts", 0)
                res.decisions += stats.get("decisions", 0)
                res.propagations += stats.get("propagations", 0)
                res.restarts += stats.get("restarts", 0)
        stats = _stats(s)
        res.conflicts += stats.get("conflicts", 0)
        res.decisions += stats.get("decisions", 0)
        res.propagations += stats.get("propagations", 0)
        res.restarts += stats.get("restarts", 0)
    finally:
        s.delete()
    res.solve_time = time.perf_counter() - start
    return res
