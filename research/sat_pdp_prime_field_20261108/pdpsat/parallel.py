"""Idea: cube-and-conquer. Split an instance on the top bits of x_1 into
2^k cubes and solve the cubes on several cores, each worker keeping one
incremental solver so clauses learned on one cube serve the next.

This does not reduce the work; it divides it. The experiment measures the
wall-clock speed-up on four cores and whether the total conflict count
changes (splitting can help or hurt a CDCL solver's heuristics).
"""

from __future__ import annotations

import multiprocessing as mp
import time
from dataclasses import dataclass

from .encode import Encoding
from .truth import signed_decomposition

_worker_solver = None
_worker_enc = None


def _init(clauses, solver_name, enc):
    global _worker_solver, _worker_enc
    from .solve import make_solver

    _worker_solver = make_solver(solver_name, clauses, None)
    _worker_enc = enc


def _run_cube(assumptions):
    s = _worker_solver
    before = (s.accum_stats() or {}).get("conflicts", 0)
    t0 = time.perf_counter()
    ok = s.solve(assumptions=assumptions)
    xs = None
    if ok:
        model = {lit for lit in s.get_model() if lit > 0}
        xs = _worker_enc.decode(model)
    after = (s.accum_stats() or {}).get("conflicts", 0)
    return ok, xs, after - before, time.perf_counter() - t0


def cubes(enc: Encoding, k: int) -> list[list[int]]:
    """Assumption sets fixing the top k bits of x_1 to each of 2^k values."""
    top = enc.xs[0][-k:] if k else []
    out = []
    for v in range(1 << k):
        out.append([lit if v >> i & 1 else -lit for i, lit in enumerate(top)])
    return out


@dataclass
class ParallelResult:
    status: str
    xs: tuple[int, ...] | None
    conflicts: int
    wall_time: float
    cpu_time: float
    cubes: int


def solve_parallel(enc: Encoding, k: int = 3, workers: int = 4, solver: str = "cadical195") -> ParallelResult:
    assumption_sets = cubes(enc, k)
    t0 = time.perf_counter()
    ctx = mp.get_context("fork")
    total_conflicts = 0
    cpu = 0.0
    found = None
    with ctx.Pool(workers, initializer=_init, initargs=(enc.cnf.clauses, solver, enc)) as pool:
        for ok, xs, confl, dt in pool.imap_unordered(_run_cube, assumption_sets):
            total_conflicts += confl
            cpu += dt
            if ok and xs is not None and signed_decomposition(enc.E, enc.R, xs) is not None:
                found = xs
                pool.terminate()
                break
    return ParallelResult("sat" if found else "unsat", found, total_conflicts, time.perf_counter() - t0, cpu,
                          len(assumption_sets))
