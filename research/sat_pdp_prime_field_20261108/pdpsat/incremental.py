"""Idea: keep one solver alive across targets, with x_R as assumptions.

In relation collection every target R gets its own formula, so the learned
clauses of one call, which only ever mention the curve constants and the
circuit, are thrown away before the next. Here x_R is a vector of L variable
bits instead of a constant folded into the coefficients; each target is a
set of L assumption literals, the solver persists, and clauses learned on
one target stay valid for the next (an assumption-based incremental SAT
call never learns anything that depends on the assumptions themselves).

The price is a bigger circuit: the monomials of S_3 that contain x_R are now
products of variables rather than constant multiplications. The experiment
separates the two effects by running the variable-x_R formula both fresh per
target and incrementally.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

from .cnf import CNF, Bits
from .ecc import Curve
from .encode import Encoding, Options, PolyBuilder
from .semaev import S3_SYMMETRIC
from .solve import make_solver
from .truth import signed_decomposition


@dataclass
class IncrementalEncoding(Encoding):
    xr: Bits = field(default_factory=list)

    def assumptions(self, R: tuple[int, int]) -> list[int]:
        x = R[0]
        return [lit if x >> i & 1 else -lit for i, lit in enumerate(self.xr)]


def encode_incremental(E: Curve, ell: int, options: Options = Options()) -> IncrementalEncoding:
    """m = 2 with x_R left as L free bits (to be fixed by assumptions)."""
    p, a, b = E.p, E.a, E.b
    L = p.bit_length()
    cnf = CNF()
    enc = IncrementalEncoding(cnf, E, (0, 0), ell, 2, options)
    enc.xs = [cnf.vars(ell), cnf.vars(ell)]
    enc.xr = cnf.vars(L)
    if options.symmetry:
        cnf.assert_true(-cnf.less_than(enc.xs[1], enc.xs[0]))
    if options.table:
        from .ecc import legendre

        for x in range(1 << ell):
            if legendre(E.rhs(x), p) == -1:
                for bits in enc.xs:
                    cnf.exclude(bits, x)
    builder = PolyBuilder(cnf, p, options.width_limit(L), options.modular)
    e1 = cnf.add(enc.xs[0], enc.xs[1])
    e2 = builder.maybe_reduce(cnf.mul(enc.xs[0], enc.xs[1]))
    builder.assert_zero(S3_SYMMETRIC, [e1, e2, enc.xr], a, b)
    return enc


@dataclass
class StepResult:
    status: str
    xs: tuple[int, ...] | None
    conflicts: int
    time: float


def solve_sequence(enc: IncrementalEncoding, targets: list[tuple[int, int]], solver: str = "cadical195",
                   incremental: bool = True) -> list[StepResult]:
    """Decide each target in turn. Incremental: one solver, assumptions per
    target. Otherwise a fresh solver per target on the same formula."""
    out: list[StepResult] = []
    s = make_solver(solver, enc.cnf.clauses, None) if incremental else None
    prev = 0
    for R in targets:
        if not incremental:
            s = make_solver(solver, enc.cnf.clauses, None)
            prev = 0
        t0 = time.perf_counter()
        assumptions = enc.assumptions(R)
        enc.R = R
        xs = None
        status = "unsat"
        blocks: list[list[int]] = []
        while True:
            ok = s.solve(assumptions=assumptions)  # pysat backends only
            if not ok:
                break
            model = {lit for lit in s.get_model() if lit > 0}
            cand = enc.decode(model)
            if signed_decomposition(enc.E, R, cand) is not None:
                xs, status = cand, "sat"
                break
            # a spurious model (cannot happen for ord R > 2, but never trust): block it for this
            # target only, through the assumptions, by adding a clause guarded by the x_R bits.
            block = enc.block(cand) + [-l for l in assumptions]
            s.add_clause(block)
            blocks.append(block)
        stats = s.accum_stats() or {}
        total = stats.get("conflicts", 0)
        out.append(StepResult(status, xs, total - prev, time.perf_counter() - t0))
        prev = total
        if not incremental:
            s.delete()
    if incremental:
        s.delete()
    return out


def compare(E, N, G, ell: int, count: int, rng, solver: str = "cadical195", log=print) -> dict:
    """Same targets three ways: constant-x_R formula fresh per target (the
    baseline), variable-x_R formula fresh per target, variable-x_R incremental."""
    from .encode import encode
    from .solve import solve

    targets = []
    while len(targets) < count:
        R = E.mul(rng.between(1, N - 1), G)
        if R is not None and R[1] != 0:
            targets.append(R)
    results = {}
    t0 = time.perf_counter()
    base = [solve(encode(E, R, ell, 2, Options()), solver) for R in targets]
    results["baseline"] = {"conflicts": sum(r.conflicts for r in base), "time": time.perf_counter() - t0,
                           "sat": sum(r.status == "sat" for r in base)}
    for name, opts in (("variable-xR", Options()), ("variable-xR-restoring-eager", Options(modular="restoring", reduce="eager"))):
        enc = encode_incremental(E, ell, opts)
        for inc in (False, True):
            t0 = time.perf_counter()
            steps = solve_sequence(enc, targets, solver, incremental=inc)
            key = f"{name}-{'incremental' if inc else 'fresh'}"
            results[key] = {"conflicts": sum(s.conflicts for s in steps), "time": time.perf_counter() - t0,
                            "sat": sum(s.status == "sat" for s in steps), "nvars": enc.cnf.nvars,
                            "nclauses": len(enc.cnf.clauses),
                            "per_target_conflicts": [s.conflicts for s in steps]}
            assert results[key]["sat"] == results["baseline"]["sat"], "the three formulas must agree"
            # the same targets must get the same verdicts
            for s_, b_ in zip(steps, base):
                assert (s_.status == "sat") == (b_.status == "sat")
    for k, v in results.items():
        log(f"  {k:40s} conflicts={v['conflicts']:>9,} time={v['time']:7.1f}s sat={v['sat']}/{count}")
    return results
