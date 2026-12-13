"""Two experiments on structure the prime field has and the encodings never used.

Hybrid (enumerate x_1, solve for x_2). Over F_p, once x_1 is fixed,
S_3(x_1, x_2, x_R) = 0 is a quadratic in x_2:

    A x_2^2 + B x_2 + C = 0,   A = (x_R - x_1)^2,
    B = -2 x_1 x_R^2 - 2 x_1^2 x_R - 2a x_R - 2a x_1 - 4b,
    C = x_1^2 x_R^2 - 2a x_1 x_R - 4b x_R + a^2 - 4b x_1.

The trivial algorithm takes one square root per x_1. A SAT solver cannot
take square roots, but it can be handed the single-unknown instance "is
there x_2 < 2^ell with A x_2^2 + B x_2 + C = 0 mod p", which has ell free
bits instead of 2 ell. If a single-unknown instance costs far fewer than
2^ell conflicts, something propagates that the two-unknown instance hides;
if it costs about 2^ell, the hybrid is just the enumeration done slowly.

2-adic locality. The low k bits of a product depend only on the low k bits
of its factors, and p is odd, so the equation modulo 2^k constrains the low
bits of the unknowns given the low bits of the quotient. Two tests of
whether a CDCL solver can use that: cubing on the low bits of both unknowns
against cubing on the high bits (same number of cubes), and renumbering the
variables so that the solver's initial decision order starts with the low
bits (CaDiCaL's initial order follows the variable index).
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

from .cnf import CNF, Bits
from .ecc import Curve
from .encode import Encoding, Options
from .solve import make_solver
from .truth import signed_decomposition


# ---------------------------------------------------------------------------
# The quadratic in x_2 for a fixed x_1


def quadratic_in_x2(E: Curve, x1: int, xR: int) -> tuple[int, int, int]:
    p, a, b = E.p, E.a, E.b
    A = (xR - x1) ** 2 % p
    B = (-2 * x1 * xR * xR - 2 * x1 * x1 * xR - 2 * a * xR - 2 * a * x1 - 4 * b) % p
    C = (x1 * x1 * xR * xR - 2 * a * x1 * xR - 4 * b * xR + a * a - 4 * b * x1) % p
    return A, B, C


def encode_single(E: Curve, R: tuple[int, int], x1: int, ell: int, options: Options = Options()) -> Encoding:
    """The one-unknown instance: x_2 < 2^ell with A x_2^2 + B x_2 + C = 0 mod p."""
    p = E.p
    A, B, C = quadratic_in_x2(E, x1, R[0])
    cnf = CNF()
    enc = Encoding(cnf, E, R, ell, 2, options)
    x2 = cnf.vars(ell)
    enc.xs = [cnf.const(x1, ell), x2]
    if options.table:
        from .ecc import legendre

        for x in range(1 << ell):
            if legendre(E.rhs(x), p) == -1:
                cnf.exclude(x2, x)
    rows = [(0, cnf.mul_const(cnf.square(x2), A)), (0, cnf.mul_const(x2, B)), (0, cnf.const(C))]
    cnf.assert_zero_mod(rows, p, options.modular)
    return enc


@dataclass
class HybridResult:
    status: str
    xs: tuple[int, ...] | None = None
    sub_instances: int = 0
    conflicts: int = 0
    time: float = 0.0
    per_instance: list[int] = field(default_factory=list)


def solve_hybrid(E: Curve, R: tuple[int, int], ell: int, solver: str = "cadical195",
                 options: Options = Options(), first_only: bool = True) -> HybridResult:
    """Enumerate x_1 over the factor base natively; the solver decides each x_2 instance."""
    out = HybridResult("unsat")
    t0 = time.perf_counter()
    for x1 in range(1 << ell):
        if E.lift_x(x1) is None:
            continue
        enc = encode_single(E, R, x1, ell, options)
        s = make_solver(solver, enc.cnf.clauses, None)
        try:
            ok = s.solve()
            confl = (s.accum_stats() or {}).get("conflicts", 0)
            if ok:
                xs = enc.decode({lit for lit in s.get_model() if lit > 0})
                if signed_decomposition(E, R, xs) is not None:
                    if out.xs is None:
                        out.xs, out.status = xs, "sat"
                    if first_only:
                        out.sub_instances += 1
                        out.conflicts += confl
                        out.per_instance.append(confl)
                        break
        finally:
            s.delete()
        out.sub_instances += 1
        out.conflicts += confl
        out.per_instance.append(confl)
    out.time = time.perf_counter() - t0
    return out


# ---------------------------------------------------------------------------
# 2-adic locality: cubes on low bits vs high bits, and variable order


def cubes_on(enc: Encoding, k: int, low: bool) -> list[list[int]]:
    """2^(2k) assumption sets fixing k bits of both unknowns: the lowest k or the highest k."""
    sel = [bits[:k] if low else bits[-k:] for bits in enc.xs]
    flat = [lit for bits in sel for lit in bits]
    return [[lit if v >> i & 1 else -lit for i, lit in enumerate(flat)] for v in range(1 << len(flat))]


def solve_cubes(enc: Encoding, cubes: list[list[int]], solver: str = "cadical195") -> dict:
    """All cubes on one incremental solver; returns status, total conflicts, per-cube conflicts."""
    s = make_solver(solver, enc.cnf.clauses, None)
    per = []
    status, xs = "unsat", None
    prev = 0
    t0 = time.perf_counter()
    try:
        for cube in cubes:
            ok = s.solve(assumptions=cube)
            now = (s.accum_stats() or {}).get("conflicts", 0)
            per.append(now - prev)
            prev = now
            if ok:
                cand = enc.decode({lit for lit in s.get_model() if lit > 0})
                if signed_decomposition(enc.E, enc.R, cand) is not None:
                    status, xs = "sat", cand
                    break
    finally:
        s.delete()
    return {"status": status, "xs": xs, "conflicts": sum(per), "per_cube": per, "cubes_run": len(per),
            "time": time.perf_counter() - t0}


def renumber(cnf: CNF, first: Bits) -> list[list[int]]:
    """The clauses with variables renumbered so that `first` get the lowest indices
    (after the constant), in the order given; everything else follows."""
    order = {1: 1}
    nxt = 2
    for lit in first:
        v = abs(lit)
        if v not in order and v != 1:
            order[v] = nxt
            nxt += 1
    for v in range(2, cnf.nvars + 1):
        if v not in order:
            order[v] = nxt
            nxt += 1
    return [[order[abs(l)] * (1 if l > 0 else -1) for l in c] for c in cnf.clauses]


def solve_order(enc: Encoding, order: str, solver: str = "cadical195") -> dict:
    """Solve with the x bits renumbered: "low-first" (bit 0 of every unknown first,
    then bit 1, ...), "high-first", or "native" (the encoder's numbering)."""
    if order == "native":
        clauses = enc.cnf.clauses
        decode = enc.decode
    else:
        ell = len(enc.xs[0])
        idx = range(ell) if order == "low-first" else range(ell - 1, -1, -1)
        first = [bits[i] for i in idx for bits in enc.xs]
        clauses = renumber(enc.cnf, first)
        mapping = {}
        nxt = 2
        for lit in first:
            if abs(lit) not in mapping:
                mapping[abs(lit)] = nxt
                nxt += 1

        def decode(model, mapping=mapping):
            out = []
            for bits in enc.xs:
                v = 0
                for i, lit in enumerate(bits):
                    if mapping[abs(lit)] in model:
                        v |= 1 << i
                out.append(v)
            return tuple(out)
    s = make_solver(solver, clauses, None)
    t0 = time.perf_counter()
    try:
        ok = s.solve()
        confl = (s.accum_stats() or {}).get("conflicts", 0)
        xs = None
        if ok:
            xs = decode({lit for lit in s.get_model() if lit > 0})
            assert signed_decomposition(enc.E, enc.R, xs) is not None
    finally:
        s.delete()
    return {"status": "sat" if ok else "unsat", "xs": xs, "conflicts": confl, "time": time.perf_counter() - t0}


# ---------------------------------------------------------------------------
# The experiment: python3 -m pdpsat.primefield [bits ...]


def run(bits_list: list[int], out_path: str = "results/primefield.json", targets: int = 6,
        solver: str = "cadical195", log=print) -> list[dict]:
    import json

    from .encode import encode
    from .instances import instance
    from .solve import solve

    rows: list[dict] = []
    for bits in bits_list:
        ell = bits // 2
        for t in range(targets):
            inst = instance(bits, "random", t)
            enc = encode(inst.E, inst.R, ell, 2, Options())
            base = solve(enc, solver)
            row = {"bits": bits, "target": t, "ell": ell, "status": base.status,
                   "base": {"conflicts": base.conflicts, "time": base.solve_time}}
            for name, opts in (("hybrid", Options()), ("hybrid-table", Options(table=True))):
                h = solve_hybrid(inst.E, inst.R, ell, solver, opts)
                assert h.status == base.status
                row[name] = {"conflicts": h.conflicts, "time": h.time, "sub_instances": h.sub_instances,
                             "mean_per_instance": h.conflicts / max(1, h.sub_instances)}
            for name, low in (("cubes-low", True), ("cubes-high", False)):
                c = solve_cubes(enc, cubes_on(enc, 2, low), solver)
                assert c["status"] == base.status
                row[name] = {"conflicts": c["conflicts"], "time": c["time"], "cubes_run": c["cubes_run"],
                             "refuted_cheaply": sum(1 for x in c["per_cube"] if x < 50)}
            for order in ("low-first", "high-first"):
                o = solve_order(enc, order, solver)
                assert o["status"] == base.status
                row[order] = {"conflicts": o["conflicts"], "time": o["time"]}
            rows.append(row)
            log(f"{bits}b t{t} {base.status:5s} base {base.conflicts:>8} | hybrid {row['hybrid']['conflicts']:>8} "
                f"({row['hybrid']['sub_instances']} sub, mean {row['hybrid']['mean_per_instance']:.0f}) "
                f"hybrid+table {row['hybrid-table']['conflicts']:>8} | cubes low {row['cubes-low']['conflicts']:>8} "
                f"high {row['cubes-high']['conflicts']:>8} | low-first {row['low-first']['conflicts']:>8} "
                f"high-first {row['high-first']['conflicts']:>8}")
            with open(out_path, "w") as f:
                json.dump(rows, f, indent=1)
    return rows


def summary(rows: list[dict]) -> str:
    import math
    import statistics

    geo = lambda xs: math.exp(statistics.fmean(math.log(max(x, 1)) for x in xs))
    names = ["base", "hybrid", "hybrid-table", "cubes-low", "cubes-high", "low-first", "high-first"]
    lines = ["| bits | outcome | n | " + " | ".join(names) + " |", "|---|---|---|" + "---|" * len(names)]
    for bits in sorted({r["bits"] for r in rows}):
        for st in ("unsat", "sat"):
            g = [r for r in rows if r["bits"] == bits and r["status"] == st]
            if not g:
                continue
            cells = [f"{geo([r[n]['conflicts'] for r in g]):,.0f} / {statistics.median(r[n]['time'] for r in g):.1f}s" for n in names]
            lines.append(f"| {bits} | {st} | {len(g)} | " + " | ".join(cells) + " |")
    g = [r for r in rows if r["status"] == "unsat"]
    if g:
        lines.append("")
        lines.append("Hybrid sub-instances on UNSAT targets: geometric-mean conflicts per single-unknown instance / 2^ell candidates: "
                     + ", ".join(f"{b} bits: {geo([r['hybrid']['mean_per_instance'] for r in g if r['bits'] == b]):.0f} / {2 ** (b // 2)}"
                                 for b in sorted({r['bits'] for r in g})))
        lines.append("Low-bit cubes refuted in under 50 conflicts (of 16 per target): "
                     + ", ".join(f"{b} bits: {sum(r['cubes-low']['refuted_cheaply'] for r in g if r['bits'] == b)}"
                                 f" vs high-bit {sum(r['cubes-high']['refuted_cheaply'] for r in g if r['bits'] == b)}"
                                 for b in sorted({r['bits'] for r in g})))
    return "\n".join(lines)


if __name__ == "__main__":
    import json
    import sys

    bits_list = [int(x) for x in sys.argv[1:]] or [14, 16, 18]
    rows = run(bits_list)
    print(summary(rows))
    with open("results/PRIMEFIELD.md", "w") as f:
        f.write("# Prime-field structure experiments (m = 2, ell = bits/2, CaDiCaL 1.9.5)\n\n"
                "Cells: geometric-mean conflicts / median wall seconds over the targets of that outcome.\n\n" + summary(rows) + "\n")
