"""Elliptic-curve index calculus with an interval factor base.

The factor base is every point with x in [0, 2^ell) (one point per x), and each
point's discrete logarithm to the base G is an unknown, as is k in Q = k*G.
A relation comes from a random R = a*G + b*Q: if R = sum s_i * P_i with m
factor-base points, then a + b*k = sum s_i * log(P_i) modulo the prime group
order N.  The decomposition is found by the SAT encoding of the point
decomposition problem (or by brute force, as ground truth).  Once there are
more relations than unknowns, the linear system is solved over Z/NZ and k is
read off and checked against Q.
"""

from __future__ import annotations

import time
from typing import Callable

from .ecc import Curve, Point, factor_base
from .encode import Options, encode
from .linalg import solve_mod_prime
from .rng import Rng
from .solve import solve
from .truth import decompositions, signed_decomposition

MAX_RETRIES = 5


def index_calculus(E: Curve, N: int, G: tuple[int, int], Q: Point, ell: int, m: int,
                   options: Options = Options(), solver: str = "cadical195",
                   rng: Rng | None = None, extra_relations: int = 8,
                   log: Callable[[str], None] | None = None,
                   brute_force: bool = False,
                   decomposer: Callable | None = None, walk: bool = False,
                   check_every: int | None = None, max_attempts: int | None = None) -> dict:
    """Recover k with Q = k*G, and return statistics about how it went."""
    start = time.perf_counter()
    if rng is None:
        rng = Rng("index-calculus")
    base = factor_base(E, ell)
    column = {P[0]: i for i, P in enumerate(base)}
    ncols = len(base) + 1  # last column is k

    rows: list[list[int]] = []
    rhs: list[int] = []
    stats = {"attempts": 0, "sat_calls": 0, "unsat_calls": 0, "timeouts": 0,
             "sat_time": 0.0, "unsat_time": 0.0, "conflicts": 0, "decomp_time": 0.0}

    def decompose(R: tuple[int, int]) -> tuple[tuple[int, ...], tuple[int, ...]] | None:
        """(xs, signs) with sum signs[i] * lift_x(xs[i]) == R, or None."""
        t0 = time.perf_counter()
        if decomposer is not None:
            found = decomposer(R)
            stats["decomp_time"] += time.perf_counter() - t0
            stats["sat_calls" if found else "unsat_calls"] += 1
            return found
        if brute_force:
            found = decompositions(E, R, ell, m)
            stats["decomp_time"] += time.perf_counter() - t0
            if not found:
                stats["unsat_calls"] += 1
                return None
            stats["sat_calls"] += 1
            xs = found[0]
            signs = signed_decomposition(E, R, xs)
            assert signs is not None
            return xs, signs
        res = solve(encode(E, R, ell, m, options), solver)
        stats["decomp_time"] += time.perf_counter() - t0
        stats["conflicts"] += res.conflicts
        if res.status == "sat":
            stats["sat_calls"] += 1
            stats["sat_time"] += res.solve_time
            return res.xs, res.signs
        if res.status == "unsat":
            stats["unsat_calls"] += 1
            stats["unsat_time"] += res.solve_time
        else:
            stats["timeouts"] += 1
        return None

    # walk=True: targets R = aG + bQ come from an r-adding walk, one addition each instead
    # of two scalar multiplications (consecutive targets are dependent, relations are not).
    walker: dict = {}
    if walk:
        steps = [(rng.between(0, N - 1), rng.between(0, N - 1)) for _ in range(20)]
        walker["steps"] = [(c, d, E.add(E.mul(c, G), E.mul(d, Q))) for c, d in steps]
        a0, b0 = rng.between(1, N - 1), rng.between(1, N - 1)
        walker["state"] = (a0, b0, E.add(E.mul(a0, G), E.mul(b0, Q)))
        walker["n"] = 0

    def next_target():
        if not walk:
            a = rng.between(1, N - 1)
            b = rng.between(1, N - 1)
            return a, b, E.add(E.mul(a, G), E.mul(b, Q))
        a, b, R = walker["state"]
        walker["n"] += 1
        c, d, M = walker["steps"][((R[0] if R else 0) + walker["n"]) % 20]
        walker["state"] = ((a + c) % N, (b + d) % N, E.add(R, M))
        return walker["state"]

    def collect(count: int) -> None:
        """Add `count` more relations."""
        target = len(rows) + count
        while len(rows) < target:
            a, b, R = next_target()
            if R is None or R[1] == 0:
                continue
            stats["attempts"] += 1
            if max_attempts is not None and stats["attempts"] > max_attempts:
                raise RuntimeError(f"no {target} relations within {max_attempts} attempts")
            found = decompose(R)
            if found is None:
                continue
            xs, signs = found
            total: Point = None
            for x, s in zip(xs, signs):
                P = E.lift_x(x)
                total = E.add(total, P if s == 1 else E.neg(P))
            assert total == R, "decomposition does not sum to R"
            row = [0] * ncols
            for x, s in zip(xs, signs):
                row[column[x]] += s
            row[-1] = (-b) % N
            if not any(v % N for v in row):
                continue
            rows.append(row)
            rhs.append(a % N)
            if log is not None and len(rows) % 10 == 0:
                log(f"{len(rows)}/{target} relations after {stats['attempts']} attempts")

    k: int | None = None
    values: list[int | None] = []
    rank = 0
    la_time = 0.0
    if check_every:
        # Early stop: k is often determined before the system has full rank. Start at
        # half the unknowns and solve after every `check_every` new relations.
        collect(ncols // 2)
        while True:
            t0 = time.perf_counter()
            values, rank = solve_mod_prime(rows, rhs, N)
            la_time += time.perf_counter() - t0
            if values[-1] is not None or len(rows) > 3 * ncols:
                break
            # Each check is a dense O(F^3) solve, so the interval grows with F.
            collect(max(check_every, ncols // 16))
        k = values[-1]
    else:
        collect(ncols + extra_relations)
    for retry in range(0 if check_every and values and values[-1] is not None else MAX_RETRIES + 1):
        t0 = time.perf_counter()
        values, rank = solve_mod_prime(rows, rhs, N)
        la_time += time.perf_counter() - t0
        k = values[-1]
        if k is not None or retry == MAX_RETRIES:
            break
        if log is not None:
            log(f"k undetermined (rank {rank}/{ncols}); collecting more relations")
        collect(extra_relations)

    k_verified = False
    if k is not None:
        assert E.mul(k, G) == Q, "recovered k is wrong"
        k_verified = True
    for P, v in zip(base, values):
        if v is not None:
            assert E.mul(v, G) == P, "wrong factor-base logarithm"

    relations = len(rows)
    attempts = stats["attempts"]
    return {
        "p": E.p, "a": E.a, "b": E.b, "N": N, "ell": ell, "m": m,
        "factor_base_size": len(base),
        "relations": relations,
        "attempts": attempts,
        "sat_calls": stats["sat_calls"],
        "unsat_calls": stats["unsat_calls"],
        "timeouts": stats["timeouts"],
        "decomposition_rate": relations / attempts if attempts else 0.0,
        "sat_time_total": stats["sat_time"],
        "unsat_time_total": stats["unsat_time"],
        "conflicts_total": stats["conflicts"],
        "linear_algebra_time": la_time,
        "rank": rank,
        "k": k,
        "k_verified": k_verified,
        "total_time": time.perf_counter() - start,
        "cost_per_relation": stats["decomp_time"] / relations if relations else 0.0,
    }


def main(argv=None) -> int:
    """python3 -m pdpsat.index_calculus --bits 14 --ell 7 [--m 2] [--brute-force] [--solver cadical195] [--out file.json]"""
    import argparse
    import json

    from .ecc import random_prime_order_curve

    ap = argparse.ArgumentParser(prog="pdpsat.index_calculus")
    ap.add_argument("--bits", type=int, required=True)
    ap.add_argument("--ell", type=int, required=True)
    ap.add_argument("--m", type=int, default=2)
    ap.add_argument("--solver", default="cadical195")
    ap.add_argument("--brute-force", action="store_true")
    ap.add_argument("--direct", action="store_true", help="direct S_4 encoding (m = 3)")
    ap.add_argument("--label", default="pdpsat/index-calculus", help="seed label for the curve and the walk")
    ap.add_argument("--out", help="write the result as JSON here")
    args = ap.parse_args(argv)

    rng = Rng(f"{args.label}/{args.bits}/{args.ell}/{args.m}")
    E, N, G = random_prime_order_curve(args.bits, rng)
    k = rng.between(2, N - 1)
    Q = E.mul(k, G)
    print(f"{E}, N = {N} (prime), factor base: x < 2^{args.ell}, m = {args.m}", flush=True)
    result = index_calculus(E, N, G, Q, args.ell, args.m, options=Options(direct=args.direct),
                            solver=args.solver, rng=Rng(f"{args.label}/walk"), brute_force=args.brute_force,
                            log=lambda s: print("  " + s, flush=True))
    result["method"] = "brute-force" if args.brute_force else f"sat:{args.solver}"
    result["k_expected"] = k
    print(json.dumps(result, indent=1))
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=1)
    return 0 if result.get("k_verified") else 1


if __name__ == "__main__":
    import sys

    sys.exit(main())
