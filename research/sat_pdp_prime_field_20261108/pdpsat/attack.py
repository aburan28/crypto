"""The whole attack with the best decomposer, against Pollard rho, in group operations.

The original end-to-end run (`index_calculus.py` with the CNF encoding, 14 bits) took
488 s against 0.08 s for brute force. This module puts the leaf-only group-law
propagator (propagator.py) inside the same index-calculus loop and removes its one
avoidable cost: the meet-in-the-middle table of signed k-subset sums depends only on
the factor base, so it is built once and shared by every target.

Accounting. Every curve addition is counted (a counting subclass of Curve), including
the table, the scalar multiplications that make each R = aG + bQ, and the propagator's
own additions; wall time is reported too. Pollard rho is measured the same way: an
r-adding walk (r = 20) with every visited point stored, so the first repeated point
gives the collision, about sqrt(pi N / 2) additions with no cycle-detection overhead.
Neither side uses the negation map.

Why the attack cannot win. A relation is a collision between the set A of points
R_j - (sum of an (m-k)-prefix) and the set B of signed k-subset sums. A collision occurs
with probability 1/N per pair, and about F relations are needed for a factor base of
size F, so |A| |B| >= F N and the work |A| + |B| >= 2 sqrt(F N): above rho's sqrt(N) by
sqrt(F), whatever m, k and the decomposer. Generic index calculus tends to rho as the
factor base shrinks. The measurement below checks where the implementations sit
against that bound.
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product

from .ecc import Curve, Point, factor_base, random_prime_order_curve
from .index_calculus import index_calculus
from .rng import Rng


class CountingCurve(Curve):
    """A Curve that counts additions (doublings included, negations free)."""

    def __init__(self, p: int, a: int, b: int) -> None:
        super().__init__(p, a, b)
        self.adds = 0

    def add(self, P, Q):
        self.adds += 1
        return super().add(P, Q)

    @classmethod
    def of(cls, E: Curve) -> "CountingCurve":
        return cls(E.p, E.a, E.b)


def ksum_table(E: Curve, fb: list[Point], k: int) -> dict:
    """Signed k-subset sum -> list of ((j, s), ...), indices increasing.

    Only the sums whose first sign is + are computed, incrementally (one addition per
    extension, none for the first point); the other half are their negations, which are
    free. For k = 2 that is 2 additions per pair (P + Q and P - Q) instead of 8 in
    ksum_table_naive."""
    table: dict = {}
    n = len(fb)

    def rec(start, depth, T, combo):
        if depth == k:
            table.setdefault(T, []).append(tuple(combo))
            table.setdefault(E.neg(T), []).append(tuple((j, -s) for j, s in combo))
            return
        for j in range(start, n - (k - depth) + 1):
            if depth == 0:
                rec(j + 1, 1, fb[j], [(j, 1)])
            else:
                rec(j + 1, depth + 1, E.add(T, fb[j]), combo + [(j, 1)])
                rec(j + 1, depth + 1, E.add(T, E.neg(fb[j])), combo + [(j, -1)])

    rec(0, 0, None, [])
    return table


def ksum_table_naive(E: Curve, fb: list[Point], k: int) -> dict:
    """Signed k-subset sum -> list of ((j, s), ...), indices increasing (propagator.py format)."""
    table: dict = {}
    for js in combinations(range(len(fb)), k):
        for ss in product((1, -1), repeat=k):
            T = None
            for j, s in zip(js, ss):
                T = E.add(T, fb[j] if s == 1 else E.neg(fb[j]))
            table.setdefault(T, []).append(tuple(zip(js, ss)))
    return table


def mitm_decomposer(E: Curve, fb: list[Point], m: int, k: int, table: dict):
    """R -> (xs, signs) or None: enumerate sorted signed (m-k)-prefixes, look the rest up."""
    a = m - k
    n = len(fb)

    def decompose(R: Point):
        hit = []

        def rec(depth, start, S, chosen):
            if depth == a:
                D = E.add(R, E.neg(S)) if S is not None else R
                for suffix in table.get(D, ()):
                    if suffix[0][0] > (chosen[-1][0] if chosen else -1):
                        hit.append(chosen + list(suffix))
                        return True
                return False
            for j in range(start, n - (m - depth) + 1):
                for s in (1, -1):
                    P = fb[j] if s == 1 else E.neg(fb[j])
                    if rec(depth + 1, j + 1, E.add(S, P), chosen + [(j, s)]):
                        return True
            return False

        if rec(0, 0, None, []):
            js = hit[0]
            return tuple(fb[j][0] for j, _ in js), tuple(s for _, s in js)
        return None

    return decompose


def enum_decomposer(E: Curve, fb: list[Point], m: int):
    """The textbook decomposition: enumerate every sorted, signed (m-1)-subset of the factor
    base (partial sums incremental, the first point free) and look the last point up by its
    abscissa. This is the index-calculus baseline."""
    x2i = {P[0]: i for i, P in enumerate(fb)}
    n = len(fb)

    def decompose(R: Point):
        hit = []

        def rec(depth, start, S, chosen):
            if depth == m - 1:
                D = E.add(R, E.neg(S)) if S is not None else R
                if D is None:
                    return False
                j = x2i.get(D[0])
                if j is not None and j > (chosen[-1][0] if chosen else -1):
                    hit.append(chosen + [(j, 1 if D == fb[j] else -1)])
                    return True
                return False
            for j in range(start, n - (m - 1 - depth)):
                for s in (1, -1):
                    P = fb[j] if s == 1 else E.neg(fb[j])
                    if rec(depth + 1, j + 1, P if S is None else E.add(S, P), chosen + [(j, s)]):
                        return True
            return False

        if rec(0, 0, None, []):
            js = hit[0]
            return tuple(fb[j][0] for j, _ in js), tuple(s for _, s in js)
        return None

    return decompose


def mitm_decomposer_v2(E: Curve, fb: list[Point], m: int, k: int, table: dict):
    """mitm_decomposer without its two wastes: a suffix only has to be disjoint from the
    prefix (not above it), so every split of a decomposition counts, about C(m, k) times
    more hits per attempt; and the prefix sum starts at its first point, so a one-point
    prefix costs one addition (R - S) instead of two."""
    a = m - k
    n = len(fb)

    def decompose(R: Point):
        hit = []

        def rec(depth, start, S, chosen):
            if depth == a:
                D = E.add(R, E.neg(S))
                used = {j for j, _ in chosen}
                for suffix in table.get(D, ()):
                    if not any(j in used for j, _ in suffix):
                        hit.append(sorted(chosen + list(suffix)))
                        return True
                return False
            for j in range(start, n - (a - depth) + 1):
                for s in (1, -1):
                    P = fb[j] if s == 1 else E.neg(fb[j])
                    if rec(depth + 1, j + 1, P if S is None else E.add(S, P), chosen + [(j, s)]):
                        return True
            return False

        if rec(0, 0, None, []):
            js = hit[0]
            return tuple(fb[j][0] for j, _ in js), tuple(s for _, s in js)
        return None

    return decompose


def propagator_decomposer(E: Curve, fb: list[Point], ell: int, m: int, k: int | None, table: dict | None):
    from .propagator import solve_prop

    mode = "mitm" if table is not None else "enum"

    def decompose(R: Point):
        out = solve_prop(E, R, ell, m, mode=mode, k=k, fb=fb, table=table)
        if out["status"] != "sat":
            return None
        xs, ss = out["signed"][0]
        return tuple(xs), tuple(ss)

    return decompose


def pollard_rho(E: Curve, N: int, G: Point, Q: Point, rng: Rng, r: int = 20) -> dict:
    """k with Q = kG by an r-adding walk, storing every point; counts additions."""
    t0 = time.perf_counter()
    ce = CountingCurve.of(E)
    while True:
        steps = [(rng.between(0, N - 1), rng.between(0, N - 1)) for _ in range(r)]
        M = [ce.add(ce.mul(c, G), ce.mul(d, Q)) for c, d in steps]
        setup = ce.adds
        a, b = rng.between(1, N - 1), rng.between(1, N - 1)
        X = ce.add(ce.mul(a, G), ce.mul(b, Q))
        setup = ce.adds
        seen: dict = {}
        while X not in seen:
            seen[X] = (a, b)
            i = (X[0] if X else 0) % r
            c, d = steps[i]
            X = ce.add(X, M[i])
            a, b = (a + c) % N, (b + d) % N
        a2, b2 = seen[X]
        if (b - b2) % N:
            k = (a2 - a) * pow(b - b2, -1, N) % N
            assert E.mul(k, G) == Q
            return {"k": k, "adds": ce.adds, "walk_adds": ce.adds - setup, "time": time.perf_counter() - t0}


def canon(E: Curve, P: Point) -> tuple[Point, int]:
    """The representative of {P, -P} with y <= (p - 1) / 2, and the sign that maps P to it."""
    if P is None or P[1] <= (E.p - 1) // 2:
        return P, 1
    return E.neg(P), -1


def pollard_rho_neg(E: Curve, N: int, G: Point, Q: Point, rng: Rng, r: int = 20) -> dict:
    """Pollard rho with the negation map: the walk runs on classes {P, -P}, expected
    sqrt(pi N / 4) additions. A fruitless cycle shows up as a repeated point with a
    degenerate relation; the walk then escapes by doubling."""
    t0 = time.perf_counter()
    ce = CountingCurve.of(E)
    steps = [(rng.between(0, N - 1), rng.between(0, N - 1)) for _ in range(r)]
    M = [ce.add(ce.mul(c, G), ce.mul(d, Q)) for c, d in steps]
    a, b = rng.between(1, N - 1), rng.between(1, N - 1)
    X, sg = canon(E, ce.add(ce.mul(a, G), ce.mul(b, Q)))
    a, b = a * sg % N, b * sg % N
    seen: dict = {}
    escapes = 0
    while True:
        if X in seen:
            a2, b2 = seen[X]
            if (b - b2) % N:
                k = (a2 - a) * pow(b - b2, -1, N) % N
                assert E.mul(k, G) == Q
                return {"k": k, "adds": ce.adds, "time": time.perf_counter() - t0, "escapes": escapes}
            escapes += 1
            X, sg = canon(E, ce.add(X, X))
            a, b = 2 * a * sg % N, 2 * b * sg % N
            continue
        seen[X] = (a, b)
        i = (X[0] if X else 0) % r
        c, d = steps[i]
        X, sg = canon(E, ce.add(X, M[i]))
        a, b = (a + c) * sg % N, (b + d) * sg % N


def run_ic(bits: int, ell: int, m: int, k: int | None, method: str, label: str = "pdpsat/attack") -> dict:
    rng = Rng(f"{label}/{bits}")
    E0, N, G = random_prime_order_curve(bits, rng)
    kQ = rng.between(2, N - 1)
    Q = E0.mul(kQ, G)
    E = CountingCurve.of(E0)
    fb = factor_base(E0, ell)
    t0 = time.perf_counter()
    table = ksum_table(E, fb, k) if k else None
    table_adds, table_time = E.adds, time.perf_counter() - t0
    if method == "py":
        dec = mitm_decomposer(E, fb, m, k, table)
    elif method == "prop":
        dec = propagator_decomposer(E, fb, ell, m, k, table)
    else:
        raise ValueError(method)
    res = index_calculus(E, N, G, Q, ell, m, rng=Rng(f"{label}/{bits}/walk"), decomposer=dec, walk=True)
    assert res["k_verified"] and res["k"] == kQ
    return {"bits": bits, "N": N, "ell": ell, "m": m, "k": k, "method": method, "fb": len(fb),
            "adds": E.adds, "table_adds": table_adds, "table_time": table_time,
            "time": res["total_time"] + table_time, "relations": res["relations"], "attempts": res["attempts"],
            "bound_2sqrtFN": 2 * math.sqrt(len(fb) * N), "rho_expected": math.sqrt(math.pi * N / 2)}


def run_rho(bits: int, reps: int = 5, label: str = "pdpsat/attack") -> list[dict]:
    rng = Rng(f"{label}/{bits}")
    E, N, G = random_prime_order_curve(bits, rng)
    kQ = rng.between(2, N - 1)
    Q = E.mul(kQ, G)
    out = []
    for i in range(reps):
        r = pollard_rho(E, N, G, Q, Rng(f"{label}/{bits}/rho/{i}"))
        assert r["k"] == kQ
        out.append({"bits": bits, "N": N, "method": "rho", "rep": i, **r, "rho_expected": math.sqrt(math.pi * N / 2)})
    return out


# Parameters per field size: (ell, m, k). Chosen to cover the cheap end of each family;
# the sweep in `grid` tries all of them and the report keeps the best per method.
PARAMS = {
    14: [(5, 2, 1), (6, 2, 1), (4, 3, 2), (5, 3, 2), (6, 3, 2), (4, 4, 2), (5, 4, 2)],
    16: [(6, 2, 1), (7, 2, 1), (5, 3, 2), (6, 3, 2), (7, 3, 2), (5, 4, 2), (6, 4, 2)],
    18: [(7, 2, 1), (8, 2, 1), (6, 3, 2), (7, 3, 2), (8, 3, 2), (5, 4, 2), (6, 4, 2)],
    20: [(8, 2, 1), (9, 2, 1), (6, 3, 2), (7, 3, 2), (8, 3, 2), (6, 4, 2), (7, 4, 2)],
    22: [(9, 2, 1), (7, 3, 2), (8, 3, 2), (9, 3, 2), (7, 4, 2)],
}


def grid(out_path: str, methods=("py", "prop"), log=print) -> None:
    done = set()
    try:
        for line in open(out_path):
            r = json.loads(line)
            done.add((r["bits"], r.get("ell"), r.get("m"), r.get("k"), r["method"], r.get("rep")))
    except FileNotFoundError:
        pass
    with open(out_path, "a") as f:
        for bits, params in PARAMS.items():
            if (bits, None, None, None, "rho", 0) not in done:
                for r in run_rho(bits):
                    f.write(json.dumps(r) + "\n")
                    log(f"{bits}b rho rep {r['rep']}: {r['adds']} adds, {r['time']:.2f}s")
                f.flush()
            for ell, m, k in params:
                for method in methods:
                    if (bits, ell, m, k, method, None) in done:
                        continue
                    r = run_ic(bits, ell, m, k, method)
                    f.write(json.dumps(r) + "\n")
                    f.flush()
                    log(f"{bits}b ell={ell} m={m} k={k} {method}: fb={r['fb']} {r['adds']} adds "
                        f"({r['adds'] / r['rho_expected']:.1f}x rho), {r['time']:.1f}s")


def report(rows: list[dict]) -> str:
    lines = ["| bits | rho: mean adds (time) | best IC, Python MITM: params, adds, x rho, time | "
             "best IC, SAT propagator: params, adds, x rho, time | 2 sqrt(F N) / rho at that F |",
             "|---|---|---|---|---|"]
    for bits in sorted({r["bits"] for r in rows}):
        rho = [r for r in rows if r["bits"] == bits and r["method"] == "rho"]
        ra = sum(r["adds"] for r in rho) / len(rho) if rho else None
        rt = sum(r["time"] for r in rho) / len(rho) if rho else None
        cells = [f"{ra:,.0f} ({rt:.2f} s)" if rho else "-"]
        bound = "-"
        for method in ("py", "prop"):
            ic = [r for r in rows if r["bits"] == bits and r["method"] == method]
            if not ic:
                cells.append("-")
                continue
            b = min(ic, key=lambda r: r["adds"])
            cells.append(f"l={b['ell']} m={b['m']} k={b['k']} F={b['fb']}: {b['adds']:,} adds, "
                         f"{b['adds'] / ra:.1f}x, {b['time']:.1f} s" if ra else "-")
            if method == "py" and ra:
                bound = f"{b['bound_2sqrtFN'] / ra:.1f}x"
        lines.append(f"| {bits} | " + " | ".join(cells) + f" | {bound} |")
    return "\n".join(lines)


if __name__ == "__main__":
    if sys.argv[1] == "grid":
        grid("results/attack.jsonl")
        print("GRID-DONE attack", flush=True)
    elif sys.argv[1] == "report":
        print(report([json.loads(l) for l in open(sys.argv[2] if len(sys.argv) > 2 else "results/attack.jsonl")]))
