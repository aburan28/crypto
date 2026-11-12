"""Two-level factor base: bound every witness of the witness tree to T < 2^w.

Ground truth. The factor-base points are P_i = k_i G, so a decomposition is a signed
relation between discrete logs mod N and the abscissa of every intermediate sum is a table
lookup. For a target R and a tree shape, `min_max_witness` returns the smallest B such that
some decomposition has all witnesses <= B (None if there is no decomposition at all); the
target is decomposable under bound w iff that B < 2^w. One pass therefore serves every w.
Leaves are strictly ordered by x as in the SAT encoding (x_1 < ... < x_m), the tree pairs
consecutive leaves, and a witness that is the point at infinity (P - P) is not allowed.

Shapes: "tree4" R = (P1 +- P2) +- (P3 +- P4), witnesses x(P1+-P2), x(P3+-P4);
        "chain3" R = (P1 +- P2) +- P3, witness x(P1+-P2);
        "tree3"  R = P1 +- (P2 +- P3), witness x(P2+-P3)  (what encode_multi builds for m=3).
`large_prime` (tree4 only) allows ONE of the two witnesses to be arbitrary.

Large-prime model. See `large_prime_model`.
"""

from __future__ import annotations

import json
import math
import statistics
import sys
import time
from pathlib import Path

from .ecc import factor_base
from .instances import instance
from .msweep import dlog_table
from .multim import _subprocess

SHAPES = {"tree4": 4, "chain3": 3, "tree3": 3}
SHAPE_OF = {("tree", 4): "tree4", ("chain", 3): "chain3", ("tree", 3): "tree3"}


class Ctx:
    """Per (bits, ell): factor base logs and the abscissa of every point, by discrete log."""

    def __init__(self, bits: int, ell: int):
        inst = instance(bits, "random", 0)
        self.E, self.N, self.G = inst.E, inst.N, inst.G
        self.bits, self.ell = bits, ell
        self.logs = dlog_table(self.E, self.G, self.N)  # point -> k
        self.xlog = {}  # k mod N -> x, defined for k and -k
        for P, k in self.logs.items():
            if P is not None:
                self.xlog[k] = P[0]
        self.fb = factor_base(self.E, ell)
        self.ks = [self.logs[P] for P in self.fb]  # ordered by x
        self.xs = [P[0] for P in self.fb]

    def target_log(self, t: int) -> int:
        return self.logs[instance(self.bits, "random", t).R]

    def witness(self, c: int):
        """x of the point with log c, or None for the identity."""
        return self.xlog.get(c % self.N)


def _canon(c: int, N: int) -> int:
    c %= N
    return min(c, N - c)


def min_max_witness(ctx: Ctx, kR: int, shape: str, large_prime=False):
    """Smallest bound B with a decomposition whose witnesses are all <= B, or None.
    large_prime (tree4 only): False = both witnesses bounded; "any" = at most one witness is
    unbounded (B is the smaller of the two); "A" / "B" = the witness of the lower / upper pair
    is the unbounded one (witness index 0 / 1 of encode_multi), B is the other's value."""
    N, ks = ctx.N, ctx.ks
    n = len(ks)
    best = None
    if shape in ("chain3", "tree3"):
        single = {}
        for i, k in enumerate(ks):
            single[_canon(k, N)] = i
        for i in range(n):
            for j in range(i + 1, n):
                for sg in (1, -1):
                    c = (ks[i] + sg * ks[j]) % N
                    wx = ctx.witness(c)
                    if wx is None:
                        continue
                    if best is not None and wx >= best:
                        continue
                    for r in (kR - c, kR + c):
                        s = single.get(_canon(r, N))
                        if s is None:
                            continue
                        # chain3: pair (i,j) are the two smallest, single above j; tree3: single below i
                        if (shape == "chain3" and s > j) or (shape == "tree3" and s < i):
                            # tree3: pair is (i,j) in the sorted tuple (s, i, j)
                            best = wx
        return best
    # tree4: pairs A=(i,j) lower, B=(k,l) upper, j < k
    by_c = {}
    for k in range(n):
        for l in range(k + 1, n):
            for sg in (1, -1):
                c = (ks[k] + sg * ks[l]) % N
                wx = ctx.witness(c)
                if wx is None:
                    continue
                by_c.setdefault(_canon(c, N), []).append((k, wx))
    for i in range(n):
        for j in range(i + 1, n):
            for sg in (1, -1):
                c1 = (ks[i] + sg * ks[j]) % N
                w1 = ctx.witness(c1)
                if w1 is None:
                    continue
                for r in (kR - c1, kR + c1):
                    for (k, w2) in by_c.get(_canon(r, N), ()):
                        if k > j:
                            v = {False: max(w1, w2), "any": min(w1, w2), "A": w2, "B": w1}[large_prime]
                            if best is None or v < best:
                                best = v
    return best


def decomposable(ctx: Ctx, kR: int, shape: str, w: int, large_prime=False) -> bool:
    b = min_max_witness(ctx, kR, shape, large_prime)
    return b is not None and b < (1 << w)


def bounded_fraction(bits: int, ell: int, shape: str, ws: list[int], targets: int = 50,
                     large_prime=False, ctx: Ctx | None = None) -> dict:
    ctx = ctx or Ctx(bits, ell)
    mins = [min_max_witness(ctx, ctx.target_log(t), shape, large_prime) for t in range(targets)]
    return {"bits": bits, "ell": ell, "shape": shape, "large_prime": large_prime, "targets": targets,
            "fb": len(ctx.fb), "min_witness": mins,
            "count": {w: sum(b is not None and b < (1 << w) for b in mins) for w in ws}}


def large_prime_model(p: int, F: int, P_full: float, conflicts_full: float, partial_cost: float = 1.0) -> dict:
    """Why the large-prime combination does not help here, in numbers.

    (a) Witness-tree relation with one unbounded witness: the leaves are still all factor-base
        points, so the relation is already complete and needs no partner. Two relations sharing
        the large witness are not needed; the variant only raises P(decomposable) from P_bounded
        to P_one_large at the price of an L-bit witness. No combination step exists.
    (b) Genuine partial relations (decompose R_i = sum of m-1 factor-base points + a large
        point W with arbitrary x): always exist, cost one sampling step each, but must collide
        on x(W). x(W) takes about V = p/2 values, so n partial relations give about n^2/(2V)
        colliding pairs (a pair gives a relation through W - W'); F pairs are needed ->
        n = sqrt(2 V F) = sqrt(p F) partial relations.  That already exceeds sqrt(p), the
        cost of Pollard rho on a group of order ~p, by a factor sqrt(F).
    """
    V = p / 2
    n_partial = math.sqrt(2 * V * F)
    return {"V": V, "F_needed": F, "partial_relations_needed": n_partial,
            "vs_rho_sqrt_p": n_partial / math.sqrt(p),
            "full_relations_needed": F / P_full if P_full else None,
            "sat_conflicts_for_full": F / P_full * conflicts_full if P_full else None}


# ---------------------------------------------------------------------------
# Measurements

# (m, shape-option, bits, ells)
GRID = [(3, 12, [4, 5, 6]), (3, 14, [5, 6]), (3, 16, [5, 6]),
        (4, 12, [4, 5]), (4, 14, [4, 5]), (4, 16, [4, 5])]


def ws_for(bits: int, ell: int) -> list[int]:
    return sorted({ell, ell + 2, ell + 4, bits // 2, bits} & {w for w in range(1, bits + 1)})


def run(grid, out_path: str, targets: int = 4, timeout: int = 300, log=print, large: bool = False) -> None:
    """Serial (one core). Ascending w; once every target at some w timed out, larger w are
    recorded as "skipped" (not run), since they only add search space."""
    done = set()
    if Path(out_path).exists():
        for line in open(out_path):
            r = json.loads(line)
            if r.get("kind") == "sat":
                done.add((r["m"], r["bits"], r["ell"], r["w"], r["target"], r.get("large_witness")))
    lw = 0 if large else None
    with open(out_path, "a") as f:
        for m, bits, ells in grid:
            for ell in ells:
                dead = False
                for w in ws_for(bits, ell):
                    if large and w == bits:
                        continue  # identical to the unbounded run
                    rs = []
                    nt = 2 if bits >= 16 and w >= bits // 2 else targets  # time budget: big w at 16 bits
                    for t in range(nt):
                        if (m, bits, ell, w, t, lw) in done:
                            continue
                        job = {"m": m, "bits": bits, "ell": ell, "target": t, "variant": f"w{w}" + ("L" if large else ""),
                               "options": ({} if w == bits else {"witness_bits": w, "large_witness": lw}) if True else {},
                               "timeout": timeout, "w": w}
                        if dead:
                            r = {**job, "status": "skipped"}
                        else:
                            r = _subprocess(job)
                        r.update(kind="sat", large_witness=lw)
                        rs.append(r)
                        f.write(json.dumps(r) + "\n")
                        f.flush()
                        log(f"m={m} {bits}b ell={ell} w={w} lw={lw} t{t} {r['status']} {r.get('solve_time', 0):.1f}s "
                            f"{r.get('conflicts', 0)} conflicts")
                    if rs and all(r["status"] == "timeout" for r in rs):
                        dead = True


def fraction_rows(grid, targets: int = 50) -> list[dict]:
    rows = []
    for m, bits, ells in grid:
        for ell in ells:
            ctx = Ctx(bits, ell)
            for shape in [s for s, mm in SHAPES.items() if mm == m]:
                for lp in ([False, "any", "A"] if m == 4 else [False]):
                    r = bounded_fraction(bits, ell, shape, ws_for(bits, ell), targets, lp, ctx)
                    r["kind"] = "fraction"
                    rows.append(r)
    return rows


def random_trials(bits: int, ell: int, m: int, targets: int = 10) -> float:
    """Blind sampling cost: mean over targets of C(FB, m) 2^m divided by the mean signed solution count."""
    from .msweep import count_solutions

    cs = [count_solutions(bits, t, ell, [m])["counts"][m] for t in range(targets)]
    return statistics.fmean(c["space"] for c in cs) / max(statistics.fmean(c["signed"] for c in cs), 1e-9)


def report(path: str = "results/twolevel.jsonl") -> str:
    rows = [json.loads(l) for l in open(path)]
    fr = {(r["bits"], r["ell"], r["shape"], r["large_prime"]): r for r in rows if r.get("kind") == "fraction"}
    sat = [r for r in rows if r.get("kind") == "sat"]
    out = ["| m | bits | ell | w | large | n | sat/unsat/timeout/skipped | P(bounded decomp.), 50 targets | mean conflicts (finished) | mean time (s) | conflicts per relation |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    keys = sorted({(r["m"], r["bits"], r["ell"], r["large_witness"] is not None, r["w"]) for r in sat},
                  key=lambda k: (k[0], k[1], k[2], k[3], k[4]))
    for m, bits, ell, large, w in keys:
        g = [r for r in sat if (r["m"], r["bits"], r["ell"], r["large_witness"] is not None, r["w"]) == (m, bits, ell, large, w)]
        cnt = {s: sum(r["status"] == s for r in g) for s in ("sat", "unsat", "timeout", "skipped")}
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        shape = "tree3" if m == 3 else "tree4"
        f = fr.get((bits, ell, shape, "A" if large else False))
        P = f["count"][str(w)] / f["targets"] if f and str(w) in f["count"] else None
        if fin:
            c = statistics.fmean(r["conflicts"] for r in fin)
            t = statistics.fmean(r["solve_time"] for r in fin)
            per = "inf (P=0)" if P == 0 else (f"{c / P:,.0f}" if P else "-")
            if cnt["timeout"] or cnt["skipped"]:
                per += " (partial)"
            cs, ts = f"{c:,.0f}", f"{t:.1f}"
        else:
            cs = ts = "-"
            per = "timeout"
        ps = "-" if P is None else f"{P:.2f} ({f['count'][str(w)]}/{f['targets']})"
        out.append(f"| {m} | {bits} | {ell} | {w}{'=L' if w == bits else ''} | {'A' if large else '-'} | {len(g)} | "
                   f"{cnt['sat']}/{cnt['unsat']}/{cnt['timeout']}/{cnt['skipped']} | {ps} | {cs} | {ts} | {per} |")
    return "\n".join(out)


if __name__ == "__main__":
    out = "results/twolevel.jsonl"
    if sys.argv[1] == "fractions":
        with open(out, "a") as f:
            for r in fraction_rows(GRID, 50):
                f.write(json.dumps(r) + "\n")
    elif sys.argv[1] == "sat":
        run(GRID, out, large=False)
    elif sys.argv[1] == "large":
        run([g for g in GRID if g[0] == 4], out, large=True)
    elif sys.argv[1] == "report":
        print(report())
        sys.exit()
    print("DONE", sys.argv[1], flush=True)
