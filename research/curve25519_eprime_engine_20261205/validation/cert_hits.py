#!/usr/bin/env python3
"""Per-target certificate for the yield cells, independent of the solver (this validator's own EC code).
A target x-coordinate X is 'covered' iff X = x(P + Q) for some P, Q in the signed rational base over V = [lo, lo + 2^t)
(R = P+Q != O, [r]R = O; the x-frame is closed under negation so covered x-values are exactly the x of the m = 2 sums).
The engine's hit flag is (complete and not inconsistent). This script compares the two per target, for all targets of all 4 yield cells.
usage: cert_hits.py <study_dir> <out.json>"""
import json, os, sys
D, OUT = sys.argv[1], sys.argv[2]
def inv(x, p): return pow(x, p - 2, p)
def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    v = pow(2 * a, (p - 5) // 8, p); i = 2 * a * v * v % p; r = a * v * (i - 1) % p
    assert r * r % p == a; return r
class W:
    def __init__(s, p, a, b): s.p, s.a, s.b = p, a, b
    def rhs(s, x): return (x * x % s.p * x + s.a * x + s.b) % s.p
    def add(s, P, Q):
        p = s.p
        if P is None: return Q
        if Q is None: return P
        if P[0] == Q[0]:
            if (P[1] + Q[1]) % p == 0: return None
            l = (3 * P[0] * P[0] + s.a) * inv(2 * P[1], p) % p
        else: l = (Q[1] - P[1]) * inv((Q[0] - P[0]) % p, p) % p
        x = (l * l - P[0] - Q[0]) % p
        return (x, (l * (P[0] - x) - P[1]) % p)
    def mul(s, P, n):
        R = None
        while n:
            if n & 1: R = s.add(R, P)
            P = s.add(P, P); n >>= 1
        return R
two = {k: json.load(open(os.path.join(D, "cells", f"twoisog_k{k}.json"))) for k in (16, 18, 20)}
res = {"cells": [], "total_targets": 0, "total_mismatch": 0}
for t in (4, 5):
    for arm in ("E", "Ep"):
        c = json.load(open(os.path.join(D, "cells", f"yield_k16_t{t}_{arm}.json")))
        e = c["ext"]; assert (e["k"], e["t"], e["arm"], e["j"]) == (16, t, arm, 0)
        E = two[16]["E"] if arm == "E" else two[16]["E2"]
        w = W(E["p"], E["a"], E["b"]); r = E["r"]; lo = e["lo"]
        base = []
        for v in range(1 << t):
            x = (lo + v) % w.p; y = sqrt_mod(w.rhs(x), w.p)
            if y is None: continue
            base.append((x, y))
            if y: base.append((x, (-y) % w.p))
        covx = set()
        for P in base:
            for Q in base:
                R = w.add(P, Q)
                if R is not None and w.mul(R, r) is None: covx.add(R[0])
        mism = []; n_cov = n_hit = 0; hit_not_cov = 0; cov_not_hit = 0
        for i, rw in enumerate(c["per_target"]):
            X = rw["target_x"]                       # [] index
            cov = X in covx
            hit = bool(rw["complete"]) and not bool(rw["inconsistent"])
            n_cov += cov; n_hit += hit
            if cov != hit:
                mism.append((i, X, cov, hit)); hit_not_cov += hit and not cov; cov_not_hit += cov and not hit
        # also: every target must be an abscissa of an order-r point of this curve (sanity on the targets themselves)
        bad_targets = 0
        for rw in c["per_target"][:2000]:
            y = sqrt_mod(w.rhs(rw["target_x"]), w.p)
            if y is None or w.mul((rw["target_x"], y), r) is not None: bad_targets += 1
        row = {"cell": f"yield_k16_t{t}_{arm}", "n_targets": len(c["per_target"]), "covered_x_values": len(covx), "n_covered_targets": n_cov, "n_engine_hits": n_hit,
               "n_mismatch": len(mism), "hit_not_covered": hit_not_cov, "covered_not_hit": cov_not_hit, "first_mismatches": mism[:5],
               "targets_not_order_r_points_in_first_2000": bad_targets}
        res["cells"].append(row); res["total_targets"] += row["n_targets"]; res["total_mismatch"] += row["n_mismatch"]
        print(row, flush=True)
json.dump(res, open(OUT, "w"), indent=1)
print("TOTAL targets", res["total_targets"], "mismatches", res["total_mismatch"])
