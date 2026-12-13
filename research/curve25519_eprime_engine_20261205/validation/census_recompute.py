#!/usr/bin/env python3
"""Independent recomputation of covered_points.m2 for a sample of census cells (validator's own EC code).
Definition taken from subcensus() in src/bin/curve25519_family.rs at the validated commit:
  V = {(lo + v) mod p : 0 <= v < 2^t}; signed base = {(x, ±y) : x in V, y^2 = x^3 + a x + b solvable};
  m2 = #{R = P + Q : P, Q in base (repeats allowed), R != O, [r]R = O}.
usage: census_recompute.py <frozen_study_dir> <out.json> <j_max>"""
import glob, json, os, sys

FROZEN, OUT, JMAX = sys.argv[1], sys.argv[2], int(sys.argv[3])
CELLS = os.path.join(FROZEN, "cells")


def inv(x, p):
    return pow(x, p - 2, p)


def sqrt_mod(a, p):
    """p = 5 mod 8 (all three miniatures): Atkin's algorithm; returns None if a is a non-residue."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    v = pow(2 * a, (p - 5) // 8, p)
    i = 2 * a * v * v % p
    r = a * v * (i - 1) % p
    assert r * r % p == a
    return r


class W:
    def __init__(s, p, a, b):
        s.p, s.a, s.b = p, a, b

    def rhs(s, x):
        return (x * x % s.p * x + s.a * x + s.b) % s.p

    def add(s, P, Q):
        p = s.p
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0]:
            if (P[1] + Q[1]) % p == 0:
                return None
            l = (3 * P[0] * P[0] + s.a) * inv(2 * P[1], p) % p
        else:
            l = (Q[1] - P[1]) * inv((Q[0] - P[0]) % p, p) % p
        x = (l * l - P[0] - Q[0]) % p
        return (x, (l * (P[0] - x) - P[1]) % p)

    def mul(s, P, n):
        R = None
        while n:
            if n & 1:
                R = s.add(R, P)
            P = s.add(P, P)
            n >>= 1
        return R


two = {}
for f in glob.glob(os.path.join(CELLS, "twoisog_k*.json")):
    j = json.load(open(f))
    two[j["ext"]["k"]] = j

res = {"checked": 0, "mismatch": [], "cells": []}
for f in sorted(glob.glob(os.path.join(CELLS, "census_*.json"))):
    c = json.load(open(f))
    e = c["ext"]
    if e["j"] > JMAX:
        continue
    k, t, arm, lo = e["k"], e["t"], e["arm"], e["lo"]
    E = two[k]["E"] if arm in ("E", "E_aa") else two[k]["E2"]
    p, r = E["p"], E["r"]
    w = W(p, E["a"], E["b"])
    base = []
    cols = 0
    for v in range(1 << t):
        x = (lo + v) % p
        y = sqrt_mod(w.rhs(x), p)
        if y is None:
            continue
        cols += 1
        base.append((x, y))
        if y != 0:
            base.append((x, (-y) % p))
    sums = set()
    for P in base:
        for Q in base:
            R = w.add(P, Q)
            if R is not None:
                sums.add(R)
    m2 = sum(1 for R in sums if w.mul(R, r) is None)
    rec = {"cell": os.path.basename(f), "k": k, "t": t, "arm": arm, "lo": lo, "columns": (cols, c["columns"]),
           "base_points": (len(base), c["base_points"]), "m2": (m2, c["covered_points"]["m2"]),
           "v_size": (1 << t, c["v_size"]), "r": (r, c["r"]), "p": (p, c["p"])}
    ok = cols == c["columns"] and len(base) == c["base_points"] and m2 == c["covered_points"]["m2"] and (1 << t) == c["v_size"] and r == c["r"] and p == c["p"]
    rec["ok"] = ok
    res["checked"] += 1
    res["cells"].append(rec)
    if not ok:
        res["mismatch"].append(rec)
    print(("OK  " if ok else "BAD ") + rec["cell"], "m2", rec["m2"], "cols", rec["columns"], "pts", rec["base_points"], flush=True)
json.dump(res, open(OUT, "w"), indent=1)
print("checked", res["checked"], "mismatches", len(res["mismatch"]))
