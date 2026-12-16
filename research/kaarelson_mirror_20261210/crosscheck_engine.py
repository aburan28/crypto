#!/usr/bin/env python3
"""Iteration 35 cross-check: native engine_witness vs the reference
netlib.py (Spec.witness + Gad.value) on exhaustive small-p tuples.

For each configuration (p, a, b, m, R): enumerate the curve points with
x < B (B = least b with b^m >= p) exactly as engine_witness.rs does, form
all ordered m-tuples, compute the reference witness + gadget values, and
print a deterministic summary. The Rust binary prints the same summary;
the two must agree line for line (accept flag + all-identities-zero).

The reference par is choose_par(L); for these L (3, 4) it picks D = 2,
matching the Rust range check (d = cdiv(L+2, 2)).

Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
"""
import sys
from pathlib import Path

NET = Path("/home/adamburan/work/crypto/research/prime_cube_threshold_20261207/"
           "upstream_fast_ecdlp/scripts/network")
sys.path.insert(0, str(NET))
import netlib as nl  # noqa: E402

def cdiv(a, b): return -(-a // b)

CONFIGS = [(7, 1, 3, 2, (3, 2)), (13, 2, 3, 2, (4, 1)), (13, 2, 3, 3, (4, 1))]

def points(p, a, b, m):
    lo, hi = 1, 1 << (cdiv(p.bit_length(), m) + 1)
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** m >= p: hi = mid
        else: lo = mid + 1
    B = lo
    pts = []
    for x in range(B):
        rhs = (x * x * x + a * x + b) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))
    return pts, B

def tuples(lst, n):
    if n == 0: return [()]
    out = []
    for it in lst:
        for rest in tuples(lst, n - 1):
            out.append((it,) + rest)
    return out

def point_add(p, a, P, Q):
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0: return None
        lam = (3*x1*x1 + a) * pow(2*y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam*lam - x1 - x2) % p
    y3 = (lam*(x1 - x3) - y1) % p
    return (x3, y3)

def tuple_sum(p, a, tup):
    s = tup[0]
    for q in tup[1:]:
        s = point_add(p, a, s, q)
        if s is None: return None
    return s

lines = []
for (p, a, b, m, R) in CONFIGS:
    sp = nl.Spec(p, a, b, m, R, '')
    par = sp.par
    assert par.D == 2, f"choose_par picked D={par.D}, expected 2 (Rust hardcodes D=2)"
    pts, B = points(p, a, b, m)
    for tup in tuples(pts, m):
        vals = sp.witness(list(tup))
        if vals is None:
            lines.append(f"{p},{a},{b},{m},{R[0]},{R[1]},{list(tup)},none")
            continue
        all_zero = all(g.value(vals) == 0 for g in sp.G)
        lines.append(f"{p},{a},{b},{m},{R[0]},{R[1]},{list(tup)},some,{str(all_zero).lower()}")

# valid-decomposition pass: R := sum of the first enumerated tuple, so the
# all_zero=true acceptance path is exercised (the planted R above is off-curve).
for (p, a, b, m, R) in CONFIGS:
    sp = nl.Spec(p, a, b, m, R, '')
    pts, B = points(p, a, b, m)
    if len(pts) >= m:
        # scan for the first tuple that is a valid generic decomposition:
        # defined group-law sum S AND witness success (dx != 0, range check).
        for cand in tuples(pts, m):
            S = tuple_sum(p, a, list(cand))
            if S is None: continue
            sp2 = nl.Spec(p, a, b, m, S, '')
            vals = sp2.witness(list(cand))
            if vals is not None:
                all_zero = all(g.value(vals) == 0 for g in sp2.G)
                lines.append(f"VALID,{p},{a},{b},{m},{S[0]},{S[1]},{list(cand)},some,{str(all_zero).lower()}")
                break

print("\n".join(lines))
print(f"# total {len(lines)} tuples over {len(CONFIGS)} configs", file=sys.stderr)
