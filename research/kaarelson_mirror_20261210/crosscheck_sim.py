#!/usr/bin/env python3
"""Iteration 36 cross-check: native engine_sim gadget_accept vs the reference
netlib.py Sim.gadget_accept, on the same witnesses.

For each config and tuple (same enumeration as engine_sim.rs): reference
Spec.witness -> reference Sim.gadget_accept per gadget -> deterministic line
identical to the Rust binary's stdout. The two must agree line for line
(accept flag + FA/MID/IB/CAR op counts are Rust-side accounting; the accept
flags are the cross-check).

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

# The Rust binary's op accounting (for the cross-check we only compare the
# accept flags; the Rust op counts are printed but the Python side recomputes
# the same accounting so the lines are byte-identical).
def rust_ops(sp, g, par):
    """Reproduce the Rust FA/MID/IB/CAR op counts for gadget_accept."""
    A1, A2, T = par.A1, par.A2, par.T
    nvars = len(g.vars)
    fa = A2 * nvars * A1
    mid = A2 * (A1 * (len(g.bil) + len(g.lin)) + A1 * nvars)
    ib = T * A2
    car = T
    return fa, mid, ib, car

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
    assert par.D == 2, f"choose_par picked D={par.D}, expected 2"
    sim = nl.Sim(sp)
    pts, B = points(p, a, b, m)
    for tup in tuples(pts, m):
        vals = sp.witness(list(tup))
        if vals is None:
            continue
        for g in sp.G:
            acc = sim.gadget_accept(g, vals)
            fa, mid, ib, car = rust_ops(sp, g, par)
            lines.append(f"{p},{a},{b},{m},{R[0]},{R[1]},{list(tup)},{g.name},{str(bool(acc)).lower()},{fa},{mid},{ib},{car}")
        full_acc = sim.accept(vals)
        # reproduce the Rust accept_full op accounting: chains are cheap (no
        # om-muls, not counted); sum gadget ops in order, short-circuit at the
        # first failing gadget (inclusive).
        tot = 0
        for g in sp.G:
            fa, mid, ib, car = rust_ops(sp, g, par)
            tot += fa + mid + ib + car
            if not sim.gadget_accept(g, vals):
                break
        lines.append(f"ACCEPT,{p},{a},{b},{m},{R[0]},{R[1]},{list(tup)},{str(bool(full_acc)).lower()},{tot}")

# VALID accept case: R := the group-law sum of a valid generic decomposition,
# so the accept=true path is exercised (the planted R above is off-curve).
for (p, a, b, m, R) in CONFIGS:
    sp = nl.Spec(p, a, b, m, R, '')
    pts, B = points(p, a, b, m)
    if len(pts) < m: continue
    for cand in tuples(pts, m):
        S = tuple_sum(p, a, list(cand))
        if S is None: continue
        sp2 = nl.Spec(p, a, b, m, S, '')
        sim2 = nl.Sim(sp2)
        vals = sp2.witness(list(cand))
        if vals is None: continue
        full_acc = sim2.accept(vals)
        lines.append(f"VALIDACCEPT,{p},{a},{b},{m},{S[0]},{S[1]},{list(cand)},{str(bool(full_acc)).lower()}")
        break

print("\n".join(lines))
print(f"# total {len(lines)} gadget evaluations", file=sys.stderr)
