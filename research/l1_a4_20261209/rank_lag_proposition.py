#!/usr/bin/env python3
"""Iteration 15, track A: rank-lag proposition evidence.

The iteration-15 question: does the column-side rank lag
    rank_D(tower_t) <= cols(t,D)^{1-rho+o(1)}   until D >= alpha*t
hold with a fixed rho > 0 in a window? Evidence gathered here:

(1) For each t = 2, 3, 4 (p = 17, K = 2^t, reduced S_3 in z-coordinates per
    iteration-13), compute the evaluation-rank curve rank_D = rank over F_p of
    {z^k f : deg k <= D} for D = 1..D_max (D_max extended until saturation,
    the first D with rank = K^2).
(2) Test the literal conjecture: is rank_D / cols(t,D) bounded away from 1 in
    any window, where cols(t,D) = C(D+2,2) is the number of monomials of total
    degree <= D?
(3) Test the reformulated structure: rank_D = cols(t,D) exactly for all
    D < D_sol(t) (full-rank window), with all the growth in the position of
    the saturation degree D_sol(t).

Toy tier, p = 17: [pcc:unverified]; no claim beyond the table.
"""
import json

import numpy as np

P = 17


def f_elim_val(x1, x2, x3, a, b):
    u1 = (pow(x1, 3, P) + a * x1 + b) % P
    u2 = (pow(x2, 3, P) + a * x2 + b) % P
    lhs = ((x3 + x1 + x2) * (x2 - x1) ** 2 - (u1 + u2)) % P
    return (lhs * lhs - 4 * u1 * u2) % P


def rank_curve(t, dmax):
    K = 2 ** t
    mu = [z for z in range(P) if pow(z, K, P) == 1 and z != 0]
    grid = [(z1, z2) for z1 in mu for z2 in mu]
    a, b = 2, 3  # iteration-12 choice (nonzero discriminant curve)
    xR = 5
    fv = [f_elim_val(z1 % P, z2 % P, xR, a, b) for z1, z2 in grid]
    inv = [pow(x, -1, P) if x else 0 for x in range(P)]
    curve = {}
    for D in range(1, dmax + 1):
        # fresh basis per D: rank of the monomial set {deg <= D}, computed
        # independently (same methodology as toy_macaulay_tower.py, so the
        # curves are comparable across iterations)
        basis = np.zeros((K * K, K * K), dtype=np.int64)
        nb = 0
        rows = []
        for e1 in range(D + 1):
            for e2 in range(D + 1 - e1):
                v = np.empty(len(grid), dtype=np.int64)
                for gi, (z1, z2) in enumerate(grid):
                    v[gi] = fv[gi] * pow(z1, e1, P) * pow(z2, e2, P) % P
                rows.append(v % P)
        M = np.array(rows, dtype=np.int64)
        for r in range(M.shape[0]):
            v = M[r] % P
            for bb in range(nb):
                piv = int(np.argmax(basis[bb]))
                c = v[piv]
                if c:
                    v = (v - c * basis[bb]) % P
            nz = np.nonzero(v)[0]
            if nz.size:
                piv = int(nz[0])
                basis[nb] = v * inv[v[piv]] % P
                for b2 in range(nb + 1, basis.shape[0]):
                    c2 = int(basis[b2][piv])
                    if c2:
                        basis[b2] = (basis[b2] - c2 * basis[nb]) % P
                nb += 1
            if nb == K * K:
                break
        curve[D] = nb
        if nb == K * K:
            break
    return curve, K * K


out = {}
for t in (2, 3, 4):
    # K^2 = 256 at t=4 needs C(D+2,2) >= 256, i.e. D >= 22; 28 leaves slack
    curve, dim = rank_curve(t, 28)
    sat = [D for D, r in curve.items() if r == dim]
    d_sol = min(sat) if sat else None
    dmax = d_sol if d_sol is not None else max(curve) + 1
    triangular = all(r == (D + 1) * (D + 2) // 2 for D, r in curve.items()
                     if D < dmax)
    ratios = {D: round(r / ((D + 1) * (D + 2) // 2), 4)
              for D, r in curve.items() if D <= min(dmax, 14)}
    out[f"t{t}"] = {"K": 2 ** t, "dim": dim, "D_sol": d_sol,
                    "full_rank_window": triangular,
                    "rank_curve": {str(k): v for k, v in curve.items()},
                    "ratios": {str(k): v for k, v in ratios.items()}}
    print(f"t={t} K={2**t} D_sol={d_sol} full_rank_below={triangular}")
    print(f"  curve={curve}")

with open("rank_lag_evidence.json", "w") as fh:
    json.dump(out, fh, indent=1)
