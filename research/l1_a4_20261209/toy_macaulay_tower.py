#!/usr/bin/env python3
"""Iteration 12, track A: toy Macaulay/evaluation rank measurement of the
Kummer tower system (m = 2), the setting of DERIVED.md D1-D4.

By D1, F_p[y]/T == F_p^{V^m} with y_j = z^{2^j}; in the z-coordinates the
tower relations T are automatic (z^{2^{j+1}} - z^{2^j} and z^K - 1 vanish
identically on mu_K), so the m=2 tower system reduces to the single reduced
summation polynomial f(z1, z2) on the grid mu_K x mu_K. This script measures
the evaluation-rank growth: for each degree D, the rank over F_p of the set
{ z^k . f : k a monomial of total degree <= D } in the function space
F_p[z]/(z^K - 1) (x2) (dimension K^2), i.e. the Macaulay rank in the
isomorphic function-algebra presentation. D_sol(t) := first D with rank = K^2
is the toy solving degree; the table compares it against the DERIVED.md
bounds for Kummer m=2 (ffd = 4 for t >= 2; d_F <= 2t + 2; naive control
d_F >= 2^t) and against the L1 note's measured F4 solving-degree table.

f is the x-only elimination form
    f = [(x3+x1+x2)(x2-x1)^2 - (x1^3+a x1+b + x2^3+a x2+b)]^2
        - 4 (x1^3+a x1+b)(x2^3+a x2+b),
vanishing on every triple with P1+P2+P3 = O (it encodes (y2-y1)^2 and
(y1 y2)^2); with x_i = g z_i (g = 1) and x3 = xR fixed. Caveat: f may carry
extra components beyond the reduced S_3 (sign ambiguities of y), which can
only raise the rank; the measurement is an upper envelope of the reduced
system's solving degree.

Pure Python + numpy for the per-row mod-p reduction. Every number is toy
tier; no claim beyond the table.
"""
import json
import random
import sys

import numpy as np

def f_elim(x1, x2, x3, a, b, p):
    u1 = (pow(x1, 3, p) + a * x1 + b) % p
    u2 = (pow(x2, 3, p) + a * x2 + b) % p
    lhs = ((x3 + x1 + x2) * (x2 - x1) ** 2 - (u1 + u2)) % p
    return (lhs * lhs - 4 * u1 * u2) % p


def s3_candidate(x1, x2, x3, a, p):
    return (x1 * x2 + x1 * x3 + x2 * x3 - a) % p


def main():
    random.seed(20261210)
    p = 17
    out = {}
    for t in (2, 3, 4):
        K = 2 ** t
        mu = [z for z in range(p) if pow(z, K, p) == 1 and z != 0]
        # curve with a, b nonzero and s3 candidate checked numerically
        while True:
            a, b = random.randrange(1, p), random.randrange(1, p)
            if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0:
                break
        # valid triples P1+P2+P3=O
        def add(P, Q):
            if P is None or Q is None:
                return Q if P is None else P
            if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
                return None
            lam = (3 * P[0] * P[0] + a) * pow(2 * P[1], -1, p) % p if P == Q \
                else (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
            x3 = (lam * lam - P[0] - Q[0]) % p
            return (x3, (lam * (P[0] - x3) - P[1]) % p)
        pts = [(x, y) for x in range(p) for y in range(p)
               if (y * y - x * x * x - a * x - b) % p == 0]
        s3_ok = True
        for _ in range(200):
            P1, P2 = random.choice(pts), random.choice(pts)
            P12 = add(P1, P2)
            if P12 is None:
                continue
            P3 = (P12[0], (-P12[1]) % p)
            if P3 is None:
                continue
            if s3_candidate(P1[0], P2[0], P3[0], a, p) != 0:
                s3_ok = False
                break
        f_form = "s3_candidate" if s3_ok else "f_elim"
        xR = random.choice(pts)[0]
        g = 1
        # f as K x K coefficient matrix over F_p in (z1, z2)
        # rows are built directly from evaluations: row(monomial k) =
        # evaluation vector of (z^k * f) on the grid.
        grid = [(z1, z2) for z1 in mu for z2 in mu]
        fv = np.array([[ (s3_candidate((g*z1)%p, (g*z2)%p, xR, a, p) if s3_ok
                        else f_elim((g*z1)%p, (g*z2)%p, xR, a, b, p)) % p
                        for z1 in mu for z2 in mu] for _ in range(1)], dtype=np.int64)[0]
        # monomials z1^e1 z2^e2 with e1+e2 <= D, exponents reduced mod K
        def rank_upto(D):
            rows = []
            for e1 in range(D + 1):
                for e2 in range(D + 1 - e1):
                    # z^(e1,e2) * f evaluated on grid
                    v = np.empty(len(grid), dtype=np.int64)
                    for gi, (z1, z2) in enumerate(grid):
                        v[gi] = fv[gi] * pow(z1, e1, p) * pow(z2, e2, p) % p
                    rows.append(v % p)
            if not rows:
                return 0
            M = np.array(rows, dtype=np.int64)
            # mod-p row reduction against a growing basis
            basis = np.zeros((M.shape[1], M.shape[1]), dtype=np.int64)
            nb = 0
            inv = [pow(x, -1, p) if x else 0 for x in range(p)]
            for r in range(M.shape[0]):
                v = M[r] % p
                for b in range(nb):
                    piv = int(np.argmax(basis[b]))
                    # reduce v by basis row b
                    c = v[piv]
                    if c:
                        v = (v - c * basis[b]) % p
                nz = np.nonzero(v)[0]
                if nz.size:
                    piv = int(nz[0])
                    if nb == basis.shape[0]:
                        break
                    basis[nb] = v * inv[v[piv]] % p
                    # clear below in other basis rows
                    for b2 in range(nb + 1, basis.shape[0]):
                        c2 = int(basis[b2][piv])
                        if c2:
                            basis[b2] = (basis[b2] - c2 * basis[nb]) % p
                    nb += 1
                if nb == M.shape[1]:
                    break
            return nb
        D_sol = None
        curve = {}
        for D in range(1, 13):
            r = rank_upto(D)
            curve[D] = r
            if r == K * K and D_sol is None:
                D_sol = D
        out[f"t{t}"] = {"K": K, "dim": K * K, "f_form": f_form,
                        "D_sol": D_sol, "rank_curve": curve}
        print(f"t={t} K={K} f={f_form} D_sol={D_sol} curve={curve}")
    with open("toy_macaulay_tower.json", "w") as fh:
        json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
