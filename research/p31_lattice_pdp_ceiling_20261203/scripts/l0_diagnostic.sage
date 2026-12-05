"""
Decisive false-negative diagnostic (audit O4b): the shortest vector of the
*lattice of polynomials that vanish exactly at the planted root*.

L  = lattice of h with h(root) = 0 mod p^t (the attack lattice).
L0 = { h in L : h(root) = 0 over Z }  -- the sublattice an attacker would
     have to hit.  We know the root (planted), so L0 is computable.

Report lambda_1(L0) vs p^t/sqrt(w) vs the Gaussian-heuristic scale.  If
lambda_1(L0) < p^t/sqrt(w), a usable short vanishing vector exists and only
the reduction failed; if lambda_1(L0) >= p^t, the pivot theorem is confirmed
even with the root handed to the attacker.
"""
import json
import math
import random
import sys

from sage.all import PolynomialRing, ZZ, matrix, vector

P = 2**31 - 1
B = 1536
A0, B0 = -3, 21

R5 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
g1, g2, g3, g4, Xv = R5.gens()
S3 = (g1 - g2) ** 2 * Xv**2 - 2 * ((g1 + g2) * (g1 * g2 + A0) + 2 * B0) * Xv \
     + (g1 * g2 - A0) ** 2 - 4 * B0 * (g1 + g2)
S4 = S3.resultant(S3.subs({g1: g3, g2: g4}), Xv)
R4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))
R3 = PolynomialRing(ZZ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
ALPHA = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]


def sqrt_mod(v):
    r = pow(v, (P + 1) // 4, P)
    return r if (r * r - v) % P == 0 else None


def point(xx):
    rhs = (xx * xx * xx + A0 * xx + B0) % P
    y = sqrt_mod(rhs)
    return None if y is None else (xx, y)


def add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    xa, ya = Pt
    xb, yb = Qt
    if xa == xb:
        if (ya + yb) % P == 0:
            return None
        lam = (3 * xa * xa + A0) * pow(2 * ya, -1, P) % P
    else:
        lam = (yb - ya) * pow(xb - xa, -1, P) % P
    xc = (lam * lam - xa - xb) % P
    yc = (lam * (xa - xc) - ya) % P
    return (xc, yc)


def semaev3(xr):
    f = R3(R4(S4).subs({R4.gens()[3]: xr}))
    return R3({tuple(m): ((int(c) + P // 2) % P) - P // 2
               for m, c in f.dict().items()})


def run(t, X, seed):
    rng = random.Random(int(seed))
    pts = []
    while len(pts) < 3:
        p = point(rng.randrange(1, B + 1))
        if p:
            pts.append(p)
    R = add(add(pts[0], pts[1]), pts[2])
    if R is None:
        return None
    root = (pts[0][0], pts[1][0], pts[2][0])
    f = semaev3(R[0])
    assert int(f(*root)) % P == 0

    rows = []
    for j in range(t + 1):
        for a in ALPHA:
            rows.append(x1**a[0] * x2**a[1] * x3**a[2] * (f ** j) * (P ** (t - j)))
    cols = sorted({tuple(m) for r in rows for m in r.dict()})
    idx = {m: i for i, m in enumerate(cols)}
    # B_u: coefficient matrix with columns unscaled (integer)
    U = matrix(ZZ, len(rows), len(cols))
    for i, r in enumerate(rows):
        for m, c in r.dict().items():
            U[i, idx[tuple(m)]] = int(c)
    # r_m = root^m, the linear form h -> h(root)
    rvec = [root[0] ** m[0] * root[1] ** m[1] * root[2] ** m[2] for m in cols]
    g = U * vector(ZZ, rvec)                  # N-vector
    assert all(int(v) % (P ** t) == 0 for v in g)
    g = [int(v) // (P ** t) for v in g]       # phi(row) = h(root)/p^t
    N = U.nrows()
    # kernel basis of z -> z.g :  e_i*g_0 - e_0*g_i
    i0 = next(i for i, v in enumerate(g) if v != 0)
    Z = []
    for i in range(N):
        if i == i0:
            continue
        z = [0] * N
        z[i] = g[i0]
        z[i0] = -g[i]
        Z.append(z)
    L0 = matrix(ZZ, Z) * U
    t0 = __import__("time").time()
    L0r = L0.LLL()
    dt = __import__("time").time() - t0
    nrm = math.sqrt(sum(int(c) ** 2 for c in L0r[0]))
    return {"t": t, "X": X, "N": N, "cols": len(cols),
            "lam1_L0_bits": math.log2(nrm) if nrm else None,
            "p^t_bits": t * math.log2(P),
            "hg_bits": t * math.log2(P) - 0.5 * math.log2(len(cols)),
            "lam1_over_p^t": nrm / (P ** t),
            "lll_s": round(dt, 2)}


if __name__ == "__main__":
    out = []
    for t in (1, 2):
        for seed in (5, 6):
            r = run(t, B, seed)
            if r:
                out.append(r)
                print(json.dumps(r, default=int), flush=True)
    json.dump(out, open("l0_diagnostic.json", "w"), indent=2, default=int)
