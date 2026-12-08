"""
Univariate Coppersmith on the specialised Semaev polynomial: the threshold
test at the benchmark's factor-base bound.

f(x) = S_4(x1*, x2*, x, x_R) has degree delta = 4 and a root x3* mod p.
Construction: shifts x^i f^j p^(t-j), 0 <= i < delta, 0 <= j <= t
(dimension N = delta*(t+1), square and triangular after X-scaling).

Exact determinant (before X-scaling):
    det = p^(delta*t(t+1)/2) * X^(N(N-1)/2)
The LLL/Howgrave-Graham sufficient condition det^(1/N) < p^t/sqrt(N) becomes
X < p^(1/delta) (the 2^(N/4) factor only sharpens it).  p^(1/4) = 215.3,
so X = 1536 is outside for every t.  The experiment checks this directly.
"""
import json
import math
import random
import sys
import time

from sage.all import PolynomialRing, ZZ, matrix

P = 2**31 - 1
A0 = -3
B0 = 21
B = 1536

R4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
g1, g2, g3, g4, Xv = R4.gens()
S3 = (g1 - g2) ** 2 * Xv**2 - 2 * ((g1 + g2) * (g1 * g2 + A0) + 2 * B0) * Xv \
     + (g1 * g2 - A0) ** 2 - 4 * B0 * (g1 + g2)
S4 = S3.resultant(S3.subs({g1: g3, g2: g4}), Xv)
S4_4 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))(S4)

R1 = PolynomialRing(ZZ, "x")
x = R1.gen()


def sqrt_mod(v):
    r = pow(v, (P + 1) // 4, P)
    return r if (r * r - v) % P == 0 else None


def point_from_x(xx):
    rhs = (xx * xx * xx + A0 * xx + B0) % P
    y = sqrt_mod(rhs)
    return None if y is None else (xx, y)


def add(Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = (3 * x1 * x1 + A0) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def rand_point(X, rng):
    for _ in range(500):
        xx = rng.randrange(1, X + 1)
        p = point_from_x(xx)
        if p is not None:
            return p
    return None


def univar(x1s, x2s, xr):
    acc = R1(0)
    for (a, b, c, d), co in S4_4.dict().items():
        acc += int(co) * (x1s ** a) * (x2s ** b) * (xr ** d) * (x ** c)
    return acc


def lattice(f, t, X):
    d = f.degree()
    rows = []
    for j in range(t + 1):
        fj = f ** j
        for i in range(d):
            rows.append(x**i * fj * (P ** (t - j)))
    cols = sorted(set((k[0] if isinstance(k, tuple) else int(k))
                      for r in rows for k in r.dict().keys()))
    idx = {m: i for i, m in enumerate(cols)}
    M = []
    for r in rows:
        v = [0] * len(cols)
        for k, c in r.dict().items():
            deg = k[0] if isinstance(k, tuple) else int(k)
            v[idx[deg]] = int(c) * (X ** deg)
        M.append(v)
    return M, cols, d


def centered(c):
    return ((int(c) + P // 2) % P) - P // 2


def trial(rootx, x1s, x2s, xr, t, X, rng):
    f = univar(x1s, x2s, xr)
    f = R1({k: centered(c) for k, c in f.dict().items()})
    # make monic mod p (Coppersmith requires a monic modulus polynomial)
    lc = int(f.leading_coefficient()) % P
    if lc != 1:
        inv = pow(lc, -1, P)
        f = R1({k: centered(c * inv) for k, c in f.dict().items()})
    assert int(f(rootx)) % P == 0, "root is not a root mod p"
    M, cols, d = lattice(f, t, X)
    L = matrix(ZZ, M)
    t0 = time.time()
    Lr = L.LLL()
    dt = time.time() - t0
    hits, diag = [], None
    w = len(cols)
    bound = float(P ** t) / math.sqrt(w)
    for i in range(Lr.nrows()):
        v = Lr[i]
        h = {}
        ok = True
        for j, c in enumerate(v):
            if c:
                deg = cols[j]
                den = X ** deg
                assert int(c) % den == 0, ("non-integral unscale", i, deg, c)
                h[deg] = int(c) // den
        hh = R1({k: ZZ(vv) for k, vv in h.items()})
        val = int(hh(rootx))
        if i == 0:
            diag = {"first_norm": float(sum(int(c) ** 2 for c in v)),
                    "hg_bound": bound, "first_value": val}
        if val == 0 and hh != 0:
            hits.append(i)
    return {"t": int(t), "X": int(X), "dim": int(Lr.nrows()),
            "lll_s": float(round(dt, 3)), "hit_rows": hits,
            "recovered": bool(hits)}, diag


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    out = sys.argv[2] if len(sys.argv) > 2 else "univariate.jsonl"
    rng = random.Random(seed)
    rows = []
    # Case A: inside the theorem (X < p^(1/4)); a root <= X must be recoverable.
    # Case B: at the benchmark B = 1536 > p^(1/4); the lattice must fail.
    for label, X in (("inside", 100), ("benchmark", B)):
        for k in range(10):
            pts = [rand_point(X, rng) for _ in range(3)]
            if any(q is None for q in pts):
                continue
            R = add(add(pts[0], pts[1]), pts[2])
            if R is None:
                continue
            x1s, x2s, x3s = pts[0][0], pts[1][0], pts[2][0]
            for t in (1, 2, 3, 5, 8, 12):
                rec, diag = trial(x3s, x1s, x2s, R[0], t, X, rng)
                rec.update({"case": label, "target_X": int(X), "k": k,
                            "rootx": int(x3s), "seed": seed, "diag": diag})
                rows.append(rec)
                print(json.dumps(rec, default=float), flush=True)
    with open(out, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, default=float) + "\n")


if __name__ == "__main__":
    main()
