"""
Planted-root experiment for the S_4 small-root lattice, benchmark curve.

For each beta: sample P1,P2,P3 with x-coordinates <= X = floor(p^beta),
set R = P1+P2+P3, and ask whether the shifted lattice built from
f = S_4(x1,x2,x3,xR) recovers an integer polynomial that vanishes at the
planted root over Z (Howgrave-Graham extraction).  Control: a random
polynomial with the same monomial support and a planted root.

Output: one JSON object per trial (JSONL), plus a summary.
"""
import json
import os
import random
import sys
import time
import math
from fractions import Fraction

from sage.all import PolynomialRing, ZZ, QQ, matrix, Integer

P = 2**31 - 1
A = -3
B_CURVE = 21
B = 1536


# ---------------------------------------------------------------- curve ops
def sqrt_mod(x):
    r = pow(x, (P + 1) // 4, P)
    return r if (r * r - x) % P == 0 else None


def point_from_x(x):
    rhs = (x * x * x + A * x + B_CURVE) % P
    y = sqrt_mod(rhs)
    return None if y is None else (x, y)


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
        lam = (3 * x1 * x1 + A) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return (x3, y3)


def random_point_with_x_at_most(X, rng):
    for _ in range(200):
        x = rng.randrange(1, X + 1)
        pt = point_from_x(x)
        if pt is not None:
            return pt
    return None


# ---------------------------------------------------------------- polynomials
R3 = PolynomialRing(ZZ, names=("x1", "x2", "x3"))
x1, x2, x3 = R3.gens()
R5 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4", "xv"))
y1, y2, y3, y4, Xv = R5.gens()
S3 = (y1 - y2) ** 2 * Xv**2 - 2 * ((y1 + y2) * (y1 * y2 + A) + 2 * B_CURVE) * Xv \
     + (y1 * y2 - A) ** 2 - 4 * B_CURVE * (y1 + y2)
S4 = S3.resultant(S3.subs({y1: y3, y2: y4}), Xv)
assert S4.total_degree() == 12
assert [S4.degree(v) for v in (y1, y2, y3, y4)] == [4, 4, 4, 4]
S4_3 = PolynomialRing(ZZ, names=("x1", "x2", "x3", "x4"))(S4)


def semaev3(xr):
    """S_4(x1,x2,x3,xR) with xR fixed, centered mod p, in ZZ[x1,x2,x3]."""
    f = R3(S4_3.subs({S4_3.parent().gens()[3]: xr}))
    d = {tuple(m): ((int(c) + P // 2) % P) - P // 2 for m, c in f.dict().items()}
    lead = (4, 4, 4)
    lc = d.get(lead, 0) % P
    if lc not in (0, 1):
        inv = pow(lc, -1, P)
        d = {m: ((c * inv + P // 2) % P) - P // 2 for m, c in d.items()}
    return R3(d)


def control_poly(xr, rng, coeff_bits=21):
    """Random polynomial with S_4's monomial support and a planted root."""
    supp = [tuple(m) for m in semaev3(xr).dict().keys()]
    lead = (4, 4, 4)
    coeffs = {m: rng.randrange(-(1 << coeff_bits), 1 << coeff_bits)
              for m in supp if tuple(m) != lead}
    coeffs[lead] = 1
    return coeffs


# ---------------------------------------------------------------- lattice
ALPHA = [(a, b, c) for a in range(4) for b in range(4) for c in range(4)]


def build_lattice(fdict, t, X):
    """Rows of x^a f^j p^(t-j), columns scaled by X^deg.  Returns (rows, meta)."""
    f_poly = R3({m: c for m, c in fdict.items()})
    rows = []
    for j in range(t + 1):
        fj = f_poly ** j
        for a in ALPHA:
            shift = x1**a[0] * x2**a[1] * x3**a[2] * fj * (P ** (t - j))
            rows.append(shift)
    cols = sorted(set(m for r in rows for m in r.dict().keys()),
                  key=lambda m: (m[0], m[1], m[2]))
    colidx = {m: i for i, m in enumerate(cols)}
    M = []
    for r in rows:
        v = [0] * len(cols)
        for m, c in r.dict().items():
            v[colidx[m]] = int(c) * (X ** (m[0] + m[1] + m[2]))
        M.append(v)
    return M, cols, f_poly


def run_trial(xr, root, t, X, mode, rng, coeff_bits=21):
    f = semaev3(xr)
    if mode == "control":
        cd = control_poly(xr, rng, coeff_bits)
        # plant the root: solve the coefficient of one monomial so that h(root)=0
        m0 = sorted(cd)[0]
        vals = {m: c for m, c in cd.items() if m != m0}
        s = sum(c * root[0]**m[0] * root[1]**m[1] * root[2]**m[2]
                for m, c in vals.items())
        den = root[0]**m0[0] * root[1]**m0[1] * root[2]**m0[2]
        if den == 0:
            return None
        cd[m0] = (-s * pow(den, -1, P)) % P
        f = R3({m: c for m, c in cd.items()})
    # check the planted root is a root mod p
    fr = int(f(root[0], root[1], root[2])) % P
    M, cols, f_poly = build_lattice(f.dict(), t, X)
    L = matrix(ZZ, M)
    t0 = time.time()
    Lr = L.LLL()
    dt = time.time() - t0
    # Howgrave-Graham test on the first few reduced rows
    norm_bound = (P ** t) / (len(cols) ** 0.5)
    hits = []
    best = None
    for i in range(Lr.nrows()):
        v = Lr[i]
        # unscale
        h = {}
        integral = True
        for j, c in enumerate(v):
            if c:
                m = cols[j]
                den = X ** (m[0] + m[1] + m[2])
                assert int(c) % den == 0, ("non-integral unscale", i, m, c)
                h[m] = int(c) // den
        hh = R3({m: ZZ(c) for m, c in h.items()})
        val = int(hh(root[0], root[1], root[2]))
        nrm = float(sum(c * c for c in v))
        if best is None or nrm < best[0]:
            best = (nrm, val == 0, i)
        if val == 0 and hh != 0:
            hits.append(i)
    return {
        "mode": mode,
        "t": t,
        "X": X,
        "beta": float(round(math.log(int(X), P), 4)),
        "dim_rows": Lr.nrows(),
        "dim_cols": Lr.ncols(),
        "lll_s": float(round(dt, 3)),
        "f_root_mod_p": fr,
        "hg_bound": norm_bound,
        "first_norm": best[0] if best else None,
        "hit_rows": hits,
        "recovered": bool(hits),
    }


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    out = sys.argv[3] if len(sys.argv) > 3 else "jm_trials.jsonl"
    rng = random.Random(seed)
    t_list = [int(v) for v in (sys.argv[4].split(",") if len(sys.argv) > 4 else ["1"])]
    betas = ([float(v) for v in sys.argv[5].split(",")] if len(sys.argv) > 5
             else [0.03, 0.07, 0.10, 0.13, 0.17, 0.20, 0.25, 0.30, 0.33, 0.3415])
    with open(out, "w") as fh:
        for beta in betas:
          X = int(round(P ** beta))
          for t in t_list:
            for mode in ("semaev", "control"):
                for k in range(trials):
                    pts = [random_point_with_x_at_most(X, rng) for _ in range(3)]
                    if any(p is None for p in pts):
                        continue
                    R = add(add(pts[0], pts[1]), pts[2])
                    if R is None:
                        continue
                    root = (pts[0][0], pts[1][0], pts[2][0])
                    rec = run_trial(R[0], root, t, X, mode, rng)
                    if rec is None:
                        continue
                    rec.update({"seed": seed, "beta_target": beta, "k": k,
                                "xR": R[0], "root": list(root)})
                    fh.write(json.dumps(rec, default=lambda o: int(o)) + "\n")
                    fh.flush()
                    print(json.dumps({k2: rec[k2] for k2 in
                                      ("beta_target", "mode", "k", "X", "recovered",
                                       "lll_s")}, default=lambda o: float(o)), flush=True)


if __name__ == "__main__":
    main()
