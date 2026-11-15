"""Feature battery "lattice" for informative.py: small-root lattices for the D_2 label.

D_2(x0) holds iff Semaev's S_3(u, v, x0) = 0 (mod p) has a root with 0 <= u, v < 2^ell
(ell = ELLS[2]). In symmetric variables e1 = u + v < X1 = 2^(ell+1), e2 = u v < X2 = 2^(2 ell)
and at fixed x0,

    f(e1, e2) = (e1^2 - 4 e2) x0^2 - 2 (e1 (e2 + a) + 2 b) x0 + (e2 - a)^2 - 4 b e1,

monic in e2^2. Three families of lattices are reduced per point (no factor-base points are
enumerated):

1. Linearization lattice  L = {m in Z^6 : <c(x0), m> = 0 mod p}, monomials
   (1, e1, e2, e1^2, e1 e2, e2^2), column j scaled by W_j = X2^2 / bound_j so that the
   genuine root vector (1, e1, e2, e1^2, e1 e2, e2^2) has every scaled entry <= X2^2.
   Features: log2 |b1|, log2(|b1| / det^(1/6)), and whether some LLL basis vector (unscaled,
   up to sign) is a consistent root vector (m0 = 1, m3 = m1^2, m4 = m1 m2, m5 = m2^2, m1, m2 in
   range) -- a genuine small root found directly.
2. Howgrave-Graham / Coppersmith shift lattice with k = 1: polynomials p * mono for the
   non-leading monomials and f * mono (leading term e2^2 * mono), all monomials of total degree
   <= 3 (dimension 10) or <= 4 (dimension 15), columns scaled by X1^i X2^j. Features:
   log2 |b1| - log2(p / sqrt(dim)) (HG applies only if this is < 0), and whether the first two
   reduced polynomials share an integer root in range (checked only when the HG condition
   holds; it never does here, see the report), and, because b1 is always the trivial vector
   p * 1 in this scaling, log2 of the shortest reduced vector whose polynomial is not 0 mod p,
   relative to the same bound.
3. Rational reconstruction of x0: Lagrange-Gauss reduction of {(a, b): a = b x0 mod p}
   (log2 lambda_1, log2 lambda_2 / lambda_1), and LLL of the 3-dim lattice of
   (c0, c1, c2) with c0 + c1 x0 + c2 x0^2 = 0 mod p (log2 of the first vector norm).

LLL is an exact integral LLL (Cohen, Alg. 2.6.7; delta = 99/100), implemented here.

Cost and subsampling: measured per point (pure Python, one core) lin6 ~0.1 ms, hg10 ~0.3 ms,
hg15 ~0.9 ms, the rational-reconstruction lattices < 0.05 ms -- all under the 2 ms budget, so
the reported rows come from the full harness over every class of both curves
(`python3 -m pdpsat.informative run pdpsat.informative_lattice`, n ~ 90,000 per curve). The
subset driver below (`run`) is kept for slower variants: it evaluates the features on a
deterministic random subset of SUBSET points of each curve (random.Random(SUBSET_SEED + curve
seed).sample), scores with permutation_z (200 permutations) on A and B and table_advantage
A -> B, and appends rows in the informative.evaluate format with "n" = subset size and
"subsample_seed" added.

    python3 -m pdpsat.informative run pdpsat.informative_lattice   # full evaluation (used)
    python3 -m pdpsat.informative_lattice sanity   # planted vs random feature means
    python3 -m pdpsat.informative_lattice run [n]  # subset driver, append rows
"""

from __future__ import annotations

import json
import math
import random
import sys
import time

from .informative import ELLS, feature

SUBSET = 5000
SUBSET_SEED = 20261115
DELTA_NUM, DELTA_DEN = 99, 100


# --- exact integral LLL -------------------------------------------------------------------

def lll(basis: list[list[int]], delta: tuple[int, int] = (DELTA_NUM, DELTA_DEN)) -> list[list[int]]:
    """LLL-reduce a basis of linearly independent integer row vectors (exact arithmetic).

    Integral LLL (Cohen, A Course in Computational Algebraic Number Theory, Alg. 2.6.7):
    dd[i+1] = Gram determinant of the first i+1 vectors, lam[k][j] = dd[j+1] * mu_kj.
    """
    dn, dd_ = delta
    b = [list(v) for v in basis]
    n = len(b)
    if n <= 1:
        return b

    def dot(x, y):
        return sum(p * q for p, q in zip(x, y))

    dd = [1] + [0] * n
    lam = [[0] * n for _ in range(n)]
    dd[1] = dot(b[0], b[0])
    k, kmax = 1, 0

    def red(k, l):
        L = lam[k][l]
        D = dd[l + 1]
        if 2 * abs(L) > D:
            q = (2 * L + D) // (2 * D)
            bl, bk = b[l], b[k]
            for i in range(len(bk)):
                bk[i] -= q * bl[i]
            lam[k][l] = L - q * D
            lk, ll = lam[k], lam[l]
            for i in range(l):
                lk[i] -= q * ll[i]

    while k < n:
        if k > kmax:
            kmax = k
            for j in range(k + 1):
                u = dot(b[k], b[j])
                for i in range(j):
                    u = (dd[i + 1] * u - lam[k][i] * lam[j][i]) // dd[i]
                if j < k:
                    lam[k][j] = u
                else:
                    if u == 0:
                        raise ValueError("vectors are linearly dependent")
                    dd[k + 1] = u
        red(k, k - 1)
        L = lam[k][k - 1]
        if dd_ * (dd[k + 1] * dd[k - 1] + L * L) < dn * dd[k] * dd[k]:
            # swap b_k, b_{k-1}
            b[k], b[k - 1] = b[k - 1], b[k]
            for j in range(k - 1):
                lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
            B = (dd[k - 1] * dd[k + 1] + L * L) // dd[k]
            for i in range(k + 1, kmax + 1):
                t = lam[i][k]
                lam[i][k] = (dd[k + 1] * lam[i][k - 1] - L * t) // dd[k]
                lam[i][k - 1] = (B * t + L * lam[i][k]) // dd[k + 1]
            dd[k] = B
            if k > 1:
                k -= 1
        else:
            for l in range(k - 2, -1, -1):
                red(k, l)
            k += 1
    return b


def gauss_reduce(u: tuple[int, int], v: tuple[int, int]) -> tuple[tuple[int, int], tuple[int, int]]:
    """Lagrange-Gauss reduction of a 2-dim lattice basis; returns (shortest, second)."""
    def n2(w):
        return w[0] * w[0] + w[1] * w[1]
    if n2(u) > n2(v):
        u, v = v, u
    while True:
        nu = n2(u)
        q = (2 * (u[0] * v[0] + u[1] * v[1]) + nu) // (2 * nu)
        v = (v[0] - q * u[0], v[1] - q * u[1])
        if n2(v) >= nu:
            return u, v
        u, v = v, u


def _log2norm(v) -> float:
    s = sum(c * c for c in v)
    return 0.5 * math.log2(s) if s else float("-inf")


# --- the polynomial f(e1, e2) at fixed x0 ------------------------------------------------

MONO6 = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]  # exponents (i, j) of e1^i e2^j


def f_coeffs(x0: int, a: int, b: int, p: int) -> dict:
    """Coefficients of f(e1, e2) = S_3 at fixed x0, reduced mod p, keyed by (i, j)."""
    c = {(0, 0): a * a - 4 * b * x0, (1, 0): -2 * a * x0 - 4 * b, (0, 1): -4 * x0 * x0 - 2 * a,
         (2, 0): x0 * x0, (1, 1): -2 * x0, (0, 2): 1}
    return {m: v % p for m, v in c.items()}


def bounds(ell: int) -> tuple[int, int]:
    return 1 << (ell + 1), 1 << (2 * ell)


def lin_basis(x0, a, b, p, ell):
    """Unscaled basis of {m : <c, m> = 0 mod p} (rows) and integer column weights W_j."""
    c = f_coeffs(x0, a, b, p)
    cv = [c[m] for m in MONO6]  # cv[5] == 1
    rows = []
    for i in range(5):
        r = [0] * 6
        r[i] = 1
        r[5] = -cv[i]
        rows.append(r)
    rows.append([0, 0, 0, 0, 0, p])
    X1, X2 = bounds(ell)
    M = X2 * X2
    W = [M // (X1 ** i * X2 ** j) for i, j in MONO6]
    return rows, W


def lin_reduce(x0, a, b, p, ell):
    rows, W = lin_basis(x0, a, b, p, ell)
    red = lll([[r[j] * W[j] for j in range(6)] for r in rows])
    logdet = math.log2(p) + sum(math.log2(w) for w in W)
    return red, W, logdet


def consistent_root(m, ell) -> bool:
    X1, X2 = bounds(ell)
    for s in (1, -1):
        v = [s * t for t in m]
        if v[0] == 1 and v[3] == v[1] ** 2 and v[4] == v[1] * v[2] and v[5] == v[2] ** 2 \
                and 0 <= v[1] < X1 and 0 <= v[2] < X2:
            return True
    return False


_lin_cache: dict = {}


def _lin(ds, P):
    key = (ds.seed, P[0])
    r = _lin_cache.get(key)
    if r is None:
        E = ds.E
        red, W, logdet = lin_reduce(P[0], E.a, E.b, E.p, ELLS[2])
        n1 = _log2norm(red[0])
        found = any(consistent_root([v[j] // W[j] for j in range(6)], ELLS[2]) for v in red)
        r = (n1, n1 - logdet / 6, int(found))
        if len(_lin_cache) > 200000:
            _lin_cache.clear()
        _lin_cache[key] = r
    return r


@feature("lin6: log2 |b1| (scaled)", "lattice")
def _lin_n1(ds, P):
    return _lin(ds, P)[0]


@feature("lin6: log2 |b1| / det^(1/6)", "lattice")
def _lin_ratio(ds, P):
    return _lin(ds, P)[1]


@feature("lin6: consistent small root in LLL basis", "lattice")
def _lin_found(ds, P):
    return _lin(ds, P)[2]


# --- Howgrave-Graham shift lattice --------------------------------------------------------

def _monos(deg):
    return [(i, t - i) for t in range(deg + 1) for i in range(t, -1, -1)]


def hg_basis(x0, a, b, p, ell, deg):
    """Rows: coefficient vectors (over monomials of total degree <= deg) of p * mono for
    non-leading monomials and f * mono with leading monomial e2^2 * mono. Columns are
    unscaled; returns (rows, monos)."""
    monos = _monos(deg)
    idx = {m: k for k, m in enumerate(monos)}
    c = f_coeffs(x0, a, b, p)
    rows = []
    for (i, j) in monos:
        if j >= 2:  # leading monomial of f * e1^i e2^(j-2) in lex(e2 > e1)
            r = [0] * len(monos)
            for (ci, cj), cv in c.items():
                r[idx[(ci + i, cj + j - 2)]] += cv
            rows.append(r)
        else:
            r = [0] * len(monos)
            r[idx[(i, j)]] = p
            rows.append(r)
    return rows, monos


def hg_reduce(x0, a, b, p, ell, deg):
    rows, monos = hg_basis(x0, a, b, p, ell, deg)
    X1, X2 = bounds(ell)
    S = [X1 ** i * X2 ** j for i, j in monos]
    red = lll([[r[k] * S[k] for k in range(len(S))] for r in rows])
    return red, monos, S


def _common_root_in_range(g1, g2, monos, ell) -> bool:
    """Integer root (e1, e2) in range shared by g1, g2 over Z (resultant in e2)."""
    import sympy
    X1, X2 = bounds(ell)
    e1, e2 = sympy.symbols("e1 e2")
    G1 = sum(c * e1 ** i * e2 ** j for c, (i, j) in zip(g1, monos))
    G2 = sum(c * e1 ** i * e2 ** j for c, (i, j) in zip(g2, monos))
    R = sympy.Poly(sympy.resultant(G1, G2, e2), e1)
    if R.is_zero:
        return False
    for r in sympy.roots(R, filter="Z"):
        if 0 <= r < X1:
            for s in sympy.roots(sympy.Poly(G1.subs(e1, r), e2), filter="Z"):
                if 0 <= s < X2 and G2.subs({e1: r, e2: s}) == 0:
                    return True
    return False


_hg_cache: dict = {}


def _hg(ds, P, deg):
    key = (ds.seed, P[0], deg)
    r = _hg_cache.get(key)
    if r is None:
        E = ds.E
        red, monos, S = hg_reduce(P[0], E.a, E.b, E.p, ELLS[2], deg)
        dim = len(monos)
        n1 = _log2norm(red[0])
        gap = n1 - (math.log2(E.p) - 0.5 * math.log2(dim))
        found = 0
        if gap < 0 and _log2norm(red[1]) < math.log2(E.p) - 0.5 * math.log2(dim):
            g1 = [red[0][k] // S[k] for k in range(dim)]
            g2 = [red[1][k] // S[k] for k in range(dim)]
            found = int(_common_root_in_range(g1, g2, monos, ELLS[2]))
        # shortest reduced vector whose polynomial is not 0 mod p (b1 is always p * 1 here)
        nt = [_log2norm(v) for v in red if any((v[k] // S[k]) % E.p for k in range(dim))]
        gap_nt = (min(nt) if nt else float("inf")) - (math.log2(E.p) - 0.5 * math.log2(dim))
        r = (gap, found, gap_nt)
        if len(_hg_cache) > 200000:
            _hg_cache.clear()
        _hg_cache[key] = r
    return r


@feature("hg10: log2 |b1| - log2(p/sqrt(dim)) [millibits, int]", "lattice")
def _hg10_gap(ds, P):
    # integer so that a constant value is one category: informative._bin ranks a constant
    # float into quantile bins by x order (an artifact seen in the first run)
    return int(round(1000 * _hg(ds, P, 3)[0]))


@feature("hg10: first two polys share root in range", "lattice")
def _hg10_found(ds, P):
    return _hg(ds, P, 3)[1]


@feature("hg10: shortest non-trivial (not 0 mod p) vs HG bound", "lattice")
def _hg10_nt(ds, P):
    return _hg(ds, P, 3)[2]


@feature("hg15: shortest non-trivial (not 0 mod p) vs HG bound", "lattice")
def _hg15_nt(ds, P):
    return _hg(ds, P, 4)[2]


@feature("hg15: log2 |b1| - log2(p/sqrt(dim)) [millibits, int]", "lattice")
def _hg15_gap(ds, P):
    # integer so that a constant value is one category: informative._bin ranks a constant
    # float into quantile bins by x order (an artifact seen in the first run)
    return int(round(1000 * _hg(ds, P, 4)[0]))


@feature("hg15: first two polys share root in range", "lattice")
def _hg15_found(ds, P):
    return _hg(ds, P, 4)[1]


# --- rational reconstruction lattices of x0 ------------------------------------------------

def _gauss(ds, P):
    u, v = gauss_reduce((ds.E.p, 0), (P[0], 1))
    return _log2norm(u), _log2norm(v) - _log2norm(u)


@feature("ratrec2: log2 lambda1 of {(a,b): a = b x0}", "lattice")
def _rr_l1(ds, P):
    return _gauss(ds, P)[0]


@feature("ratrec2: log2 lambda2/lambda1", "lattice")
def _rr_ratio(ds, P):
    return _gauss(ds, P)[1]


@feature("ratrec3: log2 |b1| of c0 + c1 x0 + c2 x0^2 = 0", "lattice")
def _rr3(ds, P):
    p, x = ds.E.p, P[0]
    red = lll([[p, 0, 0], [-x % p, 1, 0], [-(x * x) % p, 0, 1]])
    return _log2norm(red[0])


NAMES = [n for n in ("lin6: log2 |b1| (scaled)", "lin6: log2 |b1| / det^(1/6)",
                     "lin6: consistent small root in LLL basis",
                     "hg10: log2 |b1| - log2(p/sqrt(dim)) [millibits, int]", "hg10: first two polys share root in range",
                     "hg10: shortest non-trivial (not 0 mod p) vs HG bound",
                     "hg15: shortest non-trivial (not 0 mod p) vs HG bound",
                     "hg15: log2 |b1| - log2(p/sqrt(dim)) [millibits, int]", "hg15: first two polys share root in range",
                     "ratrec2: log2 lambda1 of {(a,b): a = b x0}", "ratrec2: log2 lambda2/lambda1",
                     "ratrec3: log2 |b1| of c0 + c1 x0 + c2 x0^2 = 0")]


# --- planted instances and the Gaussian-heuristic count -------------------------------------

def planted(ds, k: int, seed: int = 0):
    """k planted D_2 points: x(P +- Q) for random distinct factor-base P, Q (with (e1, e2))."""
    E, fb = ds.E, ds.fb[ELLS[2]]
    rnd = random.Random(seed)
    out = []
    while len(out) < k:
        P, Q = rnd.sample(fb, 2)
        R = E.add(P, Q if rnd.random() < 0.5 else E.neg(Q))
        if R is None or R[1] == 0:
            continue
        R = min(R, E.neg(R), key=lambda T: T[1])
        R = E.lift_x(R[0])
        out.append((R, P[0] + Q[0], P[0] * Q[0]))
    return out


def gaussian_count(logr: float, logdet: float, n: int = 6) -> float:
    """log2 of the Gaussian-heuristic count of lattice vectors of norm < 2^logr."""
    logvol = math.log2(math.pi ** (n / 2) / math.gamma(n / 2 + 1)) + n * logr
    return logvol - logdet


# --- driver -------------------------------------------------------------------------------

def _datasets():
    from . import informative as I
    return I.build(*I.CURVES[0]), I.build(*I.CURVES[1])


def sanity(k: int = 300):
    from . import informative as I
    A, _ = _datasets()
    fns = [(n, I.FEATURES[n][1]) for n in NAMES]
    plant = planted(A, k, seed=1)
    rnd = random.Random(2)
    rand = rnd.sample(A.points, k)
    lab = dict(zip((P[0] for P in A.points), A.labels[2]))
    neg = [P for P in rnd.sample(A.points, 4 * k) if not lab[P[0]]][:k]
    print(f"curve A: p={A.E.p} ({A.E.p.bit_length()} bits), ell={ELLS[2]}, planted={k}, random={k}, D2=0={len(neg)}")
    print(f"{'feature':50s} {'planted':>10s} {'random':>10s} {'D2=0':>10s}")
    for n, fn in fns:
        vals = [[fn(A, P) for P in S] for S in ([t[0] for t in plant], rand, neg)]
        print(f"{n:50s} " + " ".join(f"{sum(v) / len(v):10.4f}" for v in vals))
    # genuine root vector vs lattice: Gaussian heuristic
    ell = ELLS[2]
    X1, X2 = bounds(ell)
    logs, gh, n1s, inlat = [], [], [], 0
    for R, e1, e2 in plant:
        rows, W = lin_basis(R[0], A.E.a, A.E.b, A.E.p, ell)
        m = [e1 ** i * e2 ** j for i, j in MONO6]
        c = f_coeffs(R[0], A.E.a, A.E.b, A.E.p)
        inlat += sum(c[mm] * v for mm, v in zip(MONO6, m)) % A.E.p == 0
        lr = _log2norm([m[j] * W[j] for j in range(6)])
        logdet = math.log2(A.E.p) + sum(math.log2(w) for w in W)
        logs.append(lr)
        gh.append(gaussian_count(lr, logdet))
        n1s.append(_lin(A, R)[0])
    print(f"linearization: root vector in lattice for {inlat}/{k} planted; scaled det = 2^{logdet:.1f}, "
          f"det^(1/6) = 2^{logdet / 6:.2f}")
    print(f"  mean log2 |root vector| (scaled) = {sum(logs) / k:.2f} (min {min(logs):.2f}); "
          f"mean log2 |b1| = {sum(n1s) / k:.2f}")
    print(f"  Gaussian heuristic: log2 #(lattice vectors shorter than root) mean {sum(gh) / k:.1f}, "
          f"min {min(gh):.1f}")
    # same count unscaled: box count prod(2 bound_j) / p
    print(f"  box count: lattice points in the box |m_j| <= bound_j ~ prod(2 bound)/p = "
          f"2^{sum(math.log2(2 * X1 ** i * X2 ** j) for i, j in MONO6) - math.log2(A.E.p):.1f}")
    # expected number of spurious (e1, e2) roots of f mod p in the box
    print(f"  (e1, e2) box size X1 X2 = 2^{math.log2(X1 * X2):.0f} vs p = 2^{math.log2(A.E.p):.1f}: "
          f"~2^{math.log2(X1 * X2 / A.E.p):.1f} roots of f mod p per x0 in the box, D2 needs one with "
          f"e1^2 - 4 e2 a square")


def run(names=None, n: int = SUBSET, reps: int = 200, out="results/informative.jsonl"):
    from . import informative as I
    names = names or NAMES
    t0 = time.perf_counter()
    A, B = _datasets()
    print(f"datasets built in {time.perf_counter() - t0:.1f}s; |A|={len(A.points)} |B|={len(B.points)}", flush=True)
    subs = []
    for ds in (A, B):
        idx = sorted(random.Random(SUBSET_SEED + ds.seed).sample(range(len(ds.points)), n))
        subs.append(idx)
    ia, ib = subs
    pa = [A.points[i] for i in ia]
    pb = [B.points[i] for i in ib]
    labs = {j: ([A.labels[j][i] for i in ia], [B.labels[j][i] for i in ib]) for j in (2, 3)}
    print("subset densities: " + ", ".join(f"D{j}: A={sum(labs[j][0]) / n:.3f} B={sum(labs[j][1]) / n:.3f}"
                                         for j in (2, 3)), flush=True)
    for name in names:
        family, fn = I.FEATURES[name]
        t1 = time.perf_counter()
        fa = I._bin([fn(A, P) for P in pa])
        fb_ = I._bin([fn(B, P) for P in pb])
        ft = time.perf_counter() - t1
        rows = []
        for j in (2, 3):
            ya, yb = labs[j]
            mi, mu, z = I.permutation_z(fa, ya, reps)
            mib, _, zb = I.permutation_z(fb_, yb, reps, seed=1)
            adv = I.table_advantage(fa, ya, fb_, yb)
            r = {"feature": name, "family": family, "label": f"D{j}", "mi_bits": mi, "null_mean": mu, "z": z,
                 "mi_bits_heldout": mib, "z_heldout": zb, "heldout_advantage": adv, "feature_time": ft,
                 "n": n, "subsample_seed": SUBSET_SEED}
            rows.append(r)
            print(f"{family:12s} {name:50s} D{j}: I={mi:.2e} z={z:6.2f} | held-out z={zb:6.2f} adv={adv:+.4f} "
                  f"({ft:.0f}s)", flush=True)
        with open(out, "a") as f:  # whole lines, appended once per feature
            f.write("".join(json.dumps(r) + "\n" for r in rows))
    print("RUN-DONE", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "sanity":
        sanity(int(sys.argv[2]) if len(sys.argv) > 2 else 300)
    elif sys.argv[1] == "run":
        run(n=int(sys.argv[2]) if len(sys.argv) > 2 else SUBSET)
