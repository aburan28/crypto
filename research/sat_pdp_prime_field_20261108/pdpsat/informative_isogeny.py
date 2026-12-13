"""Feature battery: isogenies, p-adic lifts, quadratic twist and Frobenius trace.

Three families of candidate structure features for informative.py. Each is a function
of the curve and the point R' only (O(1) group operations per point, plus polynomial-time
precomputation per curve cached on ds.seed); none tests factor-base membership of R'
minus a factor-base point.

1. "isogeny". For l in {3, 5, 7, 11, 13} we look for a rational kernel polynomial of
   degree d = (l-1)/2: a product of irreducible factors of the l-division polynomial
   psi_l over F_p whose roots form the abscissas of a cyclic subgroup of order l (defined
   over F_p as a group, its points are not rational since N is prime). Candidates are
   products of equal-degree factors of psi_l (degree r | d) and are validated by building
   the codomain with Velu/Kohel and checking that images of random points lie on it and
   that phi is a homomorphism. For each l that exists we evaluate phi(R') with Kohel's
   formulas, written as traces in A = F_p[X]/(D):
       X' = x + Tr( v(X)/(x-X) + u(X)/(x-X)^2 ),  v = 6X^2 + 2a,  u = 4(X^3 + aX + b)
       Y' = y * dX'/dx,   E': a' = a - 5 Tr v,  b' = b - 7 Tr(u + X v)
   (Tr of a polynomial in X is a combination of power sums of the roots of D) and
   register x' size, x' mod 2/3/4/8, legendre(x') and y' mod 2.

   Degrees present (consistent with the Elkies criterion (t^2 - 4p / l) != -1):
   curve (18, 0): l = 7, 13 (t^2 - 4p = 0 mod l, a single isogeny each);
   curve (18, 1): l = 7, 11 (two isogenies each; the first by (a', b') is used).

2. "padic" (Smart's map, applied where it is NOT a homomorphism). Lift P = (x, y) to
   P~ in E(Z/p^2) with the integer x and a Hensel-lifted y, compute N*P~ in Jacobian
   coordinates mod p^2 (it reduces to O mod p, i.e. lies in E1 = kernel of reduction),
   and take t = -X Z / Y (the formal-group parameter -x/y), which is divisible by p;
   t/p mod p is the feature. For anomalous curves (N = p) psi(P) = t/p is a well-defined
   homomorphism E(F_p) -> F_p. Here N != p, and the value depends on the lift: two
   lifts P~, P~ + K with K in E1 give N*(P~ + K) = N*P~ + N*K, and since E1/E2 ~ (F_p, +)
   and N is invertible mod p, N*K runs over all of E1/E2 as K does. So t/p is an
   arbitrary function of the chosen lift and carries no group structure; it is tested as
   a "pseudo-random but deterministic" invariant only. A second lift (x + p) and the
   difference of the two values are also registered; the difference equals N * t(K)/p
   for the K separating the two lifts.

3. "twist-frobenius". The twist abscissa x*d mod p for the least non-square d (x viewed
   on the twist E^d: y^2 = x^3 + a d^2 x + b d^3, where x on E maps to d x), its size and
   residues; and x(t R') with t = p + 1 - N the Frobenius trace, size, residues, legendre.
"""

from __future__ import annotations

import warnings
from itertools import combinations

from .ecc import Curve, legendre, random_prime_order_curve
from .informative import CURVES, feature
from .rng import Rng

ISOGENY_PRIMES = (3, 5, 7, 11, 13)


# --- small polynomial arithmetic over F_p (coefficient lists, lowest degree first) -------

def _trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def _pmul(f, g, p):
    if not f or not g:
        return []
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                out[i + j] = (out[i + j] + a * b) % p
    return _trim(out)


def _pmod(f, D, p):
    """f mod D for monic D."""
    f = list(f)
    d = len(D) - 1
    for k in range(len(f) - 1, d - 1, -1):
        c = f[k]
        if c:
            for i in range(d + 1):
                f[k - d + i] = (f[k - d + i] - c * D[i]) % p
    return _trim(f[:d])


# --- division polynomials (sympy) and kernel polynomial search -------------------------

def _division_poly(E: Curve, l: int):
    """psi_l in F_p[x] for odd l, via the standard recursion tracking powers of y."""
    from sympy import GF, Poly, symbols

    x = symbols("x")
    p, a, b = E.p, E.a, E.b
    dom = GF(p)
    rhs = Poly(x**3 + a * x + b, x, domain=dom)
    # psi_n represented as (poly, e) meaning poly * y^e with e in {0, 1}
    psi = {
        0: (Poly(0, x, domain=dom), 0),
        1: (Poly(1, x, domain=dom), 0),
        2: (Poly(2, x, domain=dom), 1),
        3: (Poly(3 * x**4 + 6 * a * x**2 + 12 * b * x - a * a, x, domain=dom), 0),
        4: (Poly(4 * (x**6 + 5 * a * x**4 + 20 * b * x**3 - 5 * a * a * x**2 - 4 * a * b * x
                      - 8 * b * b - a**3), x, domain=dom), 1),
    }

    def mul(*fs):
        poly, e = Poly(1, x, domain=dom), 0
        for f, fe in fs:
            poly, e = poly * f, e + fe
        while e >= 2:
            poly, e = poly * rhs, e - 2
        return poly, e

    def sub(f, g):
        assert f[1] == g[1] or f[0].is_zero or g[0].is_zero
        return f[0] - g[0], max(f[1], g[1]) if not (f[0] - g[0]).is_zero else 0

    def get(n):
        if n in psi:
            return psi[n]
        m = n // 2
        if n % 2:  # psi_{2m+1} = psi_{m+2} psi_m^3 - psi_{m-1} psi_{m+1}^3
            A = mul(get(m + 2), get(m), get(m), get(m))
            B = mul(get(m - 1), get(m + 1), get(m + 1), get(m + 1))
            r = sub(A, B)
        else:  # psi_{2m} = psi_m (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2) / (2y)
            A = mul(get(m + 2), get(m - 1), get(m - 1))
            B = mul(get(m - 2), get(m + 1), get(m + 1))
            r = mul(get(m), sub(A, B))
            poly, e = r
            poly = poly * pow(2, -1, p)
            if e == 1:
                r = (poly, 0)
            else:
                q, rem = poly.div(rhs)
                assert rem.is_zero
                r = (q, 1)
        psi[n] = r
        return r

    f, e = get(l)
    assert e == 0
    return f.monic()


def _power_sums(D, p, kmax):
    """Newton: P_k = sum of k-th powers of the roots of monic D (lowest-first list)."""
    d = len(D) - 1
    # D = x^d + c_{d-1} x^{d-1} + ... ; e_i = (-1)^i c_{d-i}
    e = [1] + [((-1) ** i * D[d - i]) % p for i in range(1, d + 1)]
    P = [d % p]
    for k in range(1, kmax + 1):
        s = 0
        for i in range(1, min(k, d + 1)):
            s += (-1) ** (i - 1) * e[i] * P[k - i]
        if k <= d:
            s += (-1) ** (k - 1) * k * e[k]
        P.append(s % p)
    return P


class Isogeny:
    """Odd-degree isogeny E -> E' given by a kernel polynomial D (Kohel / Velu)."""

    def __init__(self, E: Curve, D: list[int], l: int):
        p, a, b = E.p, E.a, E.b
        self.E, self.D, self.l, self.p = E, D, l, p
        self.d = len(D) - 1
        self.P = _power_sums(D, p, max(3, 2 * self.d))
        P1, P2, P3 = self.P[1], self.P[2], self.P[3]
        v = (6 * P2 + 2 * a * self.d) % p
        w = (10 * P3 + 6 * a * P1 + 4 * b * self.d) % p
        self.E2 = Curve(p, a - 5 * v, b - 7 * w)
        self.v_poly = [2 * a % p, 0, 6]          # v(X) = 6X^2 + 2a
        self.u_poly = [4 * b % p, 4 * a % p, 0, 4]  # u(X) = 4(X^3 + aX + b)

    def _trace(self, f):
        return sum(c * self.P[i] for i, c in enumerate(f)) % self.p

    def __call__(self, Pt):
        if Pt is None:
            return None
        p, D, d = self.p, self.D, self.d
        x0, y0 = Pt
        # 1/(x0 - X) in A = Q(X)/D(x0), Q = (D(x0) - D(X))/(x0 - X)
        Dx0 = 0
        for c in reversed(D):
            Dx0 = (Dx0 * x0 + c) % p
        if Dx0 == 0:
            return None  # x0 is a kernel abscissa (cannot happen for rational points here)
        Q = [0] * d
        pw = [1] * (d + 1)
        for i in range(1, d + 1):
            pw[i] = pw[i - 1] * x0 % p
        for k in range(1, d + 1):
            ck = D[k]
            for j in range(k):
                Q[j] = (Q[j] + ck * pw[k - 1 - j]) % p
        inv = pow(Dx0, -1, p)
        w1 = _trim([c * inv % p for c in Q])
        w2 = _pmod(_pmul(w1, w1, p), D, p)
        w3 = _pmod(_pmul(w2, w1, p), D, p)
        vm, um = _pmod(self.v_poly, D, p), _pmod(self.u_poly, D, p)
        tv1 = self._trace(_pmod(_pmul(vm, w1, p), D, p))
        tu2 = self._trace(_pmod(_pmul(um, w2, p), D, p))
        tv2 = self._trace(_pmod(_pmul(vm, w2, p), D, p))
        tu3 = self._trace(_pmod(_pmul(um, w3, p), D, p))
        X = (x0 + tv1 + tu2) % p
        dX = (1 - tv2 - 2 * tu3) % p
        return (X, y0 * dX % p)


def find_isogenies(E: Curve, l: int, checks: int = 6, max_candidates: int = 4000) -> list[Isogeny]:
    """All rational l-isogenies found (validated), sorted by the codomain (a', b')."""
    from sympy import factor_list
    from sympy.utilities.exceptions import SymPyDeprecationWarning

    warnings.filterwarnings("ignore", category=SymPyDeprecationWarning)

    d = (l - 1) // 2
    psi = _division_poly(E, l)
    _, facs = factor_list(psi.as_expr(), psi.gen, modulus=E.p)
    by_deg = {}
    for f, mult in facs:
        deg = f.as_poly(psi.gen).degree()
        if d % deg == 0:
            coeffs = [int(c) % E.p for c in reversed(f.as_poly(psi.gen, modulus=E.p).all_coeffs())]
            inv = pow(coeffs[-1], -1, E.p)
            by_deg.setdefault(deg, []).append([c * inv % E.p for c in coeffs])
    rng = Rng(f"isogeny-check/{E.p}/{E.a}/{E.b}/{l}")
    pts = [E.random_point(rng) for _ in range(2 * checks)]
    found, seen = [], set()
    tried = 0
    for r, fs in sorted(by_deg.items()):
        for combo in combinations(fs, d // r):
            tried += 1
            if tried > max_candidates:
                break
            D = [1]
            for f in combo:
                D = _pmul(D, f, E.p)
            try:
                phi = Isogeny(E, D, l)
            except ValueError:
                continue
            if _validate(phi, pts):
                key = (phi.E2.a, phi.E2.b, tuple(D))
                if key not in seen:
                    seen.add(key)
                    found.append(phi)
    found.sort(key=lambda f: (f.E2.a, f.E2.b, f.D))
    return found


def _validate(phi: Isogeny, pts) -> bool:
    E, E2 = phi.E, phi.E2
    for i in range(0, len(pts), 2):
        P, Q = pts[i], pts[i + 1]
        iP, iQ, iPQ = phi(P), phi(Q), phi(E.add(P, Q))
        if not (E2.contains(iP) and E2.contains(iQ) and E2.contains(iPQ)):
            return False
        if E2.add(iP, iQ) != iPQ:
            return False
    return True


# --- per-curve cache --------------------------------------------------------------------

_ISO_CACHE: dict = {}


def isogenies_for(E: Curve) -> dict[int, Isogeny]:
    """{l: first rational l-isogeny} for l in ISOGENY_PRIMES (deterministic choice)."""
    key = (E.p, E.a, E.b)
    if key not in _ISO_CACHE:
        out = {}
        for l in ISOGENY_PRIMES:
            fs = find_isogenies(E, l)
            if fs:
                out[l] = fs[0]
        _ISO_CACHE[key] = out
    return _ISO_CACHE[key]


_IMG_CACHE: dict = {}


def _image(ds, P, l):
    key = (ds.seed, l, P)
    if key not in _IMG_CACHE:
        phi = isogenies_for(ds.E).get(l)
        _IMG_CACHE[key] = phi(P) if phi is not None else None
    return _IMG_CACHE[key]


# --- p-adic lift ------------------------------------------------------------------------

def hensel_lift(E: Curve, P, xlift: int):
    """(X, Y) mod p^2 on y^2 = x^3 + a x + b (a, b as integers), X = xlift, Y = y mod p lifted."""
    p = E.p
    M = p * p
    x, y = xlift % M, P[1]
    rhs = (x ** 3 + E.a * x + E.b) % M
    k = ((rhs - y * y) % M) // p * pow(2 * y, -1, p) % p
    Y = (y + k * p) % M
    assert (Y * Y - rhs) % M == 0
    return x, Y


def _jdouble(P, a, M):
    if P is None:
        return None
    X, Y, Z = P
    YY = Y * Y % M
    S = 4 * X * YY % M
    ZZ = Z * Z % M
    Mm = (3 * X * X + a * ZZ * ZZ) % M
    X3 = (Mm * Mm - 2 * S) % M
    Y3 = (Mm * (S - X3) - 8 * YY * YY) % M
    Z3 = 2 * Y * Z % M
    return (X3, Y3, Z3)


def _jadd(P, Q, a, M):
    if P is None:
        return Q
    if Q is None:
        return P
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    Z1Z1, Z2Z2 = Z1 * Z1 % M, Z2 * Z2 % M
    U1, U2 = X1 * Z2Z2 % M, X2 * Z1Z1 % M
    S1, S2 = Y1 * Z2 * Z2Z2 % M, Y2 * Z1 * Z1Z1 % M
    H, r = (U2 - U1) % M, (S2 - S1) % M
    if H == 0:
        return _jdouble(P, a, M) if r == 0 else None
    HH = H * H % M
    HHH = HH * H % M
    X3 = (r * r - HHH - 2 * U1 * HH) % M
    Y3 = (r * (U1 * HH - X3) - S1 * HHH) % M
    Z3 = Z1 * Z2 * H % M
    return (X3, Y3, Z3)


def jacobian_mul(k: int, P, a: int, M: int):
    R = None
    for bit in bin(k)[2:]:
        R = _jdouble(R, a, M)
        if bit == "1":
            R = _jadd(R, P, a, M)
    return R


def smart_value(E: Curve, N: int, P, xlift: int):
    """t(N * P~)/p in F_p for the lift with abscissa xlift, or None (prob ~1/p)."""
    p = E.p
    M = p * p
    X, Y = hensel_lift(E, P, xlift)
    R = jacobian_mul(N, (X, Y, 1), E.a, M)
    if R is None:
        return None
    X3, Y3, Z3 = R
    if Z3 % p != 0 or Y3 % p == 0:
        return None
    t = (-X3 * Z3 * pow(Y3, -1, M)) % M
    assert t % p == 0
    return t // p


_PADIC_CACHE: dict = {}


def _padic(ds, P, which):
    key = (ds.seed, P)
    if key not in _PADIC_CACHE:
        v1 = smart_value(ds.E, ds.N, P, P[0])
        v2 = smart_value(ds.E, ds.N, P, P[0] + ds.E.p)
        diff = None if v1 is None or v2 is None else (v1 - v2) % ds.E.p
        _PADIC_CACHE[key] = (v1, v2, diff)
    return _PADIC_CACHE[key][which]


# --- feature registration ---------------------------------------------------------------

def _leg(v, p):
    return None if v is None else legendre(v, p)


def _mod(v, q):
    return None if v is None else v % q


def _present_degrees():
    """Isogeny degrees present on at least one evaluation curve (computed at import)."""
    out = set()
    for bits, seed in CURVES:
        E, _, _ = random_prime_order_curve(bits, Rng(f"informative/{bits}/{seed}"))
        out |= set(isogenies_for(E))
    return sorted(out)


PRESENT = _present_degrees()


def _xp(ds, P, l):
    Q = _image(ds, P, l)
    return None if Q is None else Q[0]


for _l in PRESENT:
    feature(f"x(phi_{_l} R) size", "isogeny")(lambda ds, P, l=_l: _xp(ds, P, l))
    for _q in (2, 3, 4, 8):
        feature(f"x(phi_{_l} R) mod {_q}", "isogeny")(lambda ds, P, l=_l, q=_q: _mod(_xp(ds, P, l), q))
    feature(f"legendre x(phi_{_l} R)", "isogeny")(lambda ds, P, l=_l: _leg(_xp(ds, P, l), ds.E.p))
    feature(f"y(phi_{_l} R) mod 2", "isogeny")(
        lambda ds, P, l=_l: _mod((_image(ds, P, l) or (None, None))[1], 2))

for _i, _nm in ((0, "lift x"), (1, "lift x+p"), (2, "lift diff")):
    feature(f"smart {_nm} size", "padic")(lambda ds, P, i=_i: _padic(ds, P, i))
    for _q in (2, 3, 4):
        feature(f"smart {_nm} mod {_q}", "padic")(lambda ds, P, i=_i, q=_q: _mod(_padic(ds, P, i), q))
    feature(f"legendre smart {_nm}", "padic")(lambda ds, P, i=_i: _leg(_padic(ds, P, i), ds.E.p))


_NONSQ: dict = {}


def _nonsquare(p):
    if p not in _NONSQ:
        d = 2
        while legendre(d, p) != -1:
            d += 1
        _NONSQ[p] = d
    return _NONSQ[p]


def _twist_x(ds, P):
    return P[0] * _nonsquare(ds.E.p) % ds.E.p


def _trace_x(ds, P):
    Q = ds.E.mul(ds.E.p + 1 - ds.N, P)
    return None if Q is None else Q[0]


feature("twist abscissa x*d size", "twist-frobenius")(_twist_x)
for _q in (2, 3, 4, 8):
    feature(f"twist abscissa x*d mod {_q}", "twist-frobenius")(lambda ds, P, q=_q: _twist_x(ds, P) % q)
feature("x(tR) size", "twist-frobenius")(_trace_x)
for _q in (2, 3, 4, 8):
    feature(f"x(tR) mod {_q}", "twist-frobenius")(lambda ds, P, q=_q: _mod(_trace_x(ds, P), q))
feature("legendre x(tR)", "twist-frobenius")(lambda ds, P: _leg(_trace_x(ds, P), ds.E.p))
