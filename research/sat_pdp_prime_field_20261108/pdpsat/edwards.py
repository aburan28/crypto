"""Idea: torsion symmetry on twisted Edwards curves (Faugere, Gaudry, Huot, Renault 2014).

Curves. A twisted Edwards curve a x^2 + y^2 = 1 + d x^2 y^2 with a a square is
isomorphic over F_p to x^2 + y^2 = 1 + (d/a) x^2 y^2 by x -> sqrt(a) x, and y
is untouched, so every y-coordinate statement depends on d/a only; we take
a = 1 and d a NON-square. Then the curve is complete (the unified addition law
has no exceptional pairs), the affine points are all of E(F_p), the identity is
O = (0, 1), negation is (x, y) -> (-x, y), T2 = (0, -1) has order 2 and
T4 = (1, 0) has order 4 ((x, y) + T4 = (y, -x)). Since a d is a non-square the
Montgomery form B v^2 = u^3 + A u^2 + u (A = 2(1 + d)/(1 - d), B = 4/(1 - d))
has A^2 - 4 non-square, so T2 is the only rational point of order 2 and
E(F_p) is cyclic. We search for #E = 4N with N prime: E(F_p) = Z/4 x Z/N, the
cofactor h = 4 is the 4-torsion <T4>, like Curve25519 (h = 8) in miniature.

Summation polynomial. y is invariant under negation, so it plays the role of
Weierstrass x. Eliminating x from y(P1 + P2) = (y1 y2 - x1 x2)/(1 - d x1 x2 y1 y2)
(sympy, `derive_s3`) gives, after removing the extraneous factor d y1^2 y2^2 - 1,

    S3(y1, y2, y3) = d y1^2 y2^2 y3^2 - d (y1^2 y2^2 + y1^2 y3^2 + y2^2 y3^2)
                     + (y1^2 + y2^2 + y3^2) + 2 (d - 1) y1 y2 y3 - 1,

which vanishes iff +-P1 +- P2 +- P3 = O for points with those y's. P + T2 =
(-x, -y), so translating two of the three points by T2 changes the sum by
2 T2 = O: S3 is invariant under the even sign changes (Z/2)^2 and under S_3.
In the invariants w_i = y_i^2 and z = y1 y2 y3 (z^2 = w1 w2 w3) it is LINEAR:

    S3 = d e3(w) - d e2(w) + e1(w) + 2 (d - 1) z - 1     (5 monomials, total degree 1),

against Semaev's Weierstrass S3 (13 monomials, degree 2 in each x_i). With the
target fixed (y3 = yR, wR = yR^2), unknowns y1, y2:

    in e1 = y1 + y2, e2 = y1 y2 (variant `edy`):
        (1 - d wR) e1^2 + d (wR - 1) e2^2 + 2 ((d - 1) yR + d wR - 1) e2 + (wR - 1)
    in s = w1 + w2 and z = y1 y2 (variant `invw-z`, z^2 = w1 w2 asserted):
        d (wR - 1) z^2 + (1 - d wR) s + 2 (d - 1) yR z + (wR - 1)
    z eliminated, in s, q = w1 w2 (variants `invw`, `invy-T2`):
        (d (wR - 1) q + (1 - d wR) s + wR - 1)^2 - 4 (d - 1)^2 wR q
        = S3(y1, y2, yR) * S3(y1, y2, -yR).

The last one has degree 2 in each w_i, exactly the shape of Weierstrass S3 in
x_i: w = y^2 is a coordinate on the 2-isogenous curve E/<T2>, and that is all
the symmetry buys. For m = 3, S4 = Res_T(S3(y1, y2, T), S3(T, y3, yR)) has 35
monomials of degree 4 in each y_i; in invariants S4 = A(s1, s2, s3) + z B(s1, s2, s3)
with s_k = e_k(w), z = y1 y2 y3, A 10 monomials (degree 2 in each s_k), B 4
(degree 1): 14 monomials against 25 for S4 in e1, e2, e3 of y and 35 for Weierstrass S4.
Eliminating z, A^2 - s3 B^2 = S4(.., yR) S4(.., -yR), degree 4 in each w_i.

Relations modulo torsion. A solution of an invariant encoding only fixes each
point up to T2 (w = y^2 forgets the sign of y, i.e. P versus P + T2), so it is
a relation R = e1 P1 + e2 P2 + T with T in {O, T2}: a relation in E/<T2>, not
in E. That is still a relation for the DLP. Let G have prime order N, h = 4,
gcd(h, N) = 1, and R = aG + bQ. Multiplying by h kills every T in E[h] (and
E[h] = <T4> contains T2): hR = e1 hP1 + e2 hP2, and hR = (ha)G + (hb)Q, hP_i
lie in <G>. So with unknowns log_G(hP_i) the linear system is the usual one
(equivalently project with c = h (h^{-1} mod N), the identity on <G> and zero
on E[h]). The factor base in the quotient is a set of classes {+-P, +-P + T2}
(for E/<T2>) or {+-P + E[4]} (for E/E[4]); a class whose projection is O
(the torsion points themselves) carries no information, and y = 1 (O, T2) is
never in a factor base here. Relations modulo E[4] would also need the targets
R + T4, whose y is -x(R): one more call per target with yR' = x(R), which is
not done here; the brute force reports how many relations that would add.

Factor bases, all of the same size n = |{points with x_W < 2^ell}| on the
Weierstrass model W of the same curve (baseline `weier`, encode.py, table):
  y-unknowns  (`edy`, `invy-T2`): the n smallest y >= 0, y != 1, with
              (1 - y^2)/(1 - d y^2) a square: one class {(+-x, y)} each. The
              translate by T2 has y' = -y = p - y, never small, so "small y" picks
              exactly one representative per T2-orbit {y, -y}: the canonical
              choice is the representative in [0, p/2). Hence `edy` (exact) and
              `invy-T2` (mod T2) have the SAME factor base and search space, and
              `invy-T2` accepts the targets R and R + T2 at once.
  w-unknowns  (`invw`, `invw-z`): the n smallest w = y^2 (w != 1, w a square,
              (1 - w)/(1 - d w) a square), one class {+-P, +-P + T2} each. About a
              quarter of all w are admissible, against a half of all y, so the
              unknowns need one bit more for the same n.
Every encoding forbids, by one clause per value, the values below 2^width that
are not in its factor base (the `table` option of encode.py), and imposes
u1 <= u2 <= ... (symmetry). With the table every unknown is the coordinate of
a rational point, so no twist solutions can appear; every model is checked by
point arithmetic regardless and blocked if it fails.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from dataclasses import dataclass, field
from itertools import combinations_with_replacement, product
from pathlib import Path

from .cnf import CNF, Bits, value_of
from .ecc import Curve, curve_order, factor_base, is_prime, legendre, random_prime, sqrt_mod
from .elimination import Poly, p_add, p_const, p_mul, p_sub, p_var, symmetrize
from .encode import PolyBuilder
from .rng import Rng
from .semaev import Monomials, evaluate

EdPoint = tuple[int, int]  # affine (x, y); the identity is (0, 1), never None

# ---------------------------------------------------------------------------
# S3 as monomial tables. A coefficient {(i, 0): c} means c * d^i (the second
# slot is unused), so semaev.coefficient_mod(c, d, 0, p) evaluates it.
# Derived by `derive_s3` (sympy) and checked against it in the tests.

# S3 in y1, y2, y3: exponents (i, j, k) for y1^i y2^j y3^k.
S3_PLAIN: Monomials = [
    ({(1, 0): 1}, (2, 2, 2)),
    ({(1, 0): -1}, (2, 2, 0)),
    ({(1, 0): -1}, (2, 0, 2)),
    ({(1, 0): -1}, (0, 2, 2)),
    ({(0, 0): 1}, (2, 0, 0)),
    ({(0, 0): 1}, (0, 2, 0)),
    ({(0, 0): 1}, (0, 0, 2)),
    ({(1, 0): 2, (0, 0): -2}, (1, 1, 1)),
    ({(0, 0): -1}, (0, 0, 0)),
]

# In e1 = y1 + y2, e2 = y1 y2 and y3: exponents for e1^i e2^j y3^k.
S3_SYMMETRIC: Monomials = [
    ({(1, 0): -1}, (2, 0, 2)),
    ({(0, 0): 1}, (2, 0, 0)),
    ({(1, 0): 1}, (0, 2, 2)),
    ({(1, 0): -1}, (0, 2, 0)),
    ({(1, 0): 2}, (0, 1, 2)),
    ({(1, 0): 2, (0, 0): -2}, (0, 1, 1)),
    ({(0, 0): -2}, (0, 1, 0)),
    ({(0, 0): 1}, (0, 0, 2)),
    ({(0, 0): -1}, (0, 0, 0)),
]

# Fully invariant: e1, e2, e3 of w_i = y_i^2 and z = y1 y2 y3. Exponents (e1, e2, e3, z).
S3_INVARIANT: Monomials = [
    ({(0, 0): 1}, (1, 0, 0, 0)),
    ({(1, 0): -1}, (0, 1, 0, 0)),
    ({(1, 0): 1}, (0, 0, 1, 0)),
    ({(1, 0): 2, (0, 0): -2}, (0, 0, 0, 1)),
    ({(0, 0): -1}, (0, 0, 0, 0)),
]

# Target fixed, in s = w1 + w2, z = y1 y2 (z^2 = w1 w2) and yR: exponents (s, z, yR).
S3_INV_Z: Monomials = [
    ({(1, 0): -1}, (1, 0, 2)),
    ({(0, 0): 1}, (1, 0, 0)),
    ({(1, 0): 1}, (0, 2, 2)),
    ({(1, 0): -1}, (0, 2, 0)),
    ({(1, 0): 2, (0, 0): -2}, (0, 1, 1)),
    ({(0, 0): 1}, (0, 0, 2)),
    ({(0, 0): -1}, (0, 0, 0)),
]

# z eliminated: S3(y1, y2, yR) S3(y1, y2, -yR) in s = w1 + w2, q = w1 w2, wR = yR^2.
# Exponents (s, q, wR).
S3_INV_T2: Monomials = [
    ({(2, 0): 1}, (2, 0, 2)),
    ({(1, 0): -2}, (2, 0, 1)),
    ({(0, 0): 1}, (2, 0, 0)),
    ({(2, 0): -2}, (1, 1, 2)),
    ({(2, 0): 2, (1, 0): 2}, (1, 1, 1)),
    ({(1, 0): -2}, (1, 1, 0)),
    ({(1, 0): -2}, (1, 0, 2)),
    ({(1, 0): 2, (0, 0): 2}, (1, 0, 1)),
    ({(0, 0): -2}, (1, 0, 0)),
    ({(2, 0): 1}, (0, 2, 2)),
    ({(2, 0): -2}, (0, 2, 1)),
    ({(2, 0): 1}, (0, 2, 0)),
    ({(1, 0): 2}, (0, 1, 2)),
    ({(2, 0): -4, (1, 0): 4, (0, 0): -4}, (0, 1, 1)),
    ({(1, 0): 2}, (0, 1, 0)),
    ({(0, 0): 1}, (0, 0, 2)),
    ({(0, 0): -2}, (0, 0, 1)),
    ({(0, 0): 1}, (0, 0, 0)),
]


def derive_s3() -> dict[str, Monomials]:
    """Re-derive the tables above with sympy (imported here only)."""
    from sympy import Poly as SPoly, expand, factor_list, symbols

    x1, x2, y1, y2, y3, d, e1, e2, s, q, z, yR, wR, E1, E2, E3 = symbols(
        "x1 x2 y1 y2 y3 d e1 e2 s q z yR wR E1 E2 E3")
    f = lambda y: (1 - y**2) / (1 - d * y**2)  # noqa: E731  x^2 as a function of y
    # y(P1 + P2) = y3  <=>  y3 - y1 y2 = x1 x2 (d y1 y2 y3 - 1); square and use x_i^2 = f(y_i).
    raw = expand((y3 - y1 * y2) ** 2 * (1 - d * y1**2) * (1 - d * y2**2)
                 - (1 - y1**2) * (1 - y2**2) * (1 - d * y1 * y2 * y3) ** 2)
    del f
    factors = [g for g, _ in factor_list(raw)[1] if SPoly(g, y3).degree() > 0]
    assert len(factors) == 1
    s3 = factors[0]
    if SPoly(s3, y1, y2, y3).coeff_monomial(1) == 1:  # normalise the sign: constant term -1
        s3 = -s3

    def table(expr, vs):
        out = []
        for mon, c in SPoly(expand(expr), *vs).terms():
            out.append(({(k[0], 0): int(v) for k, v in SPoly(c, d).terms()}, tuple(mon)))
        return out

    sym = (d * e2**2 * y3**2 - d * e2**2 - d * (e1**2 - 2 * e2) * y3**2 + (e1**2 - 2 * e2) + y3**2
           + 2 * (d - 1) * e2 * y3 - 1)
    assert expand(sym.subs({e1: y1 + y2, e2: y1 * y2}) - s3) == 0
    inv = d * E3 - d * E2 + E1 + 2 * (d - 1) * z - 1
    assert expand(inv.subs({E1: y1**2 + y2**2 + y3**2, E2: y1**2 * y2**2 + y1**2 * y3**2 + y2**2 * y3**2,
                            E3: y1**2 * y2**2 * y3**2, z: y1 * y2 * y3}) - s3) == 0
    invz = d * (yR**2 - 1) * z**2 + (1 - d * yR**2) * s + 2 * (d - 1) * yR * z + yR**2 - 1
    assert expand(invz.subs({s: y1**2 + y2**2, z: y1 * y2}) - s3.subs(y3, yR)) == 0
    invt2 = (q * d * (wR - 1) + s * (1 - d * wR) + (wR - 1)) ** 2 - 4 * (d - 1) ** 2 * wR * q
    assert expand(invt2.subs({s: y1**2 + y2**2, q: y1**2 * y2**2, wR: y3**2})
                  - s3 * s3.subs(y3, -y3)) == 0
    return {"plain": table(s3, [y1, y2, y3]), "symmetric": table(sym, [e1, e2, y3]),
            "invariant": table(inv, [E1, E2, E3, z]), "inv_z": table(invz, [s, z, yR]),
            "inv_t2": table(invt2, [s, q, wR])}


def s3(p: int, d: int, y1: int, y2: int, y3: int) -> int:
    """S3 in Edwards y-coordinates, from the closed form."""
    w1, w2, w3 = y1 * y1 % p, y2 * y2 % p, y3 * y3 % p
    return (d * w1 * w2 % p * w3 - d * (w1 * w2 + w1 * w3 + w2 * w3) + w1 + w2 + w3
            + 2 * (d - 1) * y1 * y2 % p * y3 - 1) % p


# ---------------------------------------------------------------------------
# S4 (m = 3) at run time, mod p, with yR folded in. Ring: 3 variables.


def _s3_quadratic_in_T(p: int, d: int, u: Poly, v: Poly, n: int) -> tuple[Poly, Poly, Poly]:
    """S3(u, v, T) = A T^2 + B T + C."""
    u2, v2 = p_mul(u, u, p), p_mul(v, v, p)
    u2v2 = p_mul(u2, v2, p)
    dd = p_const(d, n, p)
    A = p_add(p_sub(p_mul(dd, u2v2, p), p_mul(dd, p_add(u2, v2, p), p), p), p_const(1, n, p), p)
    B = p_mul(p_const(2 * (d - 1), n, p), p_mul(u, v, p), p)
    C = p_sub(p_add(p_add(u2, v2, p), p_mul(p_const(-d, n, p), u2v2, p), p), p_const(1, n, p), p)
    return A, B, C


def s4_plain(p: int, d: int, yR: int) -> Poly:
    """Res_T(S3(y1, y2, T), S3(T, y3, yR)) in y1, y2, y3: degree 4 in each, 35 monomials."""
    n = 3
    y1, y2, y3 = (p_var(i, n) for i in range(n))
    A, B, C = _s3_quadratic_in_T(p, d, y1, y2, n)
    al, be, ga = _s3_quadratic_in_T(p, d, y3, p_const(yR, n, p), n)
    t1 = p_sub(p_mul(A, ga, p), p_mul(C, al, p), p)
    t2 = p_sub(p_mul(A, be, p), p_mul(B, al, p), p)
    t3 = p_sub(p_mul(B, ga, p), p_mul(C, be, p), p)
    return p_sub(p_mul(t1, t1, p), p_mul(t2, t3, p), p)


def s4_invariant_parts(p: int, d: int, yR: int) -> tuple[Poly, Poly]:
    """S4 = A(s1, s2, s3) + z B(s1, s2, s3), s_k = e_k(y1^2, y2^2, y3^2), z = y1 y2 y3."""
    even: Poly = {}
    odd: Poly = {}
    for exps, c in s4_plain(p, d, yR).items():
        if all(e % 2 == 0 for e in exps):
            even[tuple(e // 2 for e in exps)] = c
        elif all(e % 2 == 1 for e in exps):
            odd[tuple((e - 1) // 2 for e in exps)] = c
        else:  # pragma: no cover - would contradict the T2 invariance
            raise AssertionError("S4 is not invariant under even sign changes")
    return symmetrize(even, 3, p), symmetrize(odd, 3, p)


def _as_monomials(f: Poly) -> Monomials:
    return [({(0, 0): c}, exps) for exps, c in sorted(f.items())]


def s4_tables(p: int, d: int, yR: int) -> dict[str, Monomials]:
    """The m = 3 polynomials as monomial lists (coefficients already mod p):
    edy: in e1, e2, e3 of y;  invy: in (s1, s2, s3, z);  invw: A^2 - s3 B^2 in (s1, s2, s3)."""
    A, B = s4_invariant_parts(p, d, yR)
    invy = [({(0, 0): c}, exps + (0,)) for exps, c in sorted(A.items())]
    invy += [({(0, 0): c}, exps + (1,)) for exps, c in sorted(B.items())]
    s3var = p_var(2, 3)
    t2 = p_sub(p_mul(A, A, p), p_mul(s3var, p_mul(B, B, p), p), p)
    return {"edy": _as_monomials(symmetrize(s4_plain(p, d, yR), 3, p)), "invy": invy, "invw": _as_monomials(t2)}


# ---------------------------------------------------------------------------
# The curve


class Edwards:
    """x^2 + y^2 = 1 + d x^2 y^2 over F_p with d a non-square (complete)."""

    def __init__(self, p: int, d: int) -> None:
        d %= p
        if d in (0, 1) or legendre(d, p) != -1:
            raise ValueError("d must be a non-square (complete curve)")
        self.p, self.d = p, d
        # Montgomery B v^2 = u^3 + A u^2 + u, then short Weierstrass.
        inv = pow(1 - d, -1, p)
        self.A = 2 * (1 + d) * inv % p
        self.B = 4 * inv % p
        A, B = self.A, self.B
        aW = (3 - A * A) * pow(3 * B * B, -1, p) % p
        bW = (2 * A**3 - 9 * A) * pow(27 * B**3, -1, p) % p
        self.W = Curve(p, aW, bW)

    O: EdPoint = (0, 1)

    def x2_of_y(self, y: int) -> int:
        """x^2 = (1 - y^2)/(1 - d y^2); 1 - d y^2 never vanishes since d is a non-square."""
        p = self.p
        return (1 - y * y) * pow(1 - self.d * y * y, -1, p) % p

    def contains(self, P: EdPoint) -> bool:
        x, y = P
        p = self.p
        return (x * x + y * y - 1 - self.d * x * x % p * y * y) % p == 0

    def add(self, P: EdPoint, Q: EdPoint) -> EdPoint:
        p, d = self.p, self.d
        x1, y1 = P
        x2, y2 = Q
        t = d * x1 * x2 % p * y1 * y2 % p
        x3 = (x1 * y2 + y1 * x2) * pow(1 + t, -1, p) % p
        y3 = (y1 * y2 - x1 * x2) * pow(1 - t, -1, p) % p
        return (x3, y3)

    def neg(self, P: EdPoint) -> EdPoint:
        return ((-P[0]) % self.p, P[1])

    def mul(self, k: int, P: EdPoint) -> EdPoint:
        if k < 0:
            k, P = -k, self.neg(P)
        R, A = self.O, P
        while k:
            if k & 1:
                R = self.add(R, A)
            A = self.add(A, A)
            k >>= 1
        return R

    def lift_y(self, y: int) -> EdPoint | None:
        """A point with this y (the smaller x), or None."""
        x = sqrt_mod(self.x2_of_y(y), self.p)
        return None if x is None else (min(x, self.p - x), y % self.p)

    def to_weierstrass(self, P: EdPoint):
        p, A, B = self.p, self.A, self.B
        x, y = P
        if P == self.O:
            return None
        if x == 0:  # T2 = (0, -1) -> Montgomery (0, 0)
            return (A * pow(3 * B, -1, p) % p, 0)
        u = (1 + y) * pow(1 - y, -1, p) % p
        v = u * pow(x, -1, p) % p
        return ((u * pow(B, -1, p) + A * pow(3 * B, -1, p)) % p, v * pow(B, -1, p) % p)

    def from_weierstrass(self, Q) -> EdPoint:
        p, A, B = self.p, self.A, self.B
        if Q is None:
            return self.O
        X, Y = Q
        u = (B * X - A * pow(3, -1, p)) % p
        v = B * Y % p
        if v == 0:
            assert u == 0
            return (0, p - 1)
        return (u * pow(v, -1, p) % p, (u - 1) * pow(u + 1, -1, p) % p)

    def __repr__(self) -> str:
        return f"Edwards(p={self.p}, d={self.d})"


@dataclass
class EdInstance:
    bits: int
    target: int
    ed: Edwards
    N: int
    h: int
    G: EdPoint
    k: int
    R: EdPoint

    @property
    def name(self) -> str:
        return f"{self.bits}b-ed-t{self.target}"


_curves: dict[int, tuple[Edwards, int, EdPoint]] = {}


def edwards_curve_for(bits: int) -> tuple[Edwards, int, EdPoint]:
    """(E, N, G): a `bits`-bit prime p, d a non-square, #E = 4N with N prime, G of order N."""
    if bits not in _curves:
        rng = Rng(f"pdpsat/edwards/curve/{bits}")
        p = random_prime(bits, rng)
        while True:
            d = rng.below(p)
            if d < 2 or legendre(d, p) != -1:
                continue
            ed = Edwards(p, d)
            n = curve_order(ed.W, rng)
            assert n % 4 == 0
            N = n // 4
            if is_prime(N) and N > 3 and n != p:
                while True:
                    G = ed.mul(4, ed.lift_y(rng.below(p)) or ed.O)
                    if G != ed.O:
                        break
                assert ed.mul(N, G) == ed.O
                _curves[bits] = (ed, N, G)
                break
    return _curves[bits]


def instance(bits: int, target: int) -> EdInstance:
    ed, N, G = edwards_curve_for(bits)
    rng = Rng(f"pdpsat/edwards/target/{bits}/{target}")
    k = rng.between(1, N - 1)
    return EdInstance(bits, target, ed, N, 4, G, k, ed.mul(k, G))


# ---------------------------------------------------------------------------
# Factor bases


def y_admissible(ed: Edwards, y: int) -> bool:
    return y % ed.p != 1 and legendre(ed.x2_of_y(y), ed.p) != -1


def w_admissible(ed: Edwards, w: int) -> bool:
    p = ed.p
    if w % p == 1 or legendre(w, p) == -1:
        return False
    return legendre((1 - w) * pow(1 - ed.d * w, -1, p), p) != -1


def fb_values(ed: Edwards, kind: str, n: int) -> list[int]:
    """The n smallest admissible y (kind 'y') or w = y^2 (kind 'w')."""
    ok = y_admissible if kind == "y" else w_admissible
    out, v = [], 0
    while len(out) < n:
        if ok(ed, v):
            out.append(v)
        v += 1
    return out


def baseline_fb_size(ed: Edwards, ell: int) -> int:
    return len(factor_base(ed.W, ell))


def value_point(ed: Edwards, kind: str, v: int) -> EdPoint:
    """A point of the class named by v: y = v, or y = sqrt(v) for kind 'w'."""
    y = v if kind == "y" else sqrt_mod(v, ed.p)
    P = ed.lift_y(y)
    assert P is not None
    return P


# ---------------------------------------------------------------------------
# Ground truth


def _signed_sums(ed: Edwards, pts: list[EdPoint]):
    """All sums +-P_1 +- ... +- P_m with the first sign fixed to + (the rest by symmetry of -R)."""
    for signs in product((1, -1), repeat=len(pts) - 1):
        total = pts[0]
        for s, P in zip(signs, pts[1:]):
            total = ed.add(total, P if s == 1 else ed.neg(P))
        yield total


def is_decomposition(ed: Edwards, R: EdPoint, pts: list[EdPoint], mode: str) -> bool:
    """mode 'exact': sum = +-R; 'T2': sum in +-R + <T2>; 'E4': sum in +-R + E[4]."""
    p = ed.p
    if mode == "E4":
        y4R = ed.mul(4, R)[1]
    for S in _signed_sums(ed, pts):
        if mode == "exact" and S[1] == R[1]:
            return True
        if mode == "T2" and S[1] * S[1] % p == R[1] * R[1] % p:
            return True
        if mode == "E4" and ed.mul(4, S)[1] == y4R:
            return True
    return False


def decompositions(ed: Edwards, R: EdPoint, values: list[int], kind: str, m: int, mode: str) -> list[tuple[int, ...]]:
    """All multisets of factor-base values (sorted tuples) that decompose R in the given mode."""
    pts = {v: value_point(ed, kind, v) for v in values}
    return [c for c in combinations_with_replacement(sorted(values), m)
            if is_decomposition(ed, R, [pts[v] for v in c], mode)]


def count_points_decompositions(ed: Edwards, R: EdPoint, points: list[EdPoint], m: int, mode: str) -> int:
    idx = range(len(points))
    return sum(is_decomposition(ed, R, [points[i] for i in c], mode) for c in combinations_with_replacement(idx, m))


# ---------------------------------------------------------------------------
# Encodings

VARIANTS = {
    # name: (kind of unknown, solution mode)
    "edy": ("y", "exact"),
    "invy": ("y", "exact"),      # m = 3: S4 written as A(s) + z B(s), same solutions as edy
    "invy-T2": ("y", "T2"),      # m = 2: z eliminated, evaluated at w = y^2
    "invw": ("w", "T2"),
    "invw-z": ("w", "T2"),       # m = 2: w unknowns plus the witness z = +-sqrt(w1 w2)
}
DEGREE = {  # maximal degree of the encoded polynomial in one unknown
    (2, "weier"): 2, (2, "edy"): 2, (2, "invy-T2"): 4, (2, "invw"): 2, (2, "invw-z"): 1,
    (3, "weier"): 4, (3, "edy"): 4, (3, "invy"): 4, (3, "invw"): 4,
}


@dataclass
class EdEncoding:
    cnf: CNF
    ed: Edwards
    R: EdPoint
    variant: str
    m: int
    values: list[int]
    width: int
    us: list[Bits] = field(default_factory=list)
    witnesses: list[Bits] = field(default_factory=list)
    monomials: int = 0

    @property
    def kind(self) -> str:
        return VARIANTS[self.variant][0]

    @property
    def mode(self) -> str:
        return VARIANTS[self.variant][1]

    def decode(self, model: set[int]) -> tuple[int, ...]:
        return tuple(value_of(u, model) for u in self.us)

    def block(self, vals: tuple[int, ...]) -> list[int]:
        lits = []
        for bits, value in zip(self.us, vals):
            for i, lit in enumerate(bits):
                lits.append(-lit if value >> i & 1 else lit)
        return lits

    def verify(self, vals: tuple[int, ...]) -> bool:
        if any(v not in self._set for v in vals):
            return False
        return is_decomposition(self.ed, self.R, [value_point(self.ed, self.kind, v) for v in vals], self.mode)

    def __post_init__(self):
        self._set = set(self.values)


def _sum_rows(cnf: CNF, vecs: list[Bits]) -> Bits:
    return cnf.sum_rows([(0, v) for v in vecs])


def encode(ed: Edwards, R: EdPoint, variant: str, m: int, values: list[int]) -> EdEncoding:
    """CNF for: u_1 <= ... <= u_m in the factor base `values` with the variant's polynomial = 0 mod p."""
    if variant not in VARIANTS:
        raise ValueError(variant)
    p, d = ed.p, ed.d
    L = p.bit_length()
    width = max(values).bit_length()
    cnf = CNF()
    enc = EdEncoding(cnf, ed, R, variant, m, values, width)
    enc.us = us = [cnf.vars(width) for _ in range(m)]
    for lo, hi in zip(us, us[1:]):
        cnf.assert_true(-cnf.less_than(hi, lo))
    allowed = set(values)
    for v in range(1 << width):
        if v not in allowed:
            for u in us:
                cnf.exclude(u, v)
    yR = R[1]
    wR = yR * yR % p
    b = PolyBuilder(cnf, p, None)
    if m == 2:
        u1, u2 = us
        if variant == "edy":
            mono, args = S3_SYMMETRIC, [cnf.add(u1, u2), cnf.mul(u1, u2), yR]
        elif variant == "invy-T2":
            w1, w2 = cnf.square(u1), cnf.square(u2)
            e2 = cnf.mul(u1, u2)
            mono, args = S3_INV_T2, [cnf.add(w1, w2), cnf.square(e2), wR]
        elif variant == "invw":
            mono, args = S3_INV_T2, [cnf.add(u1, u2), cnf.mul(u1, u2), wR]
        elif variant == "invw-z":
            z = cnf.vars(L)
            enc.witnesses.append(z)
            cnf.assert_less_than_const(z, p)
            # z^2 - w1 w2 = 0 mod p, written as z^2 + (p - 1) w1 w2.
            cnf.assert_zero_mod([(0, cnf.square(z)), (0, cnf.mul_const(cnf.mul(u1, u2), p - 1))], p)
            mono, args = S3_INV_Z, [cnf.add(u1, u2), z, yR]
        else:
            raise ValueError(f"{variant} is not an m = 2 variant")
        b.assert_zero(mono, args, d, 0)
        enc.monomials = _count_monomials(mono, args, d, p)
        return enc
    if m == 3:
        tabs = s4_tables(p, d, yR)
        y1, y2, y3 = us
        if variant == "edy":
            args = [_sum_rows(cnf, us), _sum_rows(cnf, [cnf.mul(y1, y2), cnf.mul(y1, y3), cnf.mul(y2, y3)]),
                    cnf.mul(cnf.mul(y1, y2), y3)]
            mono = tabs["edy"]
        elif variant == "invy":
            w = [cnf.square(y) for y in us]
            y12 = cnf.mul(y1, y2)
            args = [_sum_rows(cnf, w), _sum_rows(cnf, [cnf.mul(w[0], w[1]), cnf.mul(w[0], w[2]), cnf.mul(w[1], w[2])]),
                    cnf.square(cnf.mul(y12, y3)), cnf.mul(y12, y3)]
            mono = tabs["invy"]
        elif variant == "invw":
            w = us
            args = [_sum_rows(cnf, w), _sum_rows(cnf, [cnf.mul(w[0], w[1]), cnf.mul(w[0], w[2]), cnf.mul(w[1], w[2])]),
                    cnf.mul(cnf.mul(w[0], w[1]), w[2])]
            mono = tabs["invw"]
        else:
            raise ValueError(f"{variant} is not an m = 3 variant")
        b.assert_zero(mono, args, d, 0)
        enc.monomials = len(mono)
        return enc
    raise NotImplementedError("m = 2 or 3")


def _count_monomials(mono: Monomials, args, d: int, p: int) -> int:
    """Non-zero monomials in the unknown slots once constants are folded in."""
    from .semaev import coefficient_mod

    var = [i for i, a in enumerate(args) if not isinstance(a, int)]
    acc: dict = {}
    for c, exps in mono:
        v = coefficient_mod(c, d, 0, p)
        for i, a in enumerate(args):
            if isinstance(a, int):
                v = v * pow(a, exps[i], p) % p
        key = tuple(exps[i] for i in var)
        acc[key] = (acc.get(key, 0) + v) % p
    return sum(1 for v in acc.values() if v)


def evaluate_table(mono: Monomials, args: tuple[int, ...], d: int, p: int) -> int:
    return evaluate(mono, args, d, 0, p)


# ---------------------------------------------------------------------------
# Solving (as solve.solve, with this module's verification)


def solve(enc: EdEncoding, solver: str = "cadical195", all_solutions: bool = False) -> dict:
    from pysat.solvers import Solver

    out = {"status": "unsat", "solutions": [], "spurious": 0, "nvars": enc.cnf.nvars,
           "nclauses": len(enc.cnf.clauses), "conflicts": 0, "decisions": 0}
    start = time.perf_counter()
    s = Solver(name=solver, bootstrap_with=enc.cnf.clauses)
    try:
        while s.solve():
            model = {lit for lit in s.get_model() if lit > 0}
            vals = enc.decode(model)
            if enc.verify(vals):
                out["solutions"].append(list(vals))
                out["status"] = "sat"
                if not all_solutions:
                    break
            else:
                out["spurious"] += 1
            s.add_clause(enc.block(vals))
        st = s.accum_stats() or {}
        out["conflicts"], out["decisions"] = st.get("conflicts", 0), st.get("decisions", 0)
    finally:
        s.delete()
    out["solve_time"] = time.perf_counter() - start
    return out


# ---------------------------------------------------------------------------
# Jobs, grid, report


def run_job(job: dict) -> dict:
    """One measurement: build the encoding, solve, compare with brute force."""
    from .encode import Options, encode as w_encode
    from .solve import solve as w_solve
    from .truth import decompositions as w_decompositions

    bits, t, m, ell, variant = job["bits"], job["target"], job["m"], job["ell"], job["variant"]
    inst = instance(bits, t)
    ed, R = inst.ed, inst.R
    n = baseline_fb_size(ed, ell)
    rec = {**job, "instance": inst.name, "p": ed.p, "d": ed.d, "N": inst.N, "h": inst.h, "R": list(R),
           "fb": n, "degree": DEGREE.get((m, variant))}
    t0 = time.perf_counter()
    if variant == "weier":
        RW = ed.to_weierstrass(R)
        enc = w_encode(ed.W, RW, ell, m, Options(table=True, direct=(m == 3)))
        rec["build_time"] = time.perf_counter() - t0
        res = w_solve(enc, job.get("solver", "cadical195"))
        rec.update(status=res.status, conflicts=res.conflicts, decisions=res.decisions, nvars=res.nvars,
                   nclauses=res.nclauses, solve_time=res.solve_time, spurious=res.spurious,
                   solution=list(res.xs) if res.xs else None, width=ell, mode="exact")
        t1 = time.perf_counter()
        truth = w_decompositions(ed.W, RW, ell, m)
        rec["brute_force_time"] = time.perf_counter() - t1
        rec["truth_count"] = len(truth)
        if res.xs:
            rec["agrees"] = tuple(sorted(res.xs)) in set(truth)
        else:
            rec["agrees"] = res.status == "timeout" or not truth
        return rec
    kind, mode = VARIANTS[variant]
    values = fb_values(ed, kind, n)
    enc = encode(ed, R, variant, m, values)
    rec["build_time"] = time.perf_counter() - t0
    rec.update(width=enc.width, mode=mode, monomials=enc.monomials, bound=max(values) + 1)
    res = solve(enc, job.get("solver", "cadical195"))
    rec.update({k: v for k, v in res.items() if k != "solutions"})
    rec["solution"] = res["solutions"][0] if res["solutions"] else None
    t1 = time.perf_counter()
    truth = decompositions(ed, R, values, kind, m, mode)
    rec["brute_force_time"] = time.perf_counter() - t1
    rec["truth_count"] = len(truth)
    rec["agrees"] = (tuple(sorted(rec["solution"])) in set(truth)) if rec["solution"] else not truth
    return rec


TIMEOUT = 300


def grid_jobs():
    for bits in (12, 14, 16, 18):
        for variant in ("weier", "edy", "invy-T2", "invw", "invw-z"):
            # the witness variant needs ~750k conflicts already at 12 bits: two targets at 14, none above
            targets = {12: 6, 14: 2}.get(bits, 0) if variant == "invw-z" else 6
            for t in range(targets):
                yield {"bits": bits, "target": t, "m": 2, "ell": bits // 2, "variant": variant}
    for bits in (12, 15):
        for variant in ("weier", "edy", "invy", "invw"):
            for t in range(6):
                yield {"bits": bits, "target": t, "m": 3, "ell": bits // 3, "variant": variant}


def rel_jobs():
    """24 more targets at 16 bits, m = 2, for relations per conflict with less noise."""
    for variant in ("weier", "edy", "invy-T2", "invw"):
        for t in range(6, 30):
            yield {"bits": 16, "target": t, "m": 2, "ell": 8, "variant": variant}


def big_jobs():
    """m = 2 at 20 bits, the four witness-free variants."""
    for variant in ("weier", "edy", "invw", "invy-T2"):
        for t in range(6):
            yield {"bits": 20, "target": t, "m": 2, "ell": 10, "variant": variant}


def _key(r):
    return (r["bits"], r["target"], r["m"], r["ell"], r["variant"])


def run_grid(path: str = "results/edwards.jsonl", only=None, jobs=grid_jobs) -> None:
    """Sequential (one core), each job in its own process with a hard timeout."""
    root = Path(__file__).resolve().parent.parent
    out = root / path
    done = set()
    if out.exists():
        done = {_key(json.loads(line)) for line in out.open()}
    skip_after_timeouts: dict = {}
    for job in jobs():
        if _key(job) in done or (only and not only(job)):
            continue
        cls = (job["m"], job["variant"])
        if skip_after_timeouts.get(cls, 0) and job["bits"] > skip_after_timeouts[cls]:
            rec = {**job, "status": "skipped", "reason": f"all targets timed out at {skip_after_timeouts[cls]} bits"}
        else:
            cmd = [sys.executable, "-m", "pdpsat.edwards", "job", json.dumps(job)]
            try:
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT, cwd=root)
                rec = json.loads(proc.stdout) if proc.returncode == 0 else {**job, "status": "error",
                                                                             "stderr": proc.stderr[-1500:]}
            except subprocess.TimeoutExpired:
                rec = {**job, "status": "timeout", "solve_time": TIMEOUT}
        with out.open("a") as f:
            f.write(json.dumps(rec) + "\n")
        print(f'{job["bits"]:>3}b m={job["m"]} t{job["target"]} {job["variant"]:>8} {rec["status"]:>8} '
              f'{rec.get("solve_time", 0):8.2f}s {rec.get("conflicts", "-"):>9} confl agrees={rec.get("agrees")}',
              flush=True)
        # after six timeouts in a class, larger fields of that class are skipped
        rows = [json.loads(line) for line in out.open()]
        same = [r for r in rows if (r["m"], r["variant"], r["bits"]) == (job["m"], job["variant"], job["bits"])]
        if len(same) == 6 and all(r["status"] == "timeout" for r in same):
            skip_after_timeouts[cls] = job["bits"]


def expected_counts(bits: int, m: int, ell: int, targets: int = 6) -> dict:
    """Brute-force decomposition counts per target for the baseline factor base (x_W < 2^ell)
    and the y factor base, in the three senses exact / mod T2 / mod E[4]."""
    out = {}
    for t in range(targets):
        inst = instance(bits, t)
        ed, R = inst.ed, inst.R
        n = baseline_fb_size(ed, ell)
        fbx = [ed.from_weierstrass(P) for P in factor_base(ed.W, ell)]
        fby = [value_point(ed, "y", v) for v in fb_values(ed, "y", n)]
        fbw = [value_point(ed, "w", v) for v in fb_values(ed, "w", n)]
        row = {}
        for name, pts in (("x", fbx), ("y", fby), ("w", fbw)):
            for mode in ("exact", "T2", "E4"):
                row[f"{name}-{mode}"] = count_points_decompositions(ed, R, pts, m, mode)
        out[t] = row
    return out


def _geo(xs):
    xs = [x for x in xs if x and x > 0]
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def report(path: str = "results/edwards.jsonl", targets: range | None = range(6)) -> str:
    """One row per (m, bits, variant), over the given targets (all if None)."""
    rows = [json.loads(line) for line in open(path)]
    if targets is not None:
        rows = [r for r in rows if r["target"] in targets]
    groups: dict = {}
    for r in rows:
        groups.setdefault((r["m"], r["bits"], r["variant"]), []).append(r)
    order = {"weier": 0, "edy": 1, "invy": 2, "invy-T2": 3, "invw": 4, "invw-z": 5}
    lines = ["| m | bits | variant | mode | deg | width | n=FB | sat/unsat/to | decomps (sum over targets) | "
             "agree | geo confl UNSAT | UNSAT confl / n^m | geo confl all | total confl / SAT found | median t (s) | "
             "vars / clauses |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for key in sorted(groups, key=lambda k: (k[0], k[1], order.get(k[2], 9))):
        g = groups[key]
        m, bits, variant = key
        fin = [r for r in g if r["status"] in ("sat", "unsat")]
        sat = sum(r["status"] == "sat" for r in g)
        uns = sum(r["status"] == "unsat" for r in g)
        to = sum(r["status"] in ("timeout", "skipped") for r in g)
        if not fin:
            lines.append(f"| {m} | {bits} | {variant} | | {DEGREE.get((m, variant), '')} | | | 0/0/{to} | | | | | | | | |")
            continue
        r0 = fin[0]
        n = r0["fb"]
        cu = _geo([r["conflicts"] for r in fin if r["status"] == "unsat"])
        ca = _geo([r["conflicts"] for r in fin])
        tot = sum(r["conflicts"] for r in fin)
        per = f"{tot / sat:,.0f}" if sat else "-"
        if to:
            per += " (+to)"
        times = sorted(r["solve_time"] for r in fin)
        agree = "yes" if all(r.get("agrees") for r in fin) else "NO"
        dec = sum(r.get("truth_count", 0) for r in fin)
        lines.append(
            f"| {m} | {bits} | {variant} | {r0.get('mode')} | {r0.get('degree')} | {r0.get('width')} | {n} | "
            f"{sat}/{uns}/{to} | {dec} | {agree} | {f'{cu:,.0f}' if cu else '-'} | "
            f"{f'{cu / n**m:.2f}' if cu else '-'} | {f'{ca:,.0f}'} | {per} | {times[len(times) // 2]:.2f} | "
            f"{int(_geo([r['nvars'] for r in fin])):,} / {int(_geo([r['nclauses'] for r in fin])):,} |")
    return "\n".join(lines)


def main(argv: list[str]) -> None:
    if argv[0] == "job":
        print(json.dumps(run_job(json.loads(argv[1]))))
    elif argv[0] == "bench":
        run_grid()
    elif argv[0] == "bench-rel":
        run_grid(jobs=rel_jobs)
    elif argv[0] == "bench-20":
        run_grid(jobs=big_jobs)
    elif argv[0] == "report":
        print(report())
        print()
        print(report(targets=None))
    elif argv[0] == "counts":
        print(json.dumps(expected_counts(int(argv[1]), int(argv[2]), int(argv[3]))))
    else:
        raise SystemExit("usage: python3 -m pdpsat.edwards job JSON | bench | report | counts BITS M ELL")


if __name__ == "__main__":
    main(sys.argv[1:])
