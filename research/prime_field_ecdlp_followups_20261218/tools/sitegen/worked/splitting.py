"""Prime splitting in division fields, rational torsion, and the pairing transfer.

Everything on the page is computed here. For E: y^2 = x^3 + 3x + 2 over Q, the
curve whose reduction at 97 is the primer's example, the code factors the
2-division polynomial at each prime, computes the group E(F_p) and its
structure Z/d1 x Z/(d1 d2), and checks that the factorisation pattern (the
Frobenius class in Gal(Q(E[2])/Q) = S_3) says exactly which 2-torsion is
rational. It counts the patterns over all primes below a bound and compares
with the Chebotarev densities. It then checks, prime by prime, that the
residue degree of p in Q(E[r]) is the embedding degree ord_r(p), by building
F_{p^k} and finding a basis of E[r] in it. For the CM curve y^2 = x^3 - x it
tabulates how p splits in Q(i) against the trace, and runs the MOV transfer
end to end at a supersingular prime: Miller's algorithm, the Tate pairing with
a distortion map, and the finite-field logarithm that gives the key back.
"""

from __future__ import annotations

import math

from .arith import Rng, ec_mul, ec_points, factor, is_prime, legendre, sqrt_mod

# E1: the primer's curve, read as a curve over Q.
A1, B1 = 3, 2
# E2: CM by Z[i]; j = 1728.
A2, B2 = -1, 0

CHEBOTAREV_BOUND = 100_000
TABLE_PRIMES = [p for p in range(5, 112) if is_prime(p)]
# (p, r): primes where the residue degree of p in Q(E1[r]) is checked directly.
EMBEDDING_CASES = [(23, 7), (41, 7), (67, 7), (71, 11), (139, 13), (191, 17), (97, 103)]


# --------------------------------------------------------------------------
# Polynomials over F_p, coefficients low to high.


def ptrim(a: list[int]) -> list[int]:
    while a and a[-1] == 0:
        a.pop()
    return a


def pmul(a, b, p):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return ptrim(out)


def pdivmod(a, b, p):
    a, b = list(a), list(b)
    inv = pow(b[-1], -1, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = a[-1] * inv % p
        shift = len(a) - len(b)
        q[shift] = c
        for i, y in enumerate(b):
            a[shift + i] = (a[shift + i] - c * y) % p
        ptrim(a)
    return ptrim(q), a


def pmod(a, m, p):
    return pdivmod(a, m, p)[1]


def ppowmod(base, e, m, p):
    result, base = [1], pmod(base, m, p)
    while e:
        if e & 1:
            result = pmod(pmul(result, base, p), m, p)
        base = pmod(pmul(base, base, p), m, p)
        e >>= 1
    return result


def pgcd(a, b, p):
    a, b = ptrim(list(a)), ptrim(list(b))
    while b:
        a, b = b, pmod(a, b, p)
    if a:
        inv = pow(a[-1], -1, p)
        a = [c * inv % p for c in a]
    return a


def psub(a, b, p):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] = x
    for i, y in enumerate(b):
        out[i] = (out[i] - y) % p
    return ptrim(out)


def rational_root_count(f, p) -> int:
    """Number of roots of f in F_p: the degree of gcd(x^p - x, f)."""
    xp = ppowmod([0, 1], p, f, p)
    g = pgcd(psub(xp, [0, 1], p), f, p)
    return len(g) - 1


def split_roots(f, p, rng: Rng) -> list[int]:
    """All roots of a squarefree f that splits completely over F_p (Cantor-Zassenhaus)."""
    f = ptrim(list(f))
    inv = pow(f[-1], -1, p)
    f = [c * inv % p for c in f]
    if len(f) <= 1:
        return []
    if len(f) == 2:
        return [(-f[0]) % p]
    while True:
        c = rng.below(p)
        h = ppowmod([c, 1], (p - 1) // 2, f, p)
        g = pgcd(psub(h, [1], p), f, p)
        if 1 < len(g) < len(f):
            q, rem = pdivmod(f, g, p)
            assert not rem
            return sorted(split_roots(g, p, rng) + split_roots(q, p, rng))


def irreducible(p: int, k: int, rng: Rng) -> list[int]:
    """A monic irreducible polynomial of degree k over F_p (Rabin's test)."""
    if k == 1:
        return [0, 1]
    # f is irreducible iff x^(p^k) = x mod f and gcd(x^(p^d) - x, f) = 1 for the
    # maximal proper divisors d = k/q. The Frobenius powers are built one at a
    # time, and the gcd is tested at every proper divisor on the way up, so a
    # candidate with a small factor (almost all of them) is rejected cheaply.
    divisors = [d for d in range(1, k) if k % d == 0]
    while True:
        f = [rng.below(p) for _ in range(k)] + [1]
        power, ok = [0, 1], True
        for d in range(1, k + 1):
            power = ppowmod(power, p, f, p)  # now x^(p^d) mod f
            if d in divisors and pgcd(psub(power, [0, 1], p), f, p) != [1]:
                ok = False
                break
        if ok and power == [0, 1]:
            return f


# --------------------------------------------------------------------------
# F_{p^k} = F_p[t]/(f), elements as tuples of k coefficients.


class Fq:
    def __init__(self, p: int, modulus: list[int], symbol: str = "t") -> None:
        self.p, self.f, self.k, self.symbol = p, modulus, len(modulus) - 1, symbol
        self.q = p ** self.k
        self.zero = (0,) * self.k
        self.one = self.from_int(1)

    def from_int(self, n: int):
        return (n % self.p,) + (0,) * (self.k - 1)

    def from_poly(self, a):
        a = pmod(list(a), self.f, self.p)
        return tuple(a) + (0,) * (self.k - len(a))

    def add(self, x, y):
        return tuple((u + v) % self.p for u, v in zip(x, y))

    def sub(self, x, y):
        return tuple((u - v) % self.p for u, v in zip(x, y))

    def neg(self, x):
        return tuple((-u) % self.p for u in x)

    def mul(self, x, y):
        return self.from_poly(pmul(list(x), list(y), self.p))

    def scale(self, c: int, x):
        return tuple(c * u % self.p for u in x)

    def inv(self, x):
        # Extended Euclid in F_p[t]: s*x + t*f = 1.
        p = self.p
        r0, r1 = ptrim(list(x)), list(self.f)
        s0, s1 = [1], []
        while r1:
            q, r = pdivmod(r0, r1, p)
            r0, r1 = r1, r
            s0, s1 = s1, psub(s0, pmul(q, s1, p), p)
        assert len(r0) == 1, "not invertible"
        c = pow(r0[0], -1, p)
        return self.from_poly([u * c % p for u in s0])

    def pow(self, x, e: int):
        result, base = self.one, x
        while e:
            if e & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            e >>= 1
        return result

    def is_square(self, x) -> bool:
        return x == self.zero or self.pow(x, (self.q - 1) // 2) == self.one

    def random(self, rng: Rng):
        return tuple(rng.below(self.p) for _ in range(self.k))

    def sqrt(self, x, rng: Rng):
        """Tonelli-Shanks in F_q; the caller has checked x is a square."""
        if x == self.zero:
            return x
        m, s = self.q - 1, 0
        while m % 2 == 0:
            m //= 2
            s += 1
        z = self.random(rng)
        while z == self.zero or self.is_square(z):
            z = self.random(rng)
        c, t, r = self.pow(z, m), self.pow(x, m), self.pow(x, (m + 1) // 2)
        while t != self.one:
            i, t2 = 0, t
            while t2 != self.one:
                t2 = self.mul(t2, t2)
                i += 1
            b = self.pow(c, 1 << (s - i - 1))
            s, c, t, r = i, self.mul(b, b), self.mul(t, self.mul(b, b)), self.mul(r, b)
        assert self.mul(r, r) == x
        return r

    def fmt(self, x) -> str:
        terms = []
        for i, c in enumerate(x):
            if c == 0:
                continue
            if i == 0:
                terms.append(str(c))
            elif i == 1:
                terms.append(f"{'' if c == 1 else c}{self.symbol}")
            else:
                terms.append(f"{'' if c == 1 else c}{self.symbol}<sup>{i}</sup>")
        return " + ".join(terms) if terms else "0"


class CurveFq:
    """y^2 = x^3 + a x + b over F_q; affine points or None."""

    def __init__(self, F: Fq, a: int, b: int) -> None:
        self.F, self.a, self.b = F, F.from_int(a), F.from_int(b)

    def rhs(self, x):
        F = self.F
        return F.add(F.add(F.mul(F.mul(x, x), x), F.mul(self.a, x)), self.b)

    def contains(self, P) -> bool:
        return P is None or self.F.mul(P[1], P[1]) == self.rhs(P[0])

    def add(self, P, Q):
        F = self.F
        if P is None:
            return Q
        if Q is None:
            return P
        (x1, y1), (x2, y2) = P, Q
        if x1 == x2:
            if F.add(y1, y2) == F.zero:
                return None
            lam = F.mul(F.add(F.scale(3, F.mul(x1, x1)), self.a), F.inv(F.scale(2, y1)))
        else:
            lam = F.mul(F.sub(y2, y1), F.inv(F.sub(x2, x1)))
        x3 = F.sub(F.sub(F.mul(lam, lam), x1), x2)
        return (x3, F.sub(F.mul(lam, F.sub(x1, x3)), y1))

    def mul(self, k: int, P):
        R = None
        for bit in bin(k)[2:] if k > 0 else "":
            R = self.add(R, R)
            if bit == "1":
                R = self.add(R, P)
        return R

    def random_point(self, rng: Rng):
        F = self.F
        while True:
            x = F.random(rng)
            y2 = self.rhs(x)
            if F.is_square(y2):
                return (x, F.sqrt(y2, rng))


# --------------------------------------------------------------------------
# Group structure and Frobenius data at one prime.


def order_in(P, n: int, fac: dict[int, int], a: int, p: int) -> int:
    o = n
    for q, e in fac.items():
        for _ in range(e):
            if ec_mul(o // q, P, a, p) is None:
                o //= q
            else:
                break
    return o


def structure(a: int, b: int, p: int) -> tuple[int, int, int]:
    """(#E(F_p), d1, d1*d2) with E(F_p) = Z/d1 x Z/(d1 d2), from every point's order."""
    points = ec_points(a % p, b % p, p)
    n = len(points) + 1
    fac = factor(n)
    exponent = 1
    for P in points:
        o = order_in(P, n, fac, a % p, p)
        exponent = exponent * o // math.gcd(exponent, o)
    assert n % exponent == 0
    return n, n // exponent, exponent


def point_count_ext(p: int, a_p: int, k: int) -> int:
    """#E(F_{p^k}) from a_p: p^k + 1 - (alpha^k + beta^k) by the Lucas recurrence."""
    s0, s1 = 2, a_p
    for _ in range(k - 1):
        s0, s1 = s1, a_p * s1 - p * s0
    s = s1 if k >= 1 else s0
    return p**k + 1 - s


def embedding_degree(p: int, r: int) -> int:
    k, acc = 1, p % r
    while acc != 1:
        acc = acc * p % r
        k += 1
    return k


def two_torsion_pattern(a: int, b: int, p: int) -> tuple[str, int]:
    """Factorisation pattern of x^3 + ax + b mod p, and the residue degree of p in Q(E[2])."""
    roots = rational_root_count([b % p, a % p, 0, 1], p)
    return {3: ("1 + 1 + 1", 1), 1: ("1 + 2", 2), 0: ("3", 3)}[roots]


def full_three_torsion(a: int, b: int, p: int, rng: Rng) -> bool:
    """Is E[3] contained in E(F_p)? Frobenius fixes all four 3-torsion lines iff the
    3-division polynomial splits; it is then +-I, and +I iff one y is rational."""
    psi3 = [(-a * a) % p, 12 * b % p, 6 * a % p, 0, 3 % p]
    if rational_root_count(psi3, p) != 4:
        return False
    x = split_roots(psi3, p, rng)[0]
    return legendre(x**3 + a * x + b, p) == 1


def torsion_basis(E: CurveFq, n: int, r: int, rng: Rng):
    """Two independent points of order r in E(F_q), given #E(F_q) = n with r^2 | n."""
    e = 0
    while n % r**e == 0:
        e += 1
    e -= 1
    assert e >= 2
    cofactor = n // r**e

    def point_of_order_r():
        while True:
            R = E.mul(cofactor, E.random_point(rng))
            while R is not None and E.mul(r, R) is not None:
                R = E.mul(r, R)
            if R is not None:
                return R

    P1 = point_of_order_r()
    multiples, X = set(), None
    for _ in range(r):
        X = E.add(X, P1)
        multiples.add(X)
    tries = 0
    while True:
        tries += 1
        P2 = point_of_order_r()
        if P2 not in multiples:
            return P1, P2, tries


# --------------------------------------------------------------------------
# Miller's algorithm and the reduced Tate pairing.


def miller(E: CurveFq, P, Q, r: int):
    """f_{r,P}(Q) by Miller's loop, with the rows of the computation."""
    F = E.F
    f, T = F.one, P
    rows = []
    bits = bin(r)[2:]
    multiple = 1

    def line_over_vertical(A, B, S):
        """l_{A,B}(S) / v_{A+B}(S), the Miller update for adding A and B."""
        (xa, ya), (xb, yb) = A, B
        if xa == xb and F.add(ya, yb) == F.zero:
            return F.sub(S[0], xa), None  # vertical line, A + B = O
        if A == B:
            lam = F.mul(F.add(F.scale(3, F.mul(xa, xa)), E.a), F.inv(F.scale(2, ya)))
        else:
            lam = F.mul(F.sub(yb, ya), F.inv(F.sub(xb, xa)))
        C = E.add(A, B)
        num = F.sub(F.sub(S[1], ya), F.mul(lam, F.sub(S[0], xa)))
        den = F.sub(S[0], C[0])
        assert num != F.zero and den != F.zero, "Q lies on an intermediate line"
        return F.mul(num, F.inv(den)), C

    for i, bit in enumerate(bits[1:], start=1):
        g, T = line_over_vertical(T, T, Q)
        f = F.mul(F.mul(f, f), g)
        multiple *= 2
        step = "double"
        if bit == "1":
            g, T = line_over_vertical(T, P, Q)
            f = F.mul(f, g)
            multiple += 1
            step = "double, add P"
        rows.append([str(i), bit, step, f"{multiple}P" if T is not None else "O", F.fmt(f)])
    assert T is None and multiple == r
    return f, rows


def bsgs(F: Fq, g, h, r: int):
    """x with g^x = h in a group of prime order r; the baby and giant steps are returned."""
    m = math.isqrt(r) + 1
    baby = {}
    acc = F.one
    for j in range(m):
        baby.setdefault(acc, j)
        acc = F.mul(acc, g)
    giant_step = F.inv(F.pow(g, m))
    gamma = h
    for i in range(m):
        if gamma in baby:
            return (i * m + baby[gamma]) % r, m, i, baby[gamma]
        gamma = F.mul(gamma, giant_step)
    raise AssertionError("no logarithm")


# --------------------------------------------------------------------------


def compute() -> dict:
    rng = Rng("isogenylabs/notes/prime-splitting")
    a, b = A1, B1
    disc = -16 * (4 * a**3 + 27 * b * b)
    bad = set(factor(abs(disc)))
    # Q(E[2]) is the splitting field of x^3 + 3x + 2: irreducible over Q (no root
    # among the divisors of 2) with non-square discriminant -216, so its group is S_3.
    assert all(x**3 + a * x + b != 0 for x in (1, -1, 2, -2))
    cubic_disc = -(4 * a**3 + 27 * b * b)
    assert cubic_disc == -216 and math.isqrt(216) ** 2 != 216

    # ---- Table: the 2-division field, prime by prime, against the group structure.
    two_rows = []
    for p in TABLE_PRIMES:
        if p in bad:
            continue
        n, d1, d1d2 = structure(a, b, p)
        a_p = p + 1 - n
        pattern, f = two_torsion_pattern(a, b, p)
        # The claims the table makes, checked:
        assert (f == 1) == (d1 % 2 == 0), "p splits completely in Q(E[2]) iff E[2] is rational iff 2 | d1"
        assert (f == 1) == (n % 4 == 0 and d1 % 2 == 0)
        assert (f == 3) == (n % 2 == 1), "residue degree 3 iff no rational 2-torsion"
        assert (a_p - 2) % d1 == 0 and (p - 1) % d1 == 0, "Frobenius = I mod d1 forces trace 2, det 1"
        # E[2] becomes rational over F_{p^f} and no sooner: the cubic has three
        # roots in F_{p^f} (gcd with x^(p^f) - x has degree 3) and fewer in every
        # proper subfield.
        cubic = [b % p, a % p, 0, 1]
        for g in range(1, f + 1):
            xq = ppowmod([0, 1], p**g, cubic, p)
            roots = len(pgcd(psub(xq, [0, 1], p), cubic, p)) - 1
            assert (roots == 3) == (g == f)
        structure_str = f"Z/{d1d2}" if d1 == 1 else f"Z/{d1} &times; Z/{d1d2}"
        two_rows.append([str(p), pattern, str(f), str(a_p), str(n), structure_str, str(d1)])

    # ---- Chebotarev: pattern frequencies over all primes below the bound.
    counts = {1: 0, 2: 0, 3: 0}
    full3 = 0
    total = total3 = 0
    for p in range(5, CHEBOTAREV_BOUND):
        if not is_prime(p) or p in bad:
            continue
        total += 1
        counts[two_torsion_pattern(a, b, p)[1]] += 1
        if p != 3:
            total3 += 1
            if full_three_torsion(a, b, p, rng):
                full3 += 1
    density = {1: 1 / 6, 2: 1 / 2, 3: 1 / 3}
    label = {1: "1 + 1 + 1 (p splits completely; E[2] &sube; E(F<sub>p</sub>))",
             2: "1 + 2 (residue degree 2; one rational point of order 2)",
             3: "3 (residue degree 3; no rational point of order 2)"}
    cheb_rows = []
    for f in (1, 2, 3):
        expected = total * density[f]
        se = math.sqrt(total * density[f] * (1 - density[f]))
        cheb_rows.append([label[f], f"{counts[f]:,}", f"{expected:,.0f} &plusmn; {se:.0f}",
                          f"{counts[f] / total:.4f}", f"{density[f]:.4f}"])
        assert abs(counts[f] - expected) < 4 * se, "Chebotarev count off by more than 4 sigma"
    gl2f3 = 48
    exp3 = total3 / gl2f3
    se3 = math.sqrt(total3 * (1 / gl2f3) * (1 - 1 / gl2f3))
    assert abs(full3 - exp3) < 4 * se3
    cheb_rows.append(["E[3] &sube; E(F<sub>p</sub>) (p splits completely in Q(E[3]))", f"{full3:,}",
                      f"{exp3:,.0f} &plusmn; {se3:.0f}", f"{full3 / total3:.4f}", f"{1 / gl2f3:.4f}"])

    # ---- Residue degree in Q(E[r]) equals the embedding degree, checked directly.
    emb_rows = []
    showcase = {}
    for p, r in EMBEDDING_CASES:
        n, d1, _ = structure(a, b, p)
        a_p = p + 1 - n
        assert n % r == 0 and (p - 1) % r != 0 and is_prime(r)
        k = embedding_degree(p, r)
        # No proper subfield can hold E[r]: the Weil pairing puts mu_r in any field
        # containing E[r], so r | p^g - 1, which fails for g < k by definition of k.
        for g in range(1, k):
            assert (p**g - 1) % r != 0
        N = point_count_ext(p, a_p, k)
        assert N % (r * r) == 0, "E[r] in E(F_{p^k}) needs r^2 | #E(F_{p^k})"
        F = Fq(p, irreducible(p, k, rng))
        E = CurveFq(F, a, b)
        P1, P2, tries = torsion_basis(E, N, r, rng)
        assert E.mul(r, P1) is None and E.mul(r, P2) is None
        # Frobenius on E[r] has eigenvalues 1 and p mod r (det = p, trace = a_p):
        assert (1 + p - a_p) % r == 0
        bits = k * math.log2(p)
        emb_rows.append([str(p), str(n), str(r), str(k), f"{bits:.0f}", f"r<sup>2</sup> &middot; {N // (r * r):,}" if N < 10**12 else f"&asymp; 2<sup>{math.log2(N):.0f}</sup>, r<sup>2</sup> | #E", str(tries)])
        if p == 97:
            showcase = {
                "sc_p": str(p), "sc_n": str(n), "sc_r": str(r), "sc_k": str(k), "sc_bits": f"{bits:.0f}",
                "sc_tries": str(tries), "sc_N_bits": str(N.bit_length()),
            }
    assert showcase

    # ---- CM curve: splitting of p in Q(i) against the trace.
    a2, b2 = A2, B2
    cm_rows = []
    for p in TABLE_PRIMES:
        if p in (2,):
            continue
        n, d1, d1d2 = structure(a2, b2, p)
        a_p = p + 1 - n
        kind = "splits" if p % 4 == 1 else "inert"
        r = max(factor(n))
        k = embedding_degree(p, r) if r > 2 else 1
        if p % 4 == 3:
            assert a_p == 0 and n == p + 1
            assert r == 2 or k == 2
        else:
            assert a_p != 0
        assert d1 % 2 == 0, "E[2] = {O, (0,0), (1,0), (-1,0)} is rational over Q"
        structure_str = f"Z/{d1} &times; Z/{d1d2}"
        cm_rows.append([str(p), kind, "supersingular" if a_p == 0 else "ordinary", str(a_p), str(n), structure_str, str(r), str(k)])

    # ---- MOV at a supersingular prime of y^2 = x^3 - x.
    p = 1001
    while not (is_prime(p) and p % 4 == 3 and is_prime((p + 1) // 4)):
        p += 1
    r = (p + 1) // 4
    assert point_count_ext(p, 0, 1) == p + 1
    k = embedding_degree(p, r)
    assert k == 2 and (p**2 - 1) % r == 0 and (p - 1) % r != 0
    # The r-torsion of E(F_p) is cyclic (r || #E), so p has residue degree k = 2 in Q(E[r]).
    assert (p + 1) % (r * r) != 0

    F2 = Fq(p, [1, 0, 1], symbol="i")  # F_p(i), i^2 = -1, valid as p = 3 mod 4
    E2 = CurveFq(F2, a2, b2)
    i_elt = (0, 1)
    assert F2.mul(i_elt, i_elt) == F2.from_int(-1)

    def lift(P):
        return (F2.from_int(P[0]), F2.from_int(P[1]))

    def distortion(P):
        """(x, y) -> (-x, i y): an automorphism of E defined over F_p(i), not over F_p."""
        x, y = P
        return (F2.neg(x), F2.mul(i_elt, y))

    mov_rng = Rng("isogenylabs/notes/prime-splitting/mov")
    while True:
        x0 = mov_rng.below(p)
        y2 = (x0**3 - x0) % p
        if legendre(y2, p) == 1:
            P = ec_mul(4, (x0, sqrt_mod(y2, p)), a2 % p, p)
            if P is not None:
                break
    assert ec_mul(r, P, a2 % p, p) is None
    secret = mov_rng.between(2, r - 2)
    Q = ec_mul(secret, P, a2 % p, p)
    T = distortion(lift(P))
    assert E2.contains(T) and E2.mul(r, T) is None
    assert T not in {lift(ec_mul(j, P, a2 % p, p)) for j in range(1, r)}, "T must be independent of P"

    fP, miller_rows = miller(E2, lift(P), T, r)
    fQ, _ = miller(E2, lift(Q), T, r)
    exponent = (p * p - 1) // r
    tP, tQ = F2.pow(fP, exponent), F2.pow(fQ, exponent)
    assert tP != F2.one and F2.pow(tP, r) == F2.one
    assert tQ == F2.pow(tP, secret), "bilinearity: t(xP, T) = t(P, T)^x"
    recovered, m, giant_i, baby_j = bsgs(F2, tP, tQ, r)
    assert recovered == secret and ec_mul(recovered, P, a2 % p, p) == Q

    # Show a few Miller rows: first three and last two.
    shown = miller_rows[:3] + ([["&hellip;", "", "", "", ""]] if len(miller_rows) > 5 else []) + miller_rows[-2:]

    # The same curve at the next split prime whose group has a prime factor of at
    # least 100: the pairing exists there too, but its target field is enormous.
    p_split = p + 1
    while True:
        if is_prime(p_split) and p_split % 4 == 1:
            n_split = len(ec_points(a2 % p_split, b2, p_split)) + 1
            r_split = max(factor(n_split))
            if r_split >= 100:
                break
        p_split += 1
    k_split = embedding_degree(p_split, r_split)
    assert k_split > 100

    values = {
        "a": str(a), "b": str(b),
        "disc": str(disc), "bad_primes": ", ".join(str(q) for q in sorted(bad)),
        "cubic_disc": str(cubic_disc),
        "table_lo": str(TABLE_PRIMES[0]), "table_hi": str(TABLE_PRIMES[-1]),
        "bound": f"{CHEBOTAREV_BOUND:,}", "total": f"{total:,}", "total3": f"{total3:,}",
        "n111": f"{counts[1]:,}", "n12": f"{counts[2]:,}", "n3": f"{counts[3]:,}", "full3": f"{full3:,}",
        "exp3": f"{exp3:.0f}", "se3": f"{se3:.0f}",
        "primer_p": "97", "primer_n": str(structure(a, b, 97)[0]), "primer_ap": str(97 + 1 - structure(a, b, 97)[0]),
        **showcase,
        "cm_p": str(p), "cm_r": str(r), "cm_n": str(p + 1), "cm_k": str(k),
        "cm_P": f"({P[0]}, {P[1]})", "cm_Q": f"({Q[0]}, {Q[1]})",
        "cm_T": f"({F2.fmt(T[0])}, {F2.fmt(T[1])})",
        "cm_x": str(secret),
        "cm_fP": F2.fmt(fP), "cm_fQ": F2.fmt(fQ),
        "cm_tP": F2.fmt(tP), "cm_tQ": F2.fmt(tQ),
        "cm_exponent": f"{exponent:,}", "cm_q": f"{p * p:,}",
        "cm_m": str(m), "cm_i": str(giant_i), "cm_j": str(baby_j), "cm_recovered": str(recovered),
        "cm_field_bits": f"{2 * math.log2(p):.0f}",
        "cm_r_bits": str(r.bit_length()),
        "split_p": str(p_split), "split_n": str(n_split), "split_r": str(r_split), "split_k": str(k_split),
        "split_bits": f"{k_split * math.log2(p_split):,.0f}",
    }
    blocks = {
        "two_torsion_table": [{
            "table": {
                "caption": f"y<sup>2</sup> = x<sup>3</sup> + {a}x + {b} at the good primes from {TABLE_PRIMES[0]} to {TABLE_PRIMES[-1]}. "
                           "The pattern is how x<sup>3</sup> + 3x + 2 factors modulo p, by degrees; it is the cycle type of "
                           "Frob<sub>p</sub> in S<sub>3</sub> = GL<sub>2</sub>(F<sub>2</sub>), and the residue degree f is "
                           "the order of that permutation. The build checks every row: f = 1 exactly when d<sub>1</sub> is even, "
                           "f = 3 exactly when #E(F<sub>p</sub>) is odd, and d<sub>1</sub> divides both a<sub>p</sub> &minus; 2 and p &minus; 1.",
                "head": ["p", "pattern of x<sup>3</sup>+3x+2 mod p", "f", "a<sub>p</sub>", "#E(F<sub>p</sub>)", "E(F<sub>p</sub>)", "d<sub>1</sub>"],
                "rows": two_rows,
                "numeric": [0, 2, 3, 4, 6],
            }
        }],
        "chebotarev_table": [{
            "table": {
                "caption": f"All {total:,} good primes below {CHEBOTAREV_BOUND:,}, classified by their Frobenius class in "
                           "Gal(Q(E[2])/Q) = S<sub>3</sub>, and the count of primes that split completely in Q(E[3]). "
                           "Chebotarev's theorem predicts each class with frequency |class| / |group|: 1/6, 1/2, 1/3 "
                           "for S<sub>3</sub>, and 1/|GL<sub>2</sub>(F<sub>3</sub>)| = 1/48 for the identity mod 3. "
                           "The &plusmn; is one binomial standard deviation; the build fails if any count is more than four away.",
                "head": ["Frobenius class", "Primes", "Predicted", "Frequency", "Density"],
                "rows": cheb_rows,
                "numeric": [1, 2, 3, 4],
            }
        }],
        "embedding_table": [{
            "table": {
                "caption": "Primes p and a prime r dividing #E(F<sub>p</sub>) with r not dividing p &minus; 1. "
                           "k = ord<sub>r</sub>(p) is the embedding degree. For each row the build constructs "
                           "F<sub>p<sup>k</sup></sub>, checks r<sup>2</sup> | #E(F<sub>p<sup>k</sup></sub>) from the trace, "
                           "and finds two independent points of order r there, so E[r] &sube; E(F<sub>p<sup>k</sup></sub>); "
                           "and it checks r does not divide p<sup>g</sup> &minus; 1 for any g &lt; k, so no smaller field works. "
                           "The residue degree of p in Q(E[r]) is therefore exactly k.",
                "head": ["p", "#E(F<sub>p</sub>)", "r", "k", "bits of F<sub>p<sup>k</sup></sub>", "#E(F<sub>p<sup>k</sup></sub>)", "draws for 2nd point"],
                "rows": emb_rows,
                "numeric": [0, 1, 2, 3, 4, 6],
            }
        }],
        "cm_table": [{
            "table": {
                "caption": f"y<sup>2</sup> = x<sup>3</sup> &minus; x, which has complex multiplication by Z[i], at the primes from {TABLE_PRIMES[0]} to {TABLE_PRIMES[-1]}. "
                           "p splits in Q(i) when p &equiv; 1 (mod 4) and is inert when p &equiv; 3 (mod 4). "
                           "r is the largest prime factor of #E(F<sub>p</sub>) and k = ord<sub>r</sub>(p). "
                           "The build checks that every inert prime has a<sub>p</sub> = 0, #E = p + 1 and k = 2, and that "
                           "d<sub>1</sub> is always even because the three roots 0, 1, &minus;1 of x<sup>3</sup> &minus; x are rational.",
                "head": ["p", "in Q(i)", "reduction", "a<sub>p</sub>", "#E(F<sub>p</sub>)", "E(F<sub>p</sub>)", "r", "k"],
                "rows": cm_rows,
                "numeric": [0, 3, 4, 6, 7],
            }
        }],
        "miller_table": [{
            "table": {
                "caption": f"Miller's loop for f<sub>{r},P</sub>(T), reading the bits of r = {r} = {bin(r)[2:]}<sub>2</sub> after the leading one. "
                           "Each row squares f and multiplies by the tangent line at the running multiple divided by the vertical line "
                           "through its double, both evaluated at T; a 1 bit then does the same with the chord through P. "
                           "Values are in F<sub>p</sub>(i).",
                "head": ["step", "bit", "operation", "running multiple", "f so far"],
                "rows": shown,
                "numeric": [0],
            }
        }],
    }
    return {"values": values, "blocks": blocks}
