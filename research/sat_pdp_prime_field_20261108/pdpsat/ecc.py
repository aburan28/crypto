"""Short Weierstrass curves over F_p with exact integer arithmetic.

This is the arithmetic substrate for the point-decomposition experiments:
primality, square roots, the group law, point and curve orders (by
baby-step giant-step over the Hasse interval), prime-order curve generation
and the factor base.  Everything is exact and deterministic; the only
randomness comes from `pdpsat.rng.Rng`.  Points are `(x, y)` tuples with
0 <= x, y < p, and the point at infinity is `None`.
"""

from __future__ import annotations

from math import gcd, isqrt

from .rng import Rng

Point = tuple[int, int] | None

# The first 12 primes.  Miller-Rabin with exactly these bases is a proof of
# primality for every n < 3.317e24 (Sorenson-Webster), so it is exact here.
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


# ---------------------------------------------------------------------------
# Number theory
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin, exact for n < 3.3e24."""
    if n < 2:
        return False
    for q in _MR_BASES:
        if n % q == 0:
            return n == q
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p) for an odd prime p: 0, 1 or -1."""
    r = pow(a % p, (p - 1) // 2, p)
    if r == 0:
        return 0
    return 1 if r == 1 else -1


def sqrt_mod(a: int, p: int) -> int | None:
    """A square root of a modulo the odd prime p (Tonelli-Shanks), or None."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        return None
    # Write p - 1 = q * 2^s with q odd.
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    # Find a quadratic non-residue z.
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    # Invariant: r^2 = a * t (mod p), t has order dividing 2^(m-1).
    while t != 1:
        # Least i with t^(2^i) = 1.
        i = 0
        t2 = t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def random_prime(bits: int, rng: Rng) -> int:
    """A prime with exactly `bits` bits (top bit set), drawn by rejection."""
    if bits < 2:
        raise ValueError("bits must be at least 2")
    while True:
        n = rng.bits(bits) | (1 << (bits - 1)) | 1
        if is_prime(n):
            return n


def _pollard_rho(n: int) -> int:
    """A non-trivial factor of the odd composite n (Floyd cycle finding)."""
    c = 1
    while True:
        x = y = 2
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = gcd(abs(x - y), n)
        if d != n:
            return d
        c += 1  # the walk collapsed mod n itself; try another polynomial


def factorize(n: int) -> dict[int, int]:
    """Prime factorisation {prime: exponent} of n >= 1.

    Trial division by small numbers, then Pollard rho on what is left.  The
    numbers here are below 2^66 or so, where this takes a few milliseconds.
    """
    if n < 1:
        raise ValueError("n must be positive")
    factors: dict[int, int] = {}
    d = 2
    while d < 1000 and d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
        else:
            f = _pollard_rho(m)
            stack.append(f)
            stack.append(m // f)
    return factors


# ---------------------------------------------------------------------------
# The curve
# ---------------------------------------------------------------------------

class Curve:
    """y^2 = x^3 + a x + b over F_p, short Weierstrass, nonsingular."""

    def __init__(self, p: int, a: int, b: int) -> None:
        if (4 * pow(a, 3, p) + 27 * b * b) % p == 0:
            raise ValueError("singular curve")
        self.p = p
        self.a = a % p
        self.b = b % p

    def rhs(self, x: int) -> int:
        return (x * x * x + self.a * x + self.b) % self.p

    def contains(self, P: Point) -> bool:
        if P is None:
            return True
        x, y = P
        return 0 <= x < self.p and 0 <= y < self.p and (y * y - self.rhs(x)) % self.p == 0

    def neg(self, P: Point) -> Point:
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P: Point, Q: Point) -> Point:
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None  # Q = -P (this also covers doubling a 2-torsion point)
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p  # doubling
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def sub(self, P: Point, Q: Point) -> Point:
        return self.add(P, self.neg(Q))

    def mul(self, k: int, P: Point) -> Point:
        """k*P by double-and-add; k may be negative or zero."""
        if k < 0:
            k = -k
            P = self.neg(P)
        result: Point = None
        addend = P
        while k:
            if k & 1:
                result = self.add(result, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return result

    def lift_x(self, x: int) -> tuple[int, int] | None:
        """The point (x, y) with the smaller y (y <= p - y), or None."""
        y = sqrt_mod(self.rhs(x), self.p)
        if y is None:
            return None
        return (x, min(y, self.p - y))

    def random_point(self, rng: Rng) -> tuple[int, int]:
        """A uniformly random affine point (never None)."""
        while True:
            P = self.lift_x(rng.below(self.p))
            if P is not None:
                # lift_x always returns the smaller y; pick a sign at random.
                return P if rng.below(2) == 0 else self.neg(P)  # type: ignore[return-value]

    def __repr__(self) -> str:
        return f"Curve(p={self.p}, a={self.a}, b={self.b})"


# ---------------------------------------------------------------------------
# Orders
# ---------------------------------------------------------------------------

def _hasse_radius(p: int) -> int:
    """floor(2*sqrt(p)); the trace t of Frobenius satisfies |t| <= this."""
    return isqrt(4 * p)


def _multiple_of_P_by_bsgs(E: Curve, P: tuple[int, int]) -> int:
    """Some M > 0 with M*P = O, found by baby-step giant-step.

    Let Q = (p+1)*P.  The group order is N = p + 1 - t with |t| <= r, so
    N*P = O means Q = t*P with t in [-r, r], and then M = p + 1 - t.  We
    search for t = u*s + i with 0 <= i < s: baby steps tabulate i*P, giant
    steps walk Q - u*(s*P) for u = -U..U, where U*s > r so every t in
    [-r, r] is covered.  A hit Q - u*s*P = i*P gives (p + 1 - (u*s + i))*P = O.
    """
    p = E.p
    r = _hasse_radius(p)
    s = isqrt(2 * r) + 1
    baby: dict[Point, int] = {None: 0}
    R: Point = None
    for i in range(1, s):
        R = E.add(R, P)
        if R in baby:
            # i*P = j*P, so (i - j)*P = O with 0 < i - j < s <= r.  Return the
            # largest multiple of d = i - j that does not exceed p + 1; this
            # is a valid (not necessarily Hasse-interval) multiple of the order.
            d = i - baby[R]
            return ((p + 1) // d) * d
        baby[R] = i
    sP = E.mul(s, P)
    U = r // s + 1
    minus_sP = E.neg(sP)
    T = E.add(E.mul(p + 1, P), E.mul(U, sP))  # Q - u*sP at u = -U
    for u in range(-U, U + 1):
        if T in baby:
            return p + 1 - (u * s + baby[T])
        T = E.add(T, minus_sP)
    raise AssertionError("BSGS failed: the Hasse bound must be violated (is p prime?)")


def point_order(E: Curve, P: Point, N_hint: int | None = None) -> int:
    """The exact order of P.

    With N_hint (a multiple of the order) factor it and reduce; otherwise
    find a multiple M of the order by BSGS over the Hasse interval, factor M
    and reduce.  Reduction: for each prime q | M, divide q out of the
    candidate order while the quotient still kills P.
    """
    if P is None:
        return 1
    if N_hint is None:
        multiple = _multiple_of_P_by_bsgs(E, P)
    else:
        multiple = N_hint
    assert multiple > 0 and E.mul(multiple, P) is None, "hint is not a multiple of the order"
    order = multiple
    for q in factorize(multiple):
        while order % q == 0 and E.mul(order // q, P) is None:
            order //= q
    assert E.mul(order, P) is None
    for q in factorize(order):
        assert E.mul(order // q, P) is not None
    return order


def _count_points_exhaustive(E: Curve) -> int:
    """#E(F_p) by running over all x: 1 (infinity) + sum of (1 + chi(rhs(x)))."""
    return 1 + sum(1 + legendre(E.rhs(x), E.p) for x in range(E.p))


def _curve_order_from_point_orders(E: Curve, rng: Rng, max_points: int = 100) -> int | None:
    """#E(F_p) from lcm of point orders, or None if max_points draws are not enough."""
    p = E.p
    r = _hasse_radius(p)
    lo, hi = p + 1 - r, p + 1 + r
    L = 1
    for _ in range(max_points):
        P = E.random_point(rng)
        n = point_order(E, P)
        L = L * n // gcd(L, n)
        # Why this is exact: the true order N is a multiple of every point
        # order, hence of L, and N lies in [lo, hi] by Hasse's theorem.  If
        # exactly one multiple of L lies in [lo, hi], it must be N.  (When
        # L > 2r, i.e. L > 4*sqrt(p) roughly, at most one multiple fits.)
        first = -(-lo // L)   # ceil(lo / L)
        last = hi // L
        if first == last:
            N = first * L
            for _ in range(3):
                assert E.mul(N, E.random_point(rng)) is None
            return N
    return None


def curve_order(E: Curve, rng: Rng) -> int:
    """#E(F_p).

    Draw random points, compute each order with point_order and keep the lcm
    L; return once exactly one multiple of L lies in the Hasse interval.  For
    p < 2^12 (or in the astronomically unlikely case that the group has a
    tiny exponent so that 100 points do not pin N down) count exhaustively.
    """
    if E.p >= (1 << 12):
        N = _curve_order_from_point_orders(E, rng)
        if N is not None:
            return N
        if E.p >= (1 << 26):
            raise RuntimeError("could not determine the curve order")
    return _count_points_exhaustive(E)


def pseudo_mersenne_prime(bits: int) -> int:
    """The largest prime p = 2^bits - c with c odd and c < 2^(bits/2): the shape
    of the Curve25519 and secp256k1 primes, for which reduction is a fold."""
    for c in range(1, 1 << (bits // 2), 2):
        if is_prime((1 << bits) - c):
            return (1 << bits) - c
    raise ValueError("no pseudo-Mersenne prime of that size")


def random_prime_order_curve(bits: int, rng: Rng, p: int | None = None) -> tuple[Curve, int, tuple[int, int]]:
    """(E, N, G) with E over a random `bits`-bit prime p, N = #E prime, G of order N.

    p is fixed (drawn here, or given); (a, b) are redrawn until the curve is
    nonsingular and N is prime.  Anomalous curves (N == p, where the discrete
    log is easy via Smart's attack) are also rejected.
    """
    if p is None:
        p = random_prime(bits, rng)
    while True:
        a = rng.below(p)
        b = rng.below(p)
        try:
            E = Curve(p, a, b)
        except ValueError:
            continue
        N = curve_order(E, rng)
        if N != p and is_prime(N):
            # Every non-identity point has order N, since N is prime.
            G = E.random_point(rng)
            assert E.mul(N, G) is None
            return E, N, G


def factor_base(E: Curve, ell: int) -> list[tuple[int, int]]:
    """All points with 0 <= x < 2^ell, one per x (the smaller-y one), sorted by x."""
    base = []
    for x in range(min(1 << ell, E.p)):
        P = E.lift_x(x)
        if P is not None:
            base.append(P)
    return base
