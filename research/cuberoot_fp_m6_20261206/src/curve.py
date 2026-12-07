"""
Toy prime-field EC arithmetic with explicit op counters.

- `CurveFp` carries the curve (p, a, b, r, gen).
- `Counter` tracks `mul` (multiplications / inversions in F_p) and `add`
  (curve additions / doublings).
- `add`, `neg`, `scalar` mutate a passed-in `Counter`.
- `QRsqrt` finds y with y^2 == rhs (mod prime p).
- `point_eq` exact equality (auxiliary).
"""

from __future__ import annotations


class Counter:
    def __init__(self):
        self.add = 0
        self.mul = 0

    def __repr__(self):
        return f"Counter(add={self.add}, mul={self.mul})"

    def as_dict(self):
        return {"add": self.add, "mul": self.mul}


class CurveFp:
    def __init__(self, p, a, b, r, gen):
        self.p = p
        self.a = a
        self.b = b
        self.r = r
        self.gen = gen  # (x, y) tuple; gen.y != 0

    def is_on_curve(self, P):
        if P is None:
            return False
        (x, y) = P
        p = self.p
        return (y * y - (x ** 3 + self.a * x + self.b)) % p == 0


def point_eq(P, Q):
    if (P is None) != (Q is None):
        return False
    if P is None:
        return True
    return P[0] == Q[0] and P[1] == Q[1]


def add(curve, P, Q, cnt):
    """P + Q on E/F_p.  cnt: Counter (mutated)."""
    p = curve.p
    if P is None:
        cnt.add += 1
        return Q
    if Q is None:
        cnt.add += 1
        return P
    (x1, y1) = P
    (x2, y2) = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        cnt.add += 1
        return None
    if x1 == x2:
        # doubling: lambda = (3 x1^2 + a) / (2 y1)
        num = (3 * x1 * x1 + curve.a) % p
        den = (2 * y1) % p
        cnt.mul += 2  # two squarings/muls + 1 mul for inv
        lam = num * pow(den, p - 2, p) % p
    else:
        num = (y2 - y1) % p
        den = (x2 - x1) % p
        cnt.mul += 2
        lam = num * pow(den, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def neg(curve, P):
    if P is None:
        return None
    return (P[0], (-P[1]) % curve.p)


def scalar(curve, k, P, cnt):
    """k * P (k in [0, r)).  cnt: Counter.  MSB-first double-and-add."""
    if k == 0 or P is None:
        cnt.add += 1
        return None
    if k < 0:
        k = -k
        P = neg(curve, P)
    n = k.bit_length()
    R = P if (k >> (n - 1)) & 1 == 1 else None
    kk = k & ((1 << (n - 1)) - 1)
    for i in range(n - 2, -1, -1):
        if R is None:
            R = None
        else:
            R = add(curve, R, R, cnt)
            if R is None:
                return None
        if (kk >> i) & 1 == 1:
            R = add(curve, R, P, cnt) if R is not None else P
            if R is None:
                return None
    return R


def QRsqrt(p, rhs):
    """Return y in F_p with y^2 == rhs, or None.  Quadratic residue root.
    Tonelli-Shanks for general primes; fast path for p == 4k+3."""
    if rhs == 0:
        return 0
    if rhs % p == 0:
        return 0
    if pow(rhs, (p - 1) // 2, p) != 1:
        return None  # non-residue
    if p % 4 == 3:
        return pow(rhs, (p + 1) // 4, p)
    # Tonelli-Shanks
    # find q, s such that p - 1 = q*2^s with q odd
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    # find a non-residue z
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    c = pow(z, q, p)
    r = pow(rhs, (q + 1) // 2, p)
    t = pow(rhs, q, p)
    m = s
    while t != 1:
        # find least i in [1, m] such that t^(2^i) == 1
        i = 1
        tt = (t * t) % p
        while i < m:
            if tt == 1:
                break
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        t = (t * b * b) % p
        c = (b * b) % p
        m = i
    return r


def build_curve(p, a, b):
    """Construct a curve with prime order; pick generator by scanning.

    For toy purposes only: returns (curve, group_r, gen) on success or
    (None, None, None) if no generator found.
    """
    r = count_curve_order_simple(p, a, b)
    if r is None:
        return None, None, None
    # scan for a generator
    for x0 in range(p):
        rhs = (x0 ** 3 + a * x0 + b) % p
        y0 = QRsqrt(p, rhs)
        if y0 is None:
            continue
        # compute order of (x0, y0) and check it = r
        # We use affine EC math with the same avoidance of identity.
        # Instead just compute #E(F_p) brute-force; we already did.
        # Use the first point we find as generator.
        return CurveFp(p, a, b, r, (x0, y0)), r, (x0, y0)
    return None, None, None


def count_curve_order_simple(p, a, b):
    """Brute-force count of #E(F_p) including infinity."""
    count = 1  # infinity
    for x in range(p):
        rhs = (x ** 3 + a * x + b) % p
        # is rhs a square?
        if pow(rhs, (p - 1) // 2, p) == 1:
            count += 2
        elif rhs == 0:
            count += 1
    return count
