#!/usr/bin/env python3
"""Minimal, self-contained finite-field arithmetic F_p and F_{p^k}.

Pure Python (no flint / sympy). Elements of F_{p^k} are tuples of k ints in
[0,p), little-endian coefficients of a polynomial modulo an irreducible
`modpoly` of degree k over F_p. For k=1 we use plain ints mod p.

This file is deliberately tiny and only fast enough for toy-size point counts
(p up to ~50, k up to 3). Everything here is exact integer arithmetic.
"""
from __future__ import annotations


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def find_irreducible(p: int, k: int):
    """Return the coefficient tuple (len k) of a monic irreducible of degree k
    over F_p, as the reduction rule x^k = -(c_0 + c_1 x + ... + c_{k-1} x^{k-1}).
    For k in {2,3} irreducibility over F_p is equivalent to having no root."""
    assert k in (2, 3)
    def has_root(coeffs):  # coeffs: constant..x^{k-1}, monic x^k implied
        for x in range(p):
            val = 0
            xp = 1
            for c in coeffs:
                val = (val + c * xp) % p
                xp = (xp * x) % p
            val = (val + xp) % p  # + x^k
            if val == 0:
                return True
        return False
    import itertools
    for consts in itertools.product(range(p), repeat=k):
        if consts[0] == 0:
            continue  # need nonzero constant term to possibly be irreducible
        if not has_root(list(consts)):
            return list(consts)
    raise RuntimeError("no irreducible found")


class GF:
    """F_{p^k}. k=1 -> ints mod p. Elements represented as tuples length k."""

    def __init__(self, p: int, k: int = 1):
        self.p = p
        self.k = k
        self.q = p ** k
        if k > 1:
            self.red = find_irreducible(p, k)  # x^k = -sum red[i] x^i

    # ---- element constructors ----
    def zero(self):
        return 0 if self.k == 1 else tuple([0] * self.k)

    def one(self):
        return 1 if self.k == 1 else tuple([1] + [0] * (self.k - 1))

    def from_int(self, a):  # embed prime field element
        a %= self.p
        return a if self.k == 1 else tuple([a] + [0] * (self.k - 1))

    def elements(self):
        if self.k == 1:
            for a in range(self.p):
                yield a
        else:
            import itertools
            for t in itertools.product(range(self.p), repeat=self.k):
                yield t

    # ---- arithmetic ----
    def add(self, a, b):
        if self.k == 1:
            return (a + b) % self.p
        return tuple((x + y) % self.p for x, y in zip(a, b))

    def sub(self, a, b):
        if self.k == 1:
            return (a - b) % self.p
        return tuple((x - y) % self.p for x, y in zip(a, b))

    def neg(self, a):
        if self.k == 1:
            return (-a) % self.p
        return tuple((-x) % self.p for x in a)

    def mul(self, a, b):
        p = self.p
        if self.k == 1:
            return (a * b) % p
        k = self.k
        # schoolbook into length 2k-1 then reduce
        conv = [0] * (2 * k - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        conv[i + j] = (conv[i + j] + ai * bj) % p
        red = self.red
        for deg in range(2 * k - 2, k - 1, -1):
            c = conv[deg]
            if c:
                conv[deg] = 0
                # x^deg = x^{deg-k} * x^k = x^{deg-k} * (-sum red[i] x^i)
                base = deg - k
                for i in range(k):
                    conv[base + i] = (conv[base + i] - c * red[i]) % p
        return tuple(conv[:k])

    def pow(self, a, e):
        if e == 0:
            return self.one()
        result = self.one()
        base = a
        while e > 0:
            if e & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            e >>= 1
        return result

    def is_zero(self, a):
        return a == 0 if self.k == 1 else all(x == 0 for x in a)

    def is_square(self, a):
        """True iff a is a (possibly zero) square in F_q."""
        if self.is_zero(a):
            return True
        e = (self.q - 1) // 2
        r = self.pow(a, e)
        return r == self.one()

    def poly_eval(self, coeffs_int, x):
        """Evaluate sum coeffs_int[i] * x^i, coeffs_int are prime-field ints."""
        val = self.zero()
        xp = self.one()
        for c in coeffs_int:
            if c % self.p:
                val = self.add(val, self.mul(self.from_int(c), xp))
            xp = self.mul(xp, x)
        return val
