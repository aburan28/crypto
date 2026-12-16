"""Tests for pdpsat.ecc: number theory, group law, orders, curve generation."""

import unittest

from pdpsat.ecc import (
    Curve,
    _curve_order_from_point_orders,
    curve_order,
    factor_base,
    factorize,
    is_prime,
    legendre,
    point_order,
    random_prime,
    random_prime_order_curve,
    sqrt_mod,
)
from pdpsat.rng import Rng
from math import isqrt


def naive_count(E: Curve) -> int:
    """#E(F_p) by testing every x with Euler's criterion done by hand, +1 for infinity."""
    total = 1
    for x in range(E.p):
        r = E.rhs(x)
        if r == 0:
            total += 1
        elif pow(r, (E.p - 1) // 2, E.p) == 1:
            total += 2
    return total


def naive_order(E: Curve, P) -> int:
    """Order of P by repeated addition."""
    k, Q = 1, P
    while Q is not None:
        Q = E.add(Q, P)
        k += 1
    return k


def small_primes(lo: int, hi: int) -> list[int]:
    return [n for n in range(lo, hi) if n > 1 and all(n % d for d in range(2, isqrt(n) + 1))]


class NumberTheoryTests(unittest.TestCase):
    def test_is_prime_matches_trial_division(self):
        for n in range(0, 5000):
            expected = n > 1 and all(n % d for d in range(2, isqrt(n) + 1))
            self.assertEqual(is_prime(n), expected, n)

    def test_is_prime_hard_cases(self):
        for c in (561, 1105, 3215031751, 3825123056546413051):  # Carmichael / strong pseudoprimes
            self.assertFalse(is_prime(c), c)
        for q in (2**61 - 1, 2**64 - 59, (1 << 89) - 1):
            self.assertTrue(is_prime(q), q)

    def test_legendre_and_sqrt(self):
        for p in (3, 7, 17, 41, 97, 257, 1009, 65537):  # includes p = 1 mod 8 and p = 3 mod 4
            squares = {x * x % p for x in range(p)}
            for a in range(0, p, max(1, p // 200)):
                if a == 0:
                    self.assertEqual(legendre(a, p), 0)
                    self.assertEqual(sqrt_mod(a, p), 0)
                elif a in squares:
                    self.assertEqual(legendre(a, p), 1)
                    self.assertEqual(sqrt_mod(a, p) ** 2 % p, a)
                else:
                    self.assertEqual(legendre(a, p), -1)
                    self.assertIsNone(sqrt_mod(a, p))

    def test_random_prime(self):
        rng = Rng("rp")
        for bits in (12, 20, 40, 64):
            p = random_prime(bits, rng)
            self.assertEqual(p.bit_length(), bits)
            self.assertTrue(is_prime(p))

    def test_factorize(self):
        for n in (1, 2, 12, 97, 2**20 * 3**5, 1009 * 1013, 4294967291 * 4294967279, (2**31 - 1) ** 2):
            f = factorize(n)
            prod = 1
            for q, e in f.items():
                self.assertTrue(is_prime(q))
                prod *= q**e
            self.assertEqual(prod, n)


class CurveArithmeticTests(unittest.TestCase):
    def setUp(self):
        self.rng = Rng("arith")
        self.E, self.N, self.G = random_prime_order_curve(20, self.rng)

    def test_singular_rejected(self):
        with self.assertRaises(ValueError):
            Curve(101, 0, 0)

    def test_group_laws(self):
        E, rng = self.E, self.rng
        for _ in range(20):
            P, Q, R = (E.random_point(rng) for _ in range(3))
            self.assertTrue(E.contains(E.add(P, Q)))
            self.assertEqual(E.add(P, Q), E.add(Q, P))
            self.assertEqual(E.add(E.add(P, Q), R), E.add(P, E.add(Q, R)))
            self.assertIsNone(E.add(P, E.neg(P)))
            self.assertEqual(E.add(P, None), P)
            self.assertEqual(E.sub(E.add(P, Q), Q), P)
            self.assertEqual(E.add(P, P), E.mul(2, P))

    def test_mul(self):
        E, rng = self.E, self.rng
        P = E.random_point(rng)
        acc = None
        for k in range(0, 12):
            self.assertEqual(E.mul(k, P), acc)
            self.assertEqual(E.mul(-k, P), E.neg(acc))
            acc = E.add(acc, P)
        self.assertIsNone(E.mul(self.N, P))
        self.assertEqual(E.mul(self.N + 5, P), E.mul(5, P))

    def test_lift_x(self):
        E = self.E
        found = 0
        for x in range(200):
            P = E.lift_x(x)
            if P is None:
                self.assertEqual(legendre(E.rhs(x), E.p), -1)
                continue
            found += 1
            self.assertEqual(P[0], x)
            self.assertTrue(E.contains(P))
            self.assertLessEqual(P[1], E.p - P[1])
            self.assertEqual(E.lift_x(x), E.lift_x(E.neg(P)[0]))
        self.assertGreater(found, 50)


class OrderTests(unittest.TestCase):
    def test_orders_vs_exhaustive_small_p(self):
        rng = Rng("small-orders")
        pinned = 0
        total = 0
        for p in small_primes(100, 1000)[::9]:
            for _ in range(3):
                try:
                    E = Curve(p, rng.below(p), rng.below(p))
                except ValueError:
                    continue
                N = naive_count(E)
                # Hasse bound sanity.
                self.assertLessEqual(abs(p + 1 - N), 2 * p**0.5)
                for _ in range(3):
                    P = E.random_point(rng)
                    expected = naive_order(E, P)
                    self.assertEqual(point_order(E, P), expected)
                    self.assertEqual(point_order(E, P, N_hint=N), expected)
                self.assertEqual(curve_order(E, rng), N)
                # The point-order method itself (curve_order counts exhaustively for p < 2^12).
                total += 1
                got = _curve_order_from_point_orders(E, rng)
                if got is not None:
                    pinned += 1
                    self.assertEqual(got, N)
        self.assertGreater(total, 20)
        self.assertGreaterEqual(pinned, total - 2)

    def test_point_order_of_identity(self):
        self.assertEqual(point_order(Curve(101, 2, 3), None), 1)

    def test_curve_order_vs_exhaustive_16_bit(self):
        rng = Rng("mid-orders")
        p = random_prime(16, rng)
        for _ in range(3):
            E = Curve(p, rng.below(p), rng.below(p))
            self.assertEqual(curve_order(E, rng), naive_count(E))

    def test_point_order_large_p(self):
        # 40-bit prime: the order must divide #E and be reproduced with the hint.
        rng = Rng("big-orders")
        p = random_prime(40, rng)
        E = Curve(p, rng.below(p), rng.below(p))
        N = curve_order(E, rng)
        self.assertLessEqual(abs(p + 1 - N), 2 * isqrt(p) + 2)
        for _ in range(3):
            P = E.random_point(rng)
            n = point_order(E, P)
            self.assertEqual(N % n, 0)
            self.assertIsNone(E.mul(n, P))
            self.assertEqual(point_order(E, P, N_hint=N), n)

    def test_random_prime_order_curve(self):
        rng = Rng("prime-order")
        E, N, G = random_prime_order_curve(16, rng)
        self.assertEqual(E.p.bit_length(), 16)
        self.assertTrue(is_prime(N))
        self.assertLessEqual(abs(E.p + 1 - N), 2 * isqrt(E.p) + 1)
        self.assertEqual(N, naive_count(E))
        self.assertIsNotNone(G)
        self.assertTrue(E.contains(G))
        self.assertIsNone(E.mul(N, G))
        self.assertEqual(point_order(E, G), N)


class FactorBaseTests(unittest.TestCase):
    def test_factor_base(self):
        E, _, _ = random_prime_order_curve(16, Rng("fb"))
        for ell in (3, 6, 9):
            base = factor_base(E, ell)
            direct = [x for x in range(1 << ell) if legendre(E.rhs(x), E.p) != -1]
            self.assertEqual([P[0] for P in base], direct)
            for P in base:
                self.assertLess(P[0], 1 << ell)
                self.assertTrue(E.contains(P))
                self.assertLessEqual(P[1], E.p - P[1])


if __name__ == "__main__":
    unittest.main()
