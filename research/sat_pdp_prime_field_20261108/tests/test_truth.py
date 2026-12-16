"""Tests for pdpsat.truth, cross-checked against the most naive enumeration."""

import unittest
from itertools import product

from pdpsat.ecc import Curve, factor_base, random_prime_order_curve
from pdpsat.rng import Rng
from pdpsat.truth import decomposable_fraction, decompositions, signed_decomposition


def naive_table(E: Curve, ell: int, m: int) -> dict:
    """{R: set of sorted x-tuples}: every ordered m-tuple of points (both y's), summed."""
    points = []
    for x in range(1 << ell):
        for y in range(E.p):
            if (y * y - E.rhs(x)) % E.p == 0:
                points.append((x, y))
    table: dict = {}
    for tup in product(points, repeat=m):
        total = None
        for P in tup:
            total = E.add(total, P)
        if total is not None:
            table.setdefault(total, set()).add(tuple(sorted(P[0] for P in tup)))
    return table


class DecompositionTests(unittest.TestCase):
    def setUp(self):
        self.rng = Rng("truth")
        self.E, self.N, self.G = random_prime_order_curve(14, self.rng)

    def check_against_naive(self, ell: int, m: int, max_checked: int):
        E = self.E
        table = naive_table(E, ell, m)
        self.assertGreater(len(table), 0)
        keys = sorted(table)[:: max(1, len(table) // max_checked)]
        for R in keys:
            expected = sorted(table[R])
            got = decompositions(E, R, ell, m)
            self.assertEqual(got, expected, R)
            self.assertEqual(len(set(got)), len(got))
            for xs in got:
                self.assertEqual(list(xs), sorted(xs))
                signs = signed_decomposition(E, R, xs)
                self.assertIsNotNone(signs)
                total = None
                for s, x in zip(signs, xs):
                    P = E.lift_x(x)
                    total = E.add(total, P if s == 1 else E.neg(P))
                self.assertEqual(total, R)
        # Points that are not reachable have no decomposition.
        missing = 0
        for k in range(1, 200):
            R = E.mul(k, self.G)
            if R not in table:
                self.assertEqual(decompositions(E, R, ell, m), [], R)
                missing += 1
        return missing

    def test_m2_ell6(self):
        self.check_against_naive(6, 2, 300)

    def test_m3_ell5(self):
        self.check_against_naive(5, 3, 40)

    def test_m1(self):
        E = self.E
        P = factor_base(E, 6)[3]
        self.assertEqual(decompositions(E, P, 6, 1), [(P[0],)])
        self.assertEqual(decompositions(E, E.neg(P), 6, 1), [(P[0],)])

    def test_repeated_x_is_allowed(self):
        E = self.E
        P = factor_base(E, 6)[2]
        R = E.add(P, P)
        self.assertIn((P[0], P[0]), decompositions(E, R, 6, 2))

    def test_signed_decomposition(self):
        E = self.E
        P1, P2 = factor_base(E, 6)[1:3]
        R = E.sub(P1, P2)
        self.assertEqual(signed_decomposition(E, R, (P1[0], P2[0])), (1, -1))
        self.assertIsNone(signed_decomposition(E, E.mul(7, R), (P1[0], P2[0])))
        # A non-curve x gives None.
        bad = next(x for x in range(E.p) if E.lift_x(x) is None)
        self.assertIsNone(signed_decomposition(E, R, (bad, P2[0])))

    def test_decomposable_fraction(self):
        E, N, G = self.E, self.N, self.G
        count, trials = decomposable_fraction(E, 6, 2, 40, Rng("frac"), G, N)
        self.assertEqual(trials, 40)
        self.assertTrue(0 <= count <= 40)
        # Reproducible, and consistent with decompositions().
        rng = Rng("frac")
        expected = 0
        for _ in range(40):
            R = E.mul(rng.between(1, N - 1), G)
            expected += bool(decompositions(E, R, 6, 2))
        self.assertEqual(count, expected)


if __name__ == "__main__":
    unittest.main()
