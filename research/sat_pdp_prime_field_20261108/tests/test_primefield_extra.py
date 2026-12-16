"""Experiments A and B: the small-b curve and the square-root witness."""

import unittest

from pdpsat.ecc import is_prime, legendre, random_prime_order_curve
from pdpsat.encode import Options, encode
from pdpsat.instances import curve_for
from pdpsat.primefield_extra import add_square_witness
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions


class SmallB(unittest.TestCase):
    def test_curve_shape(self):
        E, N, G = curve_for(12, "smallb")
        self.assertEqual(E.a, 0)
        self.assertEqual(E.p % 3, 1)
        self.assertTrue(is_prime(N) and N != E.p)
        self.assertGreaterEqual(E.b, 1)
        self.assertIsNone(E.mul(N, G))


class SquareWitness(unittest.TestCase):
    def test_solution_set_unchanged(self):
        rng = Rng("test/square/12")
        E, N, G = random_prime_order_curve(12, rng)
        seen_sat = False
        for _ in range(3):
            R = E.mul(rng.between(1, N - 1), G)
            truth = decompositions(E, R, 6, 2)
            seen_sat |= bool(truth)
            for mode in ("witness", "restoring"):
                enc = encode(E, R, 6, 2, Options())
                added = add_square_witness(enc, E, mode)
                self.assertGreater(added, 0)
                res = solve(enc, "cadical153", all_solutions=True)
                self.assertEqual(res.status == "sat", bool(truth))
                self.assertEqual(sorted({tuple(sorted(s)) for s in res.solutions}), truth)
                for s in res.solutions:
                    for x in s:
                        self.assertNotEqual(legendre(E.rhs(x), E.p), -1)


if __name__ == "__main__":
    unittest.main()
