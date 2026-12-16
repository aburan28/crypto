"""The prime-field experiments agree with brute force and with the plain solver."""

import unittest

from pdpsat.encode import Options, encode
from pdpsat.instances import instance
from pdpsat.primefield import cubes_on, quadratic_in_x2, solve_cubes, solve_hybrid, solve_order
from pdpsat.semaev import s3
from pdpsat.solve import solve
from pdpsat.truth import decompositions


class PrimeField(unittest.TestCase):
    def test_quadratic_matches_s3(self):
        inst = instance(12, "random", 0)
        E = inst.E
        for x1 in (3, 17, 200):
            A, B, C = quadratic_in_x2(E, x1, inst.R[0])
            for x2 in (5, 40, 99):
                self.assertEqual((A * x2 * x2 + B * x2 + C) % E.p, s3(E.p, E.a, E.b, x1, x2, inst.R[0]))

    def test_hybrid_cubes_and_orders_agree(self):
        for t in range(3):
            inst = instance(12, "random", t)
            truth = decompositions(inst.E, inst.R, 6, 2)
            enc = encode(inst.E, inst.R, 6, 2, Options())
            base = solve(enc, "cadical153")
            self.assertEqual(base.status == "sat", bool(truth))
            for opts in (Options(), Options(table=True)):
                h = solve_hybrid(inst.E, inst.R, 6, "cadical153", opts)
                self.assertEqual(h.status, base.status)
                if h.xs is not None:
                    self.assertIn(tuple(sorted(h.xs)), truth)
            for low in (True, False):
                c = solve_cubes(enc, cubes_on(enc, 2, low), "cadical153")
                self.assertEqual(c["status"], base.status)
                self.assertEqual(len(cubes_on(enc, 2, low)), 16)
            for order in ("native", "low-first", "high-first"):
                self.assertEqual(solve_order(enc, order, "cadical153")["status"], base.status)


if __name__ == "__main__":
    unittest.main()
