"""The SAT encoding against brute force: sound (every model is a decomposition)
and complete (unsatisfiable only when there is none), for every option."""

import unittest

from pdpsat.ecc import random_prime_order_curve, pseudo_mersenne_prime
from pdpsat.encode import Options, encode
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions


class Encoding(unittest.TestCase):
    def check(self, bits, ell, m, variants, p=None, trials=4):
        rng = Rng(f"test/encode/{bits}/{m}")
        E, N, G = random_prime_order_curve(bits, rng, p=p)
        seen_sat = False
        for _ in range(trials):
            R = E.mul(rng.between(1, N - 1), G)
            truth = decompositions(E, R, ell, m)
            seen_sat |= bool(truth)
            for opts in variants:
                res = solve(encode(E, R, ell, m, opts), "cadical153", all_solutions=True)
                self.assertEqual(res.status == "sat", bool(truth), (opts, res.status, truth))
                self.assertEqual(sorted({tuple(sorted(s)) for s in res.solutions}), truth, opts)
                self.assertEqual(res.spurious, 0, opts)
        return seen_sat

    def test_two_points_every_option(self):
        variants = [Options(), Options(symmetric=False), Options(reduce="eager"),
                    Options(table=True), Options(symmetry=False), Options(modular="restoring"),
                    Options(modular="restoring", reduce="eager")]
        self.assertTrue(self.check(11, 5, 2, variants, trials=3))

    def test_fold_on_pseudo_mersenne_prime(self):
        p = pseudo_mersenne_prime(12)
        self.check(12, 6, 2, [Options(modular="fold"), Options(modular="fold", reduce="eager")], p=p, trials=3)

    def test_three_points_with_witness(self):
        variants = [Options(), Options(modular="restoring")]
        self.check(10, 3, 3, variants, trials=2)

    def test_three_points_direct_s4(self):
        self.check(10, 3, 3, [Options(direct=True), Options(direct=True, reduce="eager")], trials=3)

    def test_rejects_two_torsion_target(self):
        E, N, G = random_prime_order_curve(12, Rng("test/encode/2t"))
        with self.assertRaises(ValueError):
            encode(E, (G[0], 0), 4, 2)


if __name__ == "__main__":
    unittest.main()
