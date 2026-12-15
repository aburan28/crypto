"""End-to-end index calculus on a small curve, by brute force and by SAT."""

import unittest

from pdpsat.ecc import random_prime_order_curve
from pdpsat.encode import Options
from pdpsat.index_calculus import index_calculus
from pdpsat.rng import Rng

BITS, ELL, M = 12, 6, 2


class IndexCalculusTest(unittest.TestCase):
    def setUp(self) -> None:
        rng = Rng("test/index-calculus")
        self.E, self.N, self.G = random_prime_order_curve(BITS, rng)
        self.k = rng.between(2, self.N - 1)
        self.Q = self.E.mul(self.k, self.G)

    def run_ic(self, **kw) -> dict:
        res = index_calculus(self.E, self.N, self.G, self.Q, ELL, M, rng=Rng("test/ic-run"), **kw)
        print({key: (round(v, 3) if isinstance(v, float) else v) for key, v in res.items()})
        self.assertEqual(res["k"], self.k)
        self.assertTrue(res["k_verified"])
        return res

    def test_brute_force(self) -> None:
        self.run_ic(brute_force=True)

    def test_sat(self) -> None:
        res = self.run_ic(solver="cadical195", options=Options())
        self.assertEqual(res["timeouts"], 0)


if __name__ == "__main__":
    unittest.main()
