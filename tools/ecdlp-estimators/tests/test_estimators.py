"""Run: python3 -m unittest discover -s tests (from tools/ecdlp-estimators)."""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ecdlp_estimators import (BSGS, oracle_budget, ECDLPEstimator, ECDLPProblem, PollardRho, PrimeFieldIC,  # noqa: E402
                              polylog_oracle, semi_regular_dreg)


def ic_time(bits, oracle=None, m=4):
    alg = PrimeFieldIC(ECDLPProblem(bits), oracle=oracle, m_range=(m,), beta_step=0.125)
    return alg.time_complexity()


class Hilbert(unittest.TestCase):
    def test_lead07_desk_check(self):
        # LEAD-07 section 1: m = 3, n = 10, l = 5 -> N = 25, 10 quadratic + 10 cubic,
        # semi-regular series first non-positive at degree 7.
        self.assertEqual(semi_regular_dreg(25, [2] * 10 + [3] * 10), 7)

    def test_more_equations_lower_degree(self):
        self.assertGreaterEqual(semi_regular_dreg(40, [2] * 20), semi_regular_dreg(40, [2] * 40))


class Rho(unittest.TestCase):
    def test_walk_length(self):
        r = PollardRho(ECDLPProblem(100)).optimize()
        self.assertAlmostEqual(r.time_ram, 0.5 * (math.log2(math.pi) + 100 - 2), places=6)

    def test_koblitz_frobenius(self):
        p = ECDLPProblem(129, 131, char=2, n=131, automorphisms=262)
        self.assertAlmostEqual(PollardRho(p).time_complexity(), 60.8, delta=0.1)

    def test_memory_access_charges_only_dp_steps(self):
        p = ECDLPProblem(100)
        ram = PollardRho(p).time_complexity()
        sqrt_model = PollardRho(p, memory_access=2).time_complexity()
        self.assertLess(sqrt_model - ram, 0.1)  # DP fraction absorbs the sqrt(M) cost


class BSGSMemory(unittest.TestCase):
    def test_memory_bound_trades_time(self):
        free = BSGS(ECDLPProblem(80)).optimize()
        capped = BSGS(ECDLPProblem(80, memory_bound=30)).optimize()
        self.assertLessEqual(capped.memory, 30)
        self.assertGreater(capped.time, free.time + 8)


class PrimeIC(unittest.TestCase):
    def slope(self, oracle):
        return (ic_time(240, oracle) - ic_time(120, oracle)) / 120

    def test_ksum_m4_exponent_two_thirds(self):
        # research/fp_ic_p25_20261129 REPORT.md: measured slope 0.667 for the m = 4 pair scan
        self.assertAlmostEqual(self.slope(None), 2 / 3, delta=0.01)

    def test_polylog_m4_exponent_two_fifths(self):
        # REPORT.md section 2: a polylog m = 4 engine gives r^(2/5)
        self.assertAlmostEqual(self.slope(polylog_oracle), 2 / 5, delta=0.01)


class OracleBudget(unittest.TestCase):
    def test_x1_budgets(self):
        # REPORT.md section 2 (X1): with one attempt returning every decomposition,
        # per-attempt budgets for e = 2/5 are 0, 1/5, 2/5, 2/5, 2/5 for m = 4..8.
        b = 4096
        got = [oracle_budget(b, m, 0.4 * b, returns_all=True, beta_step=1.0) for m in (4, 5, 6, 7, 8)]
        self.assertIsNone(got[0])  # m = 4: only polylog, constants push it over
        for value, want in zip(got[1:], (0.2, 0.4, 0.4, 0.4)):
            self.assertAlmostEqual(value / b, want, delta=0.01)


class Estimator(unittest.TestCase):
    def test_fastest_and_band(self):
        est = ECDLPEstimator(ECDLPProblem(61))
        self.assertEqual(est.fastest_algorithm().name, "pollard_rho")
        band = est.band()
        self.assertEqual(est.stable_order(band, "prime_field_ic", "pollard_rho"), ">")

    def test_table_renders(self):
        self.assertIn("pollard_rho", ECDLPEstimator(ECDLPProblem(40)).table())


if __name__ == "__main__":
    unittest.main()
