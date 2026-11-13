"""The attack driver: shared-table decomposers recover k, rho recovers k, additions are counted."""

import unittest

from pdpsat.attack import CountingCurve, ksum_table, mitm_decomposer, run_ic, run_rho
from pdpsat.ecc import factor_base
from pdpsat.instances import instance
from pdpsat.truth import decompositions


class TestAttack(unittest.TestCase):
    def test_mitm_decomposer_matches_brute_force(self):
        for t in range(4):
            inst = instance(10, "random", t)
            for ell, m in [(4, 2), (4, 3), (5, 3)]:
                fb = factor_base(inst.E, ell)
                if len(fb) < m:
                    continue
                for k in range(1, m):
                    dec = mitm_decomposer(inst.E, fb, m, k, ksum_table(inst.E, fb, k))
                    found = dec(inst.R)
                    truth = [x for x in decompositions(inst.E, inst.R, ell, m) if len(set(x)) == m]
                    self.assertEqual(found is not None, bool(truth), (t, ell, m, k))
                    if found:
                        T = None
                        for x, s in zip(*found):
                            P = inst.E.lift_x(x)
                            T = inst.E.add(T, P if s == 1 else inst.E.neg(P))
                        self.assertEqual(T, inst.R)

    def test_attacks_recover_k(self):
        for method in ("py", "prop"):
            r = run_ic(12, 5, 3, 2, method, label="test/attack")
            self.assertGreater(r["adds"], r["table_adds"])
        for r in run_rho(12, reps=2, label="test/attack"):
            self.assertGreater(r["adds"], 0)

    def test_counting(self):
        inst = instance(10, "random", 0)
        E = CountingCurve.of(inst.E)
        E.add(inst.R, inst.R)
        E.mul(5, inst.R)
        self.assertEqual(E.adds, 1 + 5)


if __name__ == "__main__":
    unittest.main()
