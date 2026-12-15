"""The attack driver: shared-table decomposers recover k, rho recovers k, additions are counted."""

import unittest

from pdpsat.attack import (CountingCurve, enum_decomposer, ksum_table, ksum_table_naive, mitm_decomposer, mitm_decomposer_v2,
                           pollard_rho_neg, run_ic, run_rho)
from pdpsat.rng import Rng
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

    def test_fast_table_equals_naive_and_v2_matches_brute_force(self):
        for t in range(3):
            inst = instance(10, "random", t)
            E = inst.E
            for ell, m in [(4, 3), (5, 3), (5, 4)]:
                fb = factor_base(E, ell)
                if len(fb) < m:
                    continue
                for k in range(1, m):
                    fast = ksum_table(E, fb, k)
                    self.assertEqual({T: sorted(v) for T, v in fast.items()},
                                     {T: sorted(v) for T, v in ksum_table_naive(E, fb, k).items()})
                    found = mitm_decomposer_v2(E, fb, m, k, fast)(inst.R)
                    truth = [x for x in decompositions(E, inst.R, ell, m) if len(set(x)) == m]
                    self.assertEqual(found is not None, bool(truth), (t, ell, m, k))
                    if found:
                        T = None
                        for x, s in zip(*found):
                            P = E.lift_x(x)
                            T = E.add(T, P if s == 1 else E.neg(P))
                        self.assertEqual(T, inst.R)
                        self.assertEqual(len(set(found[0])), m)

    def test_enum_baseline_matches_brute_force(self):
        for t in range(3):
            inst = instance(10, "random", t)
            for ell, m in [(4, 2), (4, 3), (5, 3), (5, 4)]:
                fb = factor_base(inst.E, ell)
                if len(fb) < m:
                    continue
                found = enum_decomposer(inst.E, fb, m)(inst.R)
                truth = [x for x in decompositions(inst.E, inst.R, ell, m) if len(set(x)) == m]
                self.assertEqual(found is not None, bool(truth), (t, ell, m))
                if found:
                    T = None
                    for x, s in zip(*found):
                        P = inst.E.lift_x(x)
                        T = inst.E.add(T, P if s == 1 else inst.E.neg(P))
                    self.assertEqual(T, inst.R)

    def test_rho_with_negation_map(self):
        for t in range(3):
            inst = instance(12, "random", t)
            r = pollard_rho_neg(inst.E, inst.N, inst.G, inst.R, Rng(f"test/rhoneg/{t}"))
            self.assertEqual(inst.E.mul(r["k"], inst.G), inst.R)

    def test_counting(self):
        inst = instance(10, "random", 0)
        E = CountingCurve.of(inst.E)
        E.add(inst.R, inst.R)
        E.mul(5, inst.R)
        self.assertEqual(E.adds, 1 + 5)


if __name__ == "__main__":
    unittest.main()
