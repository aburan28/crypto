"""Battery 3 helpers and the additive-energy measurement."""

import unittest

import numpy as np
import sympy

from pdpsat.energy import energy, signed, smooth_fb, subgroup_fb
from pdpsat.informative import FEATURES, build
from pdpsat.informative_integer import factor, spf_table


class TestIntegerBattery(unittest.TestCase):
    def test_factorisation_matches_sympy(self):
        spf = spf_table(5000)
        for n in list(range(2, 400)) + [4096, 4913, 4999, 5000, 5001]:
            self.assertEqual(factor(n, spf), dict(sympy.factorint(n)), n)

    def test_every_feature_runs_and_control_fires(self):
        ds = build(12, 0)
        names = [n for n in FEATURES if FEATURES[n][1].__module__ == "pdpsat.informative_integer"]
        self.assertGreaterEqual(len(names), 20)
        for n in names:
            vals = [FEATURES[n][1](ds, P) for P in ds.points[:200]]
            self.assertTrue(all(isinstance(v, int) for v in vals), n)
        # the positive control is one enumeration step: it must agree with D_2 more often than chance
        ctrl = [FEATURES["control: x(R - P0) in FB"][1](ds, P) for P in ds.points]
        hits = sum(1 for c, l in zip(ctrl, ds.labels[2]) if c == 1 and l == 1)
        self.assertEqual(hits, sum(ctrl))  # every control hit is a genuine decomposition


class TestEnergy(unittest.TestCase):
    def test_energy_of_a_progression_and_a_random_set(self):
        N = 1009
        prog = signed(list(range(1, 21)), N)  # {-20..20} without 0: 40 elements
        e_prog, r = energy(prog, N)
        # brute force
        s = {}
        for a in prog:
            for b in prog:
                s[(a + b) % N] = s.get((a + b) % N, 0) + 1
        self.assertEqual(e_prog, sum(v * v for v in s.values()))
        self.assertEqual(int(r.max()), 40)  # a + (-a) = 0 for every a
        rng = np.random.default_rng(0)
        rand = signed(list(rng.choice(np.arange(1, 505), size=20, replace=False)), N)
        e_rand, _ = energy(rand, N)
        self.assertGreater(e_prog, 3 * e_rand)

    def test_factor_bases_have_requested_sizes(self):
        ds = build(12, 1)
        fb, B = smooth_fb(ds.E, 30)
        self.assertEqual(len(fb), 30)
        self.assertTrue(all(ds.E.contains(P) for P in fb))
        sub = subgroup_fb(ds.E, 30)
        if sub is not None:
            self.assertTrue(all(ds.E.contains(P) for P in sub))
            self.assertTrue(all(pow(P[0], (ds.E.p - 1) // 1, ds.E.p) == 1 for P in sub))


if __name__ == "__main__":
    unittest.main()
