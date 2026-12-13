"""Algebraic factor-base encodings against brute force (small fields, a few targets)."""

import unittest

from pysat.solvers import Solver

from pdpsat.algfb import (AlgOptions, alg_instance, curve_for, encode_alg, fb_decompositions, forbid_complement,
                          interval_base, subgroup, subgroup_base, subgroup_generator)
from pdpsat.cnf import CNF
from pdpsat.ecc import Curve, factorize, random_prime_order_curve
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions


def solutions(enc):
    res = solve(enc, "cadical153", all_solutions=True)
    assert res.spurious == 0
    return sorted({tuple(sorted(s)) for s in res.solutions})


class Subgroups(unittest.TestCase):
    def test_generator_orders(self):
        for p, k in ((2113, 64), (2113, 33), (1021, 12), (241, 15), (12289, 1024), (1021, 1)):
            g = subgroup_generator(p, k)
            H = subgroup(p, k)
            self.assertEqual(len(set(H)), k)
            self.assertEqual(pow(g, k, p), 1)
            for q in (factorize(k) if k > 1 else {}):
                self.assertNotEqual(pow(g, k // q, p), 1)
            self.assertTrue(all(pow(h, k, p) == 1 for h in H))

    def test_instances_deterministic_and_equal_size(self):
        for bits in (10, 12):
            c = curve_for(bits)
            self.assertEqual(c, curve_for(bits))
            p = c[0]
            self.assertEqual(p.bit_length(), bits)
            self.assertEqual((p - 1) % (1 << max(__import__("pdpsat.algfb").algfb.ELLS[bits])), 0)
            E = Curve(*c[:3])
            for ell in set(__import__("pdpsat.algfb").algfb.ELLS[bits]):
                a, h = len(interval_base(E, ell)), len(subgroup_base(E, 1 << ell))
                self.assertLessEqual(abs(a - h), max(2, a // 5), (bits, ell, a, h))
            i1, i2 = alg_instance(c, bits, 0), alg_instance(c, bits, 0)
            self.assertEqual(i1.R, i2.R)
            self.assertNotEqual(alg_instance(c, bits, 1).R, i1.R)

    def test_forbid_complement(self):
        for allowed in ([], [0], [5], [1, 2, 3, 9, 14], list(range(16)), [7, 8]):
            cnf = CNF()
            bits = cnf.vars(4)
            forbid_complement(cnf, bits, allowed)
            with Solver(name="cadical153", bootstrap_with=cnf.clauses) as s:
                for v in range(16):
                    assum = [b if v >> i & 1 else -b for i, b in enumerate(bits)]
                    self.assertEqual(s.solve(assumptions=assum), v in allowed, (allowed, v))


class Decomposition(unittest.TestCase):
    def check(self, E, R, m, k, ell, kinds, direct=False, **kw):
        truth = fb_decompositions(E, R, subgroup_base(E, k), m)
        for fb in kinds:
            enc = encode_alg(E, R, m, k, AlgOptions(fb=fb, direct=direct, **kw), ell=ell)
            self.assertEqual(solutions(enc), truth, (fb, m))
        return truth

    def test_interval_baseline_matches_truth(self):
        c = curve_for(10)
        inst = alg_instance(c, 10, 0)
        truth = decompositions(inst.E, inst.R, 4, 2)
        enc = encode_alg(inst.E, inst.R, 2, 16, AlgOptions(fb="interval"), ell=4)
        self.assertEqual(solutions(enc), truth)

    def test_m2_all_encodings_power_of_two(self):
        c = curve_for(10)
        nonempty = 0
        for t in range(3):
            inst = alg_instance(c, 10, t)
            truth = self.check(inst.E, inst.R, 2, 8, 3, ("table", "power", "exp-sqmul", "exp-mux"))
            nonempty += bool(truth)
            enc = encode_alg(inst.E, inst.R, 2, 8, AlgOptions(fb="table", table_mode="cover"), ell=3)
            self.assertEqual(solutions(enc), truth)
        # a larger subgroup, cheap variants only
        for t in range(3):
            inst = alg_instance(c, 10, t)
            truth = self.check(inst.E, inst.R, 2, 32, 5, ("table", "exp-mux"))
            nonempty += bool(truth)
        self.assertGreater(nonempty, 0)

    def test_m2_composite_k(self):
        # p = 241, p - 1 = 16 * 3 * 5: subgroups of order 12 (even) and 15 (odd, -1 not in H)
        rng = Rng("test-algfb-composite")
        E, N, G = random_prime_order_curve(8, rng, p=241)
        nonempty = 0
        for k in (12, 15):
            for t in range(2):
                R = E.mul(rng.between(1, N - 1), G)
                if R is None or R[1] == 0:
                    continue
                truth = self.check(E, R, 2, k, None, ("table", "power", "exp-sqmul", "exp-mux"))
                nonempty += bool(truth)
        self.assertGreater(nonempty, 0)

    def test_m3_direct_and_chain(self):
        rng = Rng("test-algfb-m3")
        E, N, G = random_prime_order_curve(8, rng, p=241)
        nonempty = 0
        for t in range(3):
            R = E.mul(rng.between(1, N - 1), G)
            if R is None or R[1] == 0:
                continue
            nonempty += bool(self.check(E, R, 3, 16, None, ("table",), direct=True))
            if t == 0:
                self.check(E, R, 3, 16, None, ("exp-mux",), direct=True)
                self.check(E, R, 3, 8, None, ("table", "exp-mux"), direct=False)
                self.check(E, R, 3, 8, None, ("power", "exp-sqmul"), direct=False)
                self.check(E, R, 3, 8, None, ("power",), direct=True)
            self.check(E, R, 3, 8, None, ("table", "exp-mux", "exp-sqmul"), direct=False)
        self.assertGreater(nonempty, 0)

    def test_unsat_is_proved(self):
        # a target with no decomposition in a small subgroup must come back unsat from every encoding
        c = curve_for(10)
        E = Curve(*c[:3])
        for t in range(8):
            inst = alg_instance(c, 10, t)
            if not fb_decompositions(E, inst.R, subgroup_base(E, 4), 2):
                for fb in ("table", "power", "exp-sqmul", "exp-mux"):
                    enc = encode_alg(E, inst.R, 2, 4, AlgOptions(fb=fb))
                    self.assertEqual(solve(enc, "cadical153").status, "unsat", fb)
                return
        self.fail("no unsat target found")


if __name__ == "__main__":
    unittest.main()
