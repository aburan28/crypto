import unittest

from pdpsat.ecc import factor_base
from pdpsat.instances import instance
from pdpsat.msweep import count_solutions
from pdpsat.propagator import py_enum, py_mitm, signed_count, solve_prop
from pdpsat.truth import decompositions


def truth_sets(inst, ell, m):
    return [x for x in decompositions(inst.E, inst.R, ell, m) if len(set(x)) == m]


class TestPropagator(unittest.TestCase):
    CASES = [(8, 4, 2), (8, 4, 3), (8, 4, 4), (10, 5, 2), (10, 5, 3), (10, 5, 4), (9, 4, 3), (9, 5, 4), (10, 6, 4), (8, 5, 4)]

    def check_all(self, mode, kfun):
        for bits, ell, m in self.CASES:
            for t in range(3):
                inst = instance(bits, "random", t)
                k = kfun(m)
                if mode == "mitm" and not 1 <= k < m:
                    continue
                with self.subTest(bits=bits, ell=ell, m=m, t=t, mode=mode, k=k):
                    r = solve_prop(inst.E, inst.R, ell, m, mode, k, all_solutions=True)
                    S = count_solutions(bits, t, ell, [m])["counts"][m]["signed"]
                    signed = {(tuple(a), tuple(b)) for a, b in r["signed"]}
                    self.assertEqual(r["spurious"], 0)
                    self.assertEqual(len(r["signed"]), len(signed))  # no model found twice
                    self.assertEqual(len(signed), S)  # every signed decomposition, exactly once
                    self.assertEqual(sorted(set(map(tuple, r["solutions"]))), truth_sets(inst, ell, m))
                    E = inst.E
                    for xs, ss in signed:  # every model is a decomposition of R by point arithmetic
                        T = None
                        for x, s in zip(xs, ss):
                            P = E.lift_x(x)
                            T = E.add(T, P if s == 1 else E.neg(P))
                        self.assertEqual(T, inst.R)

    def test_enumeration_propagator(self):
        self.check_all("enum", lambda m: None)

    def test_mitm_floor(self):
        self.check_all("mitm", lambda m: m // 2)

    def test_mitm_ceil(self):
        self.check_all("mitm", lambda m: (m + 1) // 2)

    def test_decision_and_baselines_agree(self):
        for bits, ell, m in [(10, 4, 3), (10, 4, 4), (12, 4, 3), (12, 5, 4)]:
            for t in range(3):
                inst = instance(bits, "random", t)
                expect = "sat" if truth_sets(inst, ell, m) else "unsat"
                fb = factor_base(inst.E, ell)
                for mode in ("enum", "mitm"):
                    r = solve_prop(inst.E, inst.R, ell, m, mode)
                    self.assertEqual(r["status"], expect)
                    if expect == "sat":
                        self.assertIn(tuple(r["solutions"][0]), truth_sets(inst, ell, m))
                self.assertEqual(py_enum(inst.E, inst.R, fb, m)["status"], expect)
                self.assertEqual(py_mitm(inst.E, inst.R, fb, m, m // 2)["status"], expect)

    def test_numpy_counts(self):
        for bits, ell, m in [(10, 5, 4), (10, 5, 5), (12, 5, 3)]:
            inst = instance(bits, "random", 1)
            self.assertEqual(signed_count(inst, ell, m), count_solutions(bits, 1, ell, [m])["counts"][m]["signed"])

    def test_deadline(self):
        inst = instance(16, "random", 0)
        r = solve_prop(inst.E, inst.R, 6, 6, "enum", timeout=1e-9)
        self.assertEqual(r["status"], "timeout")


if __name__ == "__main__":
    unittest.main()
