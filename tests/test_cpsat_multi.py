import unittest

from pdpsat.cpsat_multi import solve_cpsat_multi
from pdpsat.instances import instance
from pdpsat.truth import decompositions


def brute(E, R, ell, m):
    return "sat" if any(len(set(d)) == m for d in decompositions(E, R, ell, m)) else "unsat"


class CpsatMultiTest(unittest.TestCase):
    def check(self, bits, ell, m, shape, targets):
        for t in range(targets):
            inst = instance(bits, "random", t)
            r = solve_cpsat_multi(inst.E, inst.R, ell, m, shape, time_limit=30)
            self.assertEqual(r["status"], brute(inst.E, inst.R, ell, m), (bits, ell, m, shape, t))

    def test_agree(self):
        # (m, ell, bits, targets); m = 3 is slow beyond 10 bits, so one target at 11 bits (a SAT case)
        plan = [(2, 5, b, 4) for b in (10, 11, 12)] + [(3, 4, 10, 4), (3, 4, 11, 1)] + \
               [(4, 3, b, 4) for b in (10, 11, 12)]
        for m, ell, bits, targets in plan:
            for shape in ("tree", "chain"):
                with self.subTest(m=m, shape=shape, bits=bits):
                    self.check(bits, ell, m, shape, targets)

    def test_m5(self):
        for shape in ("tree", "chain"):
            self.check(12, 3, 5, shape, 2)

    def test_nonstrict_and_notable(self):
        inst = instance(10, "random", 0)
        r = solve_cpsat_multi(inst.E, inst.R, 5, 2, table=False, strict=False, time_limit=30)
        self.assertIn(r["status"], ("sat", "unsat", "spurious"))


if __name__ == "__main__":
    unittest.main()
