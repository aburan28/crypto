import unittest
from itertools import product

from pdpsat.instances import instance
from pdpsat.msweep import count_solutions
from pdpsat.truth import decompositions


class TestMSweep(unittest.TestCase):
    def test_dp_counts_match_brute_force(self):
        for bits, ell, m in [(8, 4, 4), (8, 4, 5), (10, 5, 4)]:
            for t in range(2):
                inst = instance(bits, "random", t)
                E = inst.E
                signed = 0
                for xs in decompositions(E, inst.R, ell, m):
                    if len(set(xs)) < m:
                        continue
                    Ps = [E.lift_x(x) for x in xs]
                    for sg in product((1, -1), repeat=m):
                        T = None
                        for g, P in zip(sg, Ps):
                            T = E.add(T, P if g == 1 else E.neg(P))
                        signed += T == inst.R
                self.assertEqual(count_solutions(bits, t, ell, [m])["counts"][m]["signed"], signed)


if __name__ == "__main__":
    unittest.main()
