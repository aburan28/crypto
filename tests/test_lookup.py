"""The witness-free lookup encoding: formulas against the group law, CNF against brute force."""

import unittest

from pdpsat.instances import instance
from pdpsat.lookup import IntArith, complete_add, encode_lookup, tree_sum
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions


class Lookup(unittest.TestCase):
    def test_complete_addition_matches_group_law(self):
        for bits in (8, 12, 16):
            inst = instance(bits, "random", 0)
            E, p = inst.E, inst.E.p
            A, rng, b3 = IntArith(p), Rng("test/lookup"), 3 * inst.E.b % p
            proj = lambda P: (P[0], P[1], 1)
            aff = lambda Q: None if Q[2] == 0 else (Q[0] * pow(Q[2], -1, p) % p, Q[1] * pow(Q[2], -1, p) % p)
            for _ in range(30):
                P = E.mul(rng.between(1, inst.N - 1), inst.G)
                Q = E.mul(rng.between(1, inst.N - 1), inst.G)
                self.assertEqual(aff(complete_add(A, proj(P), proj(Q), E.a, b3)), E.add(P, Q))
                self.assertEqual(aff(complete_add(A, proj(P), proj(P), E.a, b3)), E.add(P, P))
                self.assertIsNone(aff(complete_add(A, proj(P), proj(E.neg(P)), E.a, b3)))
                pts = [E.mul(rng.between(1, inst.N - 1), inst.G) for _ in range(5)]
                total = None
                for X in pts:
                    total = E.add(total, X)
                self.assertEqual(aff(tree_sum(A, [proj(X) for X in pts], E.a, b3)), total)

    def test_cnf_enumerates_exactly_the_decompositions(self):
        for ell, m in ((4, 4), (3, 4)):
            for t in range(2):
                inst = instance(8, "random", t)
                truth = sorted(x for x in decompositions(inst.E, inst.R, ell, m) if len(set(x)) == m)
                try:
                    enc = encode_lookup(inst.E, inst.R, ell, m)
                except ValueError:
                    self.assertEqual(truth, [])
                    continue
                res = solve(enc, "cadical153", all_solutions=True)
                self.assertEqual(sorted({tuple(sorted(s)) for s in res.solutions}), truth)
                self.assertEqual(res.spurious, 0)


if __name__ == "__main__":
    unittest.main()
