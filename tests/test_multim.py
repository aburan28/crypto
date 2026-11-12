"""The m-point tree and chain encodings against brute force, on 8-bit primes
(the witnesses make larger fields slow to enumerate exhaustively)."""

import unittest

from pdpsat.instances import instance
from pdpsat.multim import MultiOptions, _tree, encode_multi
from pdpsat.solve import solve
from pdpsat.truth import decompositions


def distinct_truth(inst, ell, m):
    return sorted(x for x in decompositions(inst.E, inst.R, ell, m) if len(set(x)) == m)


class MultiPoint(unittest.TestCase):
    def enumerate_and_compare(self, bits, ell, m, shapes, targets):
        nonempty = 0
        for t in range(targets):
            inst = instance(bits, "random", t)
            truth = distinct_truth(inst, ell, m)
            for shape in shapes:
                res = solve(encode_multi(inst.E, inst.R, ell, m, MultiOptions(shape=shape)), "cadical153",
                            all_solutions=True)
                self.assertEqual(sorted({tuple(sorted(s)) for s in res.solutions}), truth, (m, shape, t))
                self.assertEqual(res.spurious, 0)
            nonempty += bool(truth)
        self.assertGreater(nonempty, 0, "the brute-force answer must be non-trivial")

    def test_m4_both_shapes(self):
        self.enumerate_and_compare(8, 3, 4, ("tree", "chain"), 2)

    def test_m4_many_solutions(self):
        self.enumerate_and_compare(8, 4, 4, ("tree",), 1)

    def test_m5_many_solutions(self):
        self.enumerate_and_compare(8, 4, 5, ("tree",), 1)

    def test_m6_first_solution(self):
        inst = instance(8, "random", 0)
        truth = distinct_truth(inst, 4, 6)
        res = solve(encode_multi(inst.E, inst.R, 4, 6, MultiOptions()), "cadical153")
        self.assertEqual(res.status == "sat", bool(truth))
        if res.xs is not None:
            self.assertIn(tuple(sorted(res.xs)), truth)

    def test_tree_shapes(self):
        self.assertEqual(_tree([0, 1, 2, 3], "tree"), ((0, 1), (2, 3)))
        self.assertEqual(_tree([0, 1, 2, 3], "chain"), (((0, 1), 2), 3))
        self.assertEqual(_tree([0, 1, 2, 3, 4], "tree"), ((0, 1), (2, (3, 4))))


if __name__ == "__main__":
    unittest.main()
