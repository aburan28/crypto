"""The (e1, d) encoding, the trie table and the CP-SAT model against brute force,
plus `compare`, a side-by-side measurement of all of them."""

import sys
import time
import unittest

from pdpsat.cpsat import solve_cpsat
from pdpsat.ecc import random_prime_order_curve
from pdpsat.encode import Options, encode
from pdpsat.instances import instance
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions
from pdpsat.variants import add_trie_table, encode_ed


def targets12(n: int = 4):
    rng = Rng("test/variants/12")
    E, N, G = random_prime_order_curve(12, rng)
    return E, [E.mul(rng.between(1, N - 1), G) for _ in range(n)]


class Variants(unittest.TestCase):
    ell = 6

    def setUp(self):
        self.E, self.targets = targets12()

    def solutions(self, enc):
        res = solve(enc, "cadical153", all_solutions=True)
        return res, sorted({tuple(sorted(s)) for s in res.solutions})

    def test_ed_matches_brute_force(self):
        seen = False
        for R in self.targets:
            truth = decompositions(self.E, R, self.ell, 2)
            seen |= bool(truth)
            res, sols = self.solutions(encode_ed(self.E, R, self.ell))
            self.assertEqual(res.status == "sat", bool(truth))
            self.assertEqual(sols, truth)
            self.assertEqual(len(res.solutions), len(sols))  # no swap duplicates
            self.assertEqual(res.spurious, 0)
        self.assertTrue(seen)

    def test_trie_keeps_solutions(self):
        for R in self.targets:
            truth = decompositions(self.E, R, self.ell, 2)
            enc = encode(self.E, R, self.ell, 2)
            self.assertGreater(add_trie_table(enc, self.E), 0)
            res, sols = self.solutions(enc)
            self.assertEqual(sols, truth)

    def test_cpsat_matches_brute_force(self):
        for R in self.targets:
            truth = decompositions(self.E, R, self.ell, 2)
            out = solve_cpsat(self.E, R, self.ell, time_limit=60)
            self.assertEqual(out["status"], "sat" if truth else "unsat")
            if truth:
                self.assertIn(out["xs"], truth)


def compare(bits: int, ell: int, targets) -> None:
    """Print per target: truth, then conflicts / seconds for the five variants."""
    names = ["base", "ed", "trie", "table", "cpsat"]
    print(f"== {bits} bits, ell = {ell}; each cell: status conflicts/seconds")
    print("target truth " + " ".join(f"{n:>22}" for n in names))
    for t in targets:
        inst = instance(bits, "random", t)
        E, R = inst.E, inst.R
        truth = "sat" if decompositions(E, R, ell, 2) else "unsat"
        cells = []
        base_enc = encode(E, R, ell, 2)
        trie_enc = encode(E, R, ell, 2)
        ntrie = add_trie_table(trie_enc, E)
        for enc in (base_enc, encode_ed(E, R, ell), trie_enc, encode(E, R, ell, 2, Options(table=True))):
            r = solve(enc, "cadical153")
            cells.append(f"{r.status} {r.conflicts}/{r.solve_time:.2f}")
        c = solve_cpsat(E, R, ell, time_limit=600)
        cells.append(f"{c['status']} {c['conflicts']}/{c['wall_time']:.2f}(br {c['branches']})")
        print(f"{t:>6} {truth:>5} " + " ".join(f"{x:>22}" for x in cells) + f"  [trie clauses {ntrie}]", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "compare":
        for b in map(int, sys.argv[2:] or ["14"]):
            compare(b, b // 2, range(6))
    else:
        unittest.main()
