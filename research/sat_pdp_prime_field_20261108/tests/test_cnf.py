"""Exhaustive checks of the arithmetic gadgets on small widths.

Each gadget is built once over free variables and then the solver is asked,
for every input assignment, what the output is; the answer must match Python's
integers. Exhaustive at 3-5 bits is enough to exercise every carry path, and
the same gadgets are then used unchanged at 20-60 bits.
"""

import itertools
import unittest

from pysat.solvers import Solver

from pdpsat.cnf import CNF, lit_true, value_of


def solve_with(cnf: CNF, assumptions):
    with Solver(name="cadical153", bootstrap_with=cnf.clauses) as s:
        ok = s.solve(assumptions=assumptions)
        return (set(l for l in s.get_model() if l > 0) if ok else None)


def assume(bits, value):
    return [b if value >> i & 1 else -b for i, b in enumerate(bits)]


class Gadgets(unittest.TestCase):
    def test_add_mul_square_exhaustive(self):
        cnf = CNF()
        a, b = cnf.vars(3), cnf.vars(4)
        s, m, sq = cnf.add(a, b), cnf.mul(a, b), cnf.square(b)
        self.assertEqual(len(m), 7)
        for x, y in itertools.product(range(8), range(16)):
            model = solve_with(cnf, assume(a, x) + assume(b, y))
            self.assertIsNotNone(model)
            self.assertEqual(value_of(s, model), x + y)
            self.assertEqual(value_of(m, model), x * y)
            self.assertEqual(value_of(sq, model), y * y)

    def test_mul_const_and_sum_rows(self):
        cnf = CNF()
        a = cnf.vars(4)
        c37 = cnf.mul_const(a, 37)
        c0 = cnf.mul_const(a, 0)
        tot = cnf.sum_rows([(0, a), (2, a), (1, cnf.const(5)), (0, cnf.const(7))])
        for x in range(16):
            model = solve_with(cnf, assume(a, x))
            self.assertEqual(value_of(c37, model), 37 * x)
            self.assertEqual(value_of(c0, model), 0)
            self.assertEqual(value_of(tot, model), x + 4 * x + 10 + 7)

    def test_less_than(self):
        cnf = CNF()
        a, b = cnf.vars(3), cnf.vars(4)
        lt = cnf.less_than(a, b)
        lt_c = cnf.less_than(b, cnf.const(11))
        for x, y in itertools.product(range(8), range(16)):
            model = solve_with(cnf, assume(a, x) + assume(b, y))
            self.assertEqual(lit_true(lt, model), x < y)
            self.assertEqual(lit_true(lt_c, model), y < 11)

    def test_reduce_is_sound_and_complete(self):
        p = 13
        cnf = CNF()
        x = cnf.vars(7)  # 0..127
        r = cnf.reduce(x, p)
        for v in range(128):
            model = solve_with(cnf, assume(x, v))
            self.assertIsNotNone(model, f"no quotient/remainder witness for {v}")
            self.assertEqual(value_of(r, model), v % p)
        # The remainder is forced: a wrong value must be unsatisfiable.
        for v in (0, 12, 13, 100, 127):
            self.assertIsNone(solve_with(cnf, assume(x, v) + assume(r, (v + 1) % p)))

    def test_assert_zero_mod(self):
        p = 11
        cnf = CNF()
        a = cnf.vars(5)
        cnf.assert_zero_mod([(0, cnf.mul_const(a, 3)), (0, cnf.const(7))], p)
        sols = {v for v in range(32) if solve_with(cnf, assume(a, v)) is not None}
        self.assertEqual(sols, {v for v in range(32) if (3 * v + 7) % p == 0})

    def test_exclude(self):
        cnf = CNF()
        a = cnf.vars(3)
        for v in (0, 3, 5):
            cnf.exclude(a, v)
        sols = {v for v in range(8) if solve_with(cnf, assume(a, v)) is not None}
        self.assertEqual(sols, {1, 2, 4, 6, 7})

    def test_constant_folding_builds_no_gates(self):
        cnf = CNF()
        before = cnf.gates
        a = cnf.const(45, 6)
        b = cnf.const(19, 5)
        self.assertEqual(value_of(cnf.mul(a, b), set()), 45 * 19)
        self.assertEqual(value_of(cnf.add(a, b), set()), 64)
        self.assertEqual(cnf.gates, before)


if __name__ == "__main__":
    unittest.main()


class SumRowsFuzz(unittest.TestCase):
    def test_many_rows_with_constants_and_negated_literals(self):
        """Column compression over rows that share literals, carry constants,
        and feed negated literals (carries produced as ORs) into full adders."""
        import random

        random.seed(1)
        for _ in range(150):
            cnf = CNF()
            widths = [random.randint(1, 5) for _ in range(random.randint(2, 7))]
            vecs = [cnf.vars(w) for w in widths]
            rows = [(random.randint(0, 3), v) for v in vecs]
            rows.append((random.randint(0, 2), vecs[0]))
            rows.append((0, cnf.const(random.randint(0, 31))))
            rows.append((1, [-l for l in vecs[-1]]))  # a row of negated literals
            tot = cnf.sum_rows(rows)
            vals = [random.getrandbits(w) for w in widths]
            model = solve_with(cnf, [l for vec, v in zip(vecs, vals) for l in assume(vec, v)])
            want = sum(value_of(vec, model) << sh for sh, vec in rows)
            self.assertEqual(value_of(tot, model), want)


class Reductions(unittest.TestCase):
    def check_mode(self, p, width, mode):
        cnf = CNF()
        x = cnf.vars(width)
        r = cnf.reduce(x, p, mode)
        self.assertEqual(len(r), p.bit_length())
        for v in range(1 << width):
            model = solve_with(cnf, assume(x, v))
            self.assertIsNotNone(model, f"{mode}: no model for {v}")
            self.assertEqual(value_of(r, model), v % p, f"{mode}: {v} mod {p}")
        return cnf

    def test_restoring_matches_witness(self):
        for p in (13, 29, 61):
            for width in (p.bit_length(), p.bit_length() + 1, 9):
                self.check_mode(p, width, "witness")
                self.check_mode(p, width, "restoring")

    def test_fold_for_pseudo_mersenne(self):
        for p in (61, 29, 509, 251):  # 2^6-3, 2^5-3, 2^9-3, 2^8-5
            for width in (p.bit_length() + 1, 11):
                self.check_mode(p, width, "fold")

    def test_assert_zero_mod_all_modes(self):
        p = 61
        for mode in ("witness", "restoring", "fold"):
            cnf = CNF()
            a = cnf.vars(6)
            cnf.assert_zero_mod([(0, cnf.mul_const(a, 7)), (0, cnf.const(19))], p, mode)
            sols = {v for v in range(64) if solve_with(cnf, assume(a, v)) is not None}
            self.assertEqual(sols, {v for v in range(64) if (7 * v + 19) % p == 0}, mode)
