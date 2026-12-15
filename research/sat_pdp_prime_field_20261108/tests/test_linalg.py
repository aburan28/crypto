"""Tests for pdpsat.linalg.solve_mod_prime."""

import unittest

from pdpsat.linalg import solve_mod_prime
from pdpsat.rng import Rng


class SolveModPrimeTests(unittest.TestCase):
    def test_full_rank_planted(self):
        rng = Rng("linalg")
        for n in (2, 101, 2**61 - 1):
            for size in (1, 5, 12):
                x = [rng.below(n) for _ in range(size)]
                while True:
                    rows = [[rng.below(n) for _ in range(size)] for _ in range(size + 3)]
                    rhs = [sum(a * b for a, b in zip(row, x)) % n for row in rows]
                    values, rank = solve_mod_prime(rows, rhs, n)
                    if rank == size:  # tiny n can give a rank-deficient draw; redraw
                        break
                self.assertEqual(values, x)

    def test_rank_deficient(self):
        # x0 + x1 = 5, x2 = 3, 2*(x0 + x1) = 10; x3 unconstrained.
        rows = [[1, 1, 0, 0], [0, 0, 1, 0], [2, 2, 0, 0]]
        values, rank = solve_mod_prime(rows, [5, 3, 10], 101)
        self.assertEqual(rank, 2)
        self.assertEqual(values, [None, None, 3, None])

    def test_partially_determined(self):
        # x0 = 1 is determined; x1 + x3 = 2 leaves x1, x3 free.
        rows = [[1, 0, 0, 0], [0, 1, 0, 1]]
        values, rank = solve_mod_prime(rows, [1, 2], 7)
        self.assertEqual((values, rank), ([1, None, None, None], 2))

    def test_negative_and_large_entries_are_reduced(self):
        values, rank = solve_mod_prime([[-1, 0], [0, 10]], [-4, 30], 7)
        self.assertEqual((values, rank), ([4, 3], 2))

    def test_inputs_not_modified(self):
        rows, rhs = [[1, 2], [3, 4]], [5, 6]
        solve_mod_prime(rows, rhs, 11)
        self.assertEqual((rows, rhs), ([[1, 2], [3, 4]], [5, 6]))

    def test_inconsistent_raises(self):
        with self.assertRaises(ValueError):
            solve_mod_prime([[1, 1], [1, 1]], [1, 2], 5)
        with self.assertRaises(ValueError):
            solve_mod_prime([[0, 0]], [1], 5)

    def test_empty(self):
        self.assertEqual(solve_mod_prime([], [], 5), ([], 0))


if __name__ == "__main__":
    unittest.main()
