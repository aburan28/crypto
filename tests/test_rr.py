"""Riemann-Roch / Abel decomposition (pdpsat/rr.py)."""

import random
import unittest

from pdpsat.ecc import Curve, factor_base, random_prime, random_prime_order_curve
from pdpsat.rng import Rng
from pdpsat.rr import (brute_signed, eval_f, mon_values, norm_bilinear, poly_roots_bruteforce, rr_basis,
                       rr_decomposer)
from pdpsat.truth import decompositions


def rank_mod(rows, p):
    rows = [r[:] for r in rows]
    rank, col, ncols = 0, 0, len(rows[0])
    while rank < len(rows) and col < ncols:
        piv = next((i for i in range(rank, len(rows)) if rows[i][col] % p), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [v * inv % p for v in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                c = rows[i][col]
                rows[i] = [(a - c * b) % p for a, b in zip(rows[i], rows[rank])]
        rank += 1
        col += 1
    return rank


class TestRiemannRoch(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.E, cls.N, cls.G = random_prime_order_curve(10, Rng("test-rr/10"))

    def test_dimension(self):
        E = self.E
        pts = [E.mul(i, self.G) for i in range(1, 40)]
        for n in range(2, 9):
            B = rr_basis(n)
            self.assertEqual(len(B), n)
            self.assertTrue(all(2 * i + 3 * e <= n for i, e in B))
            self.assertEqual(rank_mod([mon_values(E, B, P) for P in pts], E.p), n)

    def test_zeros_sum_to_zero(self):
        E, p = self.E, self.E.p
        rnd = random.Random(1)
        checked = 0
        for n in (3, 4, 5, 6, 7):
            B = rr_basis(n)
            tries = 0
            while tries < 200:
                tries += 1
                f = [rnd.randrange(p) for _ in B]
                roots = poly_roots_bruteforce(norm_bilinear(E, B, f, f, n), p)
                if len(roots) != n:
                    continue  # want n distinct finite zeros
                zeros = []
                for x in roots:
                    P = E.lift_x(x)
                    if P is None:
                        break
                    z = [Q for Q in (P, E.neg(P)) if eval_f(E, B, f, Q) == 0]
                    if len(z) != 1:
                        break
                    zeros.append(z[0])
                if len(zeros) != n:
                    continue
                S = None
                for Z in zeros:
                    S = E.add(S, Z)
                self.assertIsNone(S, f"zeros of f in L({n} O) do not sum to O")
                checked += 1
                if checked >= 3 * (n - 2):
                    break
        self.assertGreater(checked, 5)

    def _agree(self, E, N, G, ell, m, modes, targets, seed):
        fb = factor_base(E, ell)
        rng = Rng(seed)
        nonempty = 0
        for _ in range(targets):
            R = E.mul(rng.between(1, N - 1), G)
            bf = brute_signed(E, fb, R, m)
            truth = {xs for xs in decompositions(E, R, ell, m) if len(set(xs)) == m}
            self.assertEqual(truth, {tuple(fb[j][0] for j, _ in d) for d in bf})
            nonempty += bool(bf)
            for mode in modes:
                got = rr_decomposer(E, fb, m, mode=mode, find_all=True)(R)
                self.assertEqual(got, bf, f"m={m} mode={mode} R={R}")
                first = rr_decomposer(E, fb, m, mode=mode)(R)
                self.assertEqual(first is None, not bf)
        self.assertGreater(nonempty, 0)

    def test_agrees_with_brute_force_m2(self):
        self._agree(self.E, self.N, self.G, 7, 2, ("enum", "tscan"), 40, "t-m2")

    def test_agrees_with_brute_force_m3(self):
        self._agree(self.E, self.N, self.G, 5, 3, ("enum", "tscan"), 30, "t-m3")

    def test_agrees_with_brute_force_m4_m5(self):
        self._agree(self.E, self.N, self.G, 4, 4, ("enum", "tscan"), 20, "t-m4")
        self._agree(self.E, self.N, self.G, 4, 5, ("enum",), 10, "t-m5")

    def test_agrees_12_bits(self):
        E, N, G = random_prime_order_curve(12, Rng("test-rr/12"))
        self._agree(E, N, G, 6, 2, ("enum",), 30, "t12-m2")
        self._agree(E, N, G, 5, 3, ("enum",), 15, "t12-m3")

    def test_lattice_positive_control(self):
        """Where U^4 V^4 = 2^(12 ell + 4) < p the linearisation lattice finds planted completions."""
        rng = Rng("test-rr/lattice")
        p = random_prime(64, rng)
        E = Curve(p, rng.between(1, p - 1), rng.between(1, p - 1))
        fb = factor_base(E, 4)
        found = 0
        for _ in range(5):
            js = rng.between(0, len(fb) - 1), rng.between(0, len(fb) - 1)
            if js[0] == js[1]:
                continue
            dec = tuple(sorted((j, 1) for j in js))
            R = E.add(fb[js[0]], fb[js[1]])
            got = rr_decomposer(E, fb, 2, mode="lattice", find_all=True)(R)
            self.assertLessEqual(got, rr_decomposer(E, fb, 2, mode="enum", find_all=True)(R))
            found += dec in got
        self.assertGreater(found, 0)


if __name__ == "__main__":
    unittest.main()
