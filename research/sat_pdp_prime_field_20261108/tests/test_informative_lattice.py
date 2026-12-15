"""Tests for pdpsat.informative_lattice: exact LLL and the linearization lattice."""

import random
import unittest
from fractions import Fraction

from pdpsat import informative_lattice as L
from pdpsat.ecc import Curve, factor_base, random_prime_order_curve
from pdpsat.rng import Rng


def det(M):
    M = [[Fraction(x) for x in r] for r in M]
    n, d = len(M), Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c]), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def gram_schmidt(B):
    Bs, mu = [], [[Fraction(0)] * len(B) for _ in B]
    for i, b in enumerate(B):
        v = [Fraction(x) for x in b]
        for j in range(i):
            mu[i][j] = sum(Fraction(x) * y for x, y in zip(b, Bs[j])) / sum(y * y for y in Bs[j])
            v = [x - mu[i][j] * y for x, y in zip(v, Bs[j])]
        Bs.append(v)
    return Bs, mu


def solve_int(B, v):
    """Coordinates of v in the row basis B, as Fractions."""
    n = len(B)
    M = [[Fraction(B[r][c]) for r in range(n)] + [Fraction(v[c])] for c in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c])
        M[c], M[piv] = M[piv], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[r][n] for r in range(n)]


class TestLLL(unittest.TestCase):
    def check_reduced(self, B, R, delta=Fraction(99, 100)):
        self.assertEqual(abs(det(B)), abs(det(R)))
        # same lattice: every reduced vector has integer coordinates in B and vice versa
        for v in R:
            self.assertTrue(all(c.denominator == 1 for c in solve_int(B, v)))
        for v in B:
            self.assertTrue(all(c.denominator == 1 for c in solve_int(R, v)))
        Bs, mu = gram_schmidt(R)
        n2 = [sum(x * x for x in v) for v in Bs]
        for i in range(len(R)):
            for j in range(i):
                self.assertLessEqual(abs(mu[i][j]), Fraction(1, 2))
        for k in range(1, len(R)):
            self.assertGreaterEqual(n2[k], (delta - mu[k][k - 1] ** 2) * n2[k - 1])

    def test_random_bases(self):
        rnd = random.Random(1)
        for n in (2, 3, 5, 8):
            for _ in range(5):
                while True:
                    B = [[rnd.randrange(-10 ** 6, 10 ** 6) for _ in range(n)] for _ in range(n)]
                    if det(B):
                        break
                self.check_reduced(B, L.lll(B))

    def test_knapsack_and_feature_lattices(self):
        p, a, b = 182009, 83917, 35220
        x0 = 123457
        rows, W = L.lin_basis(x0, a, b, p, 9)
        B = [[r[j] * W[j] for j in range(6)] for r in rows]
        self.check_reduced(B, L.lll(B))
        rows, monos = L.hg_basis(x0, a, b, p, 9, 3)
        X1, X2 = L.bounds(9)
        S = [X1 ** i * X2 ** j for i, j in monos]
        B = [[r[k] * S[k] for k in range(len(S))] for r in rows]
        self.check_reduced(B, L.lll(B))

    def test_gauss(self):
        p, x = 182009, 98765
        u, v = L.gauss_reduce((p, 0), (x, 1))
        self.assertEqual(abs(u[0] * v[1] - u[1] * v[0]), p)
        self.assertEqual((u[0] - u[1] * x) % p, 0)
        nu = u[0] ** 2 + u[1] ** 2
        self.assertTrue(all(c * c + d * d >= nu for c in range(-300, 301) for d in range(-300, 301)
                            if (c - d * x) % p == 0 and (c, d) != (0, 0)))


class TestLinearization(unittest.TestCase):
    def test_planted_root_vector_in_lattice(self):
        ell = 6
        E, N, G = random_prime_order_curve(14, Rng("test/informative_lattice"))
        fb = factor_base(E, ell)
        rnd = random.Random(3)
        for _ in range(10):
            P, Q = rnd.sample(fb, 2)
            R = E.add(P, E.neg(Q) if rnd.random() < 0.5 else Q)
            x0 = R[0]
            e1, e2 = P[0] + Q[0], P[0] * Q[0]
            rows, W = L.lin_basis(x0, E.a, E.b, E.p, ell)
            m = [e1 ** i * e2 ** j for i, j in L.MONO6]
            coords = solve_int(rows, m)
            self.assertTrue(all(c.denominator == 1 for c in coords))
            self.assertTrue(L.consistent_root(m, ell))
            # the scaled root vector also lies in the reduced lattice
            red = L.lll([[r[j] * W[j] for j in range(6)] for r in rows])
            coords = solve_int(red, [m[j] * W[j] for j in range(6)])
            self.assertTrue(all(c.denominator == 1 for c in coords))


if __name__ == "__main__":
    unittest.main()
