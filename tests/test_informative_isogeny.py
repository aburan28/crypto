import unittest

from pdpsat import informative as I
from pdpsat import informative_isogeny as M
from pdpsat.ecc import random_prime_order_curve
from pdpsat.rng import Rng


def _curve(bits, seed):
    return random_prime_order_curve(bits, Rng(f"informative/{bits}/{seed}"))


class TestIsogeny(unittest.TestCase):
    def test_degrees_match_elkies_criterion(self):
        for seed in (0, 1):
            E, N, _ = _curve(18, seed)
            t = E.p + 1 - N
            found = M.isogenies_for(E)
            for l in M.ISOGENY_PRIMES:
                disc = (t * t - 4 * E.p) % l
                elkies = disc == 0 or pow(disc, (l - 1) // 2, l) == 1
                self.assertEqual(l in found, elkies, (seed, l))

    def test_homomorphism(self):
        rng = Rng("test-isogeny-hom")
        for seed in (0, 1):
            E, N, _ = _curve(18, seed)
            for l, phi in M.isogenies_for(E).items():
                E2 = phi.E2
                for _ in range(30):
                    P, Q = E.random_point(rng), E.random_point(rng)
                    iP, iQ = phi(P), phi(Q)
                    self.assertTrue(E2.contains(iP) and E2.contains(iQ))
                    self.assertEqual(phi(E.add(P, Q)), E2.add(iP, iQ))
                    self.assertEqual(phi(E.neg(P)), E2.neg(iP))
                    self.assertEqual(phi(E.mul(5, P)), E2.mul(5, iP))
                # codomain has the same (prime) order
                self.assertIsNone(E2.mul(N, E2.random_point(rng)))


class TestPadic(unittest.TestCase):
    def test_lift_and_kernel_of_reduction(self):
        E, N, _ = _curve(18, 0)
        p, M2 = E.p, E.p ** 2
        rng = Rng("test-padic")
        for _ in range(20):
            P = E.random_point(rng)
            for xl in (P[0], P[0] + p):
                X, Y = M.hensel_lift(E, P, xl)
                self.assertEqual((Y * Y - X ** 3 - E.a * X - E.b) % M2, 0)
                self.assertEqual(Y % p, P[1])
                R = M.jacobian_mul(N, (X, Y, 1), E.a, M2)
                self.assertIsNotNone(R)
                self.assertEqual(R[2] % p, 0)        # reduces to O mod p
                self.assertNotEqual(R[1] % p, 0)
                # (N-1) P~ reduces to -P mod p (sanity of the Jacobian arithmetic)
                S = M.jacobian_mul(N - 1, (X, Y, 1), E.a, M2)
                zi = pow(S[2], -1, p)
                self.assertEqual((S[0] * zi * zi % p, S[1] * zi ** 3 % p), E.neg(P))
            v = M.smart_value(E, N, P, P[0])
            self.assertTrue(v is None or 0 <= v < p)

    def test_lift_dependent(self):
        E, N, _ = _curve(18, 0)
        rng = Rng("test-padic-dep")
        diffs = 0
        for _ in range(20):
            P = E.random_point(rng)
            diffs += M.smart_value(E, N, P, P[0]) != M.smart_value(E, N, P, P[0] + E.p)
        self.assertGreater(diffs, 15)


class TestFeaturesRun(unittest.TestCase):
    def test_every_feature_runs(self):
        names = [n for n, (fam, fn) in I.FEATURES.items() if fn.__module__ == M.__name__]
        self.assertGreater(len(names), 20)
        ds = I.build(12, 0)
        for n in names:
            vals = [I.FEATURES[n][1](ds, P) for P in ds.points[:200]]
            self.assertEqual(len(vals), 200)
            self.assertTrue(all(v is None or isinstance(v, int) for v in vals), n)


if __name__ == "__main__":
    unittest.main()
