"""The three idea modules written in-house: incremental assumptions, cube-and-conquer,
and the automorphism-orbit factor base. Each is checked against brute force or against
the plain solver on the same instances."""

import unittest

from pdpsat.automorphism import decompose_orbit, encode_orbit, orbit_factor_base, random_j0_curve
from pdpsat.encode import Options, encode
from pdpsat.incremental import encode_incremental, solve_sequence
from pdpsat.instances import curve_for, instance
from pdpsat.parallel import solve_parallel
from pdpsat.rng import Rng
from pdpsat.solve import solve
from pdpsat.truth import decompositions


class Incremental(unittest.TestCase):
    def test_assumptions_agree_with_constant_target(self):
        E, N, G = curve_for(12)
        rng = Rng("test/ideas/incremental")
        targets = [E.mul(rng.between(1, N - 1), G) for _ in range(5)]
        enc = encode_incremental(E, 6, Options())
        steps = solve_sequence(enc, targets, "cadical153", incremental=True)
        for R, step in zip(targets, steps):
            truth = decompositions(E, R, 6, 2)
            self.assertEqual(step.status == "sat", bool(truth))
            if step.xs is not None:
                self.assertIn(tuple(sorted(step.xs)), truth)


class Cubes(unittest.TestCase):
    def test_cubes_agree_with_single_solver(self):
        for t in (0, 1, 2):
            inst = instance(12, "random", t)
            enc = encode(inst.E, inst.R, 6, 2, Options())
            single = solve(enc, "cadical153")
            par = solve_parallel(enc, k=2, workers=2, solver="cadical153")
            self.assertEqual(par.status, single.status)
            if par.xs is not None:
                self.assertIn(tuple(sorted(par.xs)), decompositions(inst.E, inst.R, 6, 2))


class Orbit(unittest.TestCase):
    def test_eigenvalues(self):
        rng = Rng("test/ideas/orbit")
        E, N, G, zeta, lam = random_j0_curve(12, rng)
        self.assertEqual((lam * lam + lam + 1) % N, 0)
        self.assertEqual(pow(zeta, 3, E.p), 1)
        P = E.mul(rng.between(1, N - 1), G)
        self.assertEqual(E.mul(lam, P), (zeta * P[0] % E.p, P[1]))

    def test_canonical_orbit_decomposition_matches_brute_force(self):
        rng = Rng("test/ideas/orbit-enc")
        E, N, G, zeta, lam = random_j0_curve(11, rng)
        ell, p = 4, E.p
        table = orbit_factor_base(E, ell, zeta, 3)
        for _ in range(3):
            R = E.mul(rng.between(1, N - 1), G)
            truth = set()
            for x1 in table:
                P1 = E.lift_x(x1)
                for s in (1, -1):
                    T = E.sub(R, P1 if s == 1 else E.neg(P1))
                    if T is not None and T[0] in table:
                        truth.add(tuple(sorted((x1, T[0]))))
            res = decompose_orbit(E, R, ell, zeta, 3, "cadical153", all_solutions=True)
            found = {tuple(sorted(pow(zeta, k, p) * u % p for _, u, k in terms)) for terms in res["solutions"]}
            self.assertEqual(found, truth)
            self.assertEqual(res["status"] == "sat", bool(truth))
            # every reported term list really sums to R, with psi^k = multiplication by lambda^k
            for terms in res["solutions"]:
                total = None
                for sgn, u, k in terms:
                    P = E.mul(pow(lam, k, N), E.lift_x(u))
                    total = E.add(total, P if sgn == 1 else E.neg(P))
                self.assertEqual(total, R)

    def test_in_formula_orbit_encoding_is_sound(self):
        """The multiplexer encoding is kept as the measured negative result; one tiny case."""
        rng = Rng("test/ideas/orbit-naive")
        E, N, G, zeta, lam = random_j0_curve(10, rng)
        R = E.mul(rng.between(1, N - 1), G)
        res = solve(encode_orbit(E, R, 3, zeta, 3), "cadical153")
        canon = decompose_orbit(E, R, 3, zeta, 3, "cadical153")
        self.assertEqual(res.status, canon["status"])


if __name__ == "__main__":
    unittest.main()
