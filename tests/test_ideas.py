"""The three idea modules written in-house: incremental assumptions, cube-and-conquer,
and the automorphism-orbit factor base. Each is checked against brute force or against
the plain solver on the same instances."""

import unittest

from pdpsat.automorphism import encode_orbit, orbit_factor_base, random_j0_curve, random_j1728_curve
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
        E4, N4, G4, m4, lam4 = random_j1728_curve(12, rng)
        self.assertEqual(lam4 * lam4 % N4, N4 - 1)
        P = E4.mul(rng.between(1, N4 - 1), G4)
        self.assertEqual(E4.mul(lam4, P)[0], (-P[0]) % E4.p)

    def test_orbit_encoding_matches_brute_force(self):
        rng = Rng("test/ideas/orbit-enc")
        E, N, G, zeta, lam = random_j0_curve(11, rng)
        ell = 4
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
            res = solve(encode_orbit(E, R, ell, zeta, 3), "cadical153", all_solutions=True)
            self.assertEqual({tuple(sorted(s)) for s in res.solutions}, truth)
            self.assertEqual(res.spurious, 0)


if __name__ == "__main__":
    unittest.main()
