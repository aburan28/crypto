"""Twisted Edwards curves with rational 4-torsion: group law, Weierstrass model,
the y-coordinate summation polynomials and their invariant forms, and every
SAT encoding of pdpsat.edwards against brute force."""

import unittest

from pdpsat import edwards as E
from pdpsat.ecc import curve_order, is_prime
from pdpsat.elimination import elementary_values, p_eval
from pdpsat.rng import Rng


def _norm(table):
    return sorted((tuple(sorted(c.items())), e) for c, e in table)


class Curves(unittest.TestCase):
    def test_instances_have_cofactor_four_and_cyclic_group(self):
        for bits in (12, 14, 16):
            ed, N, G = E.edwards_curve_for(bits)
            self.assertEqual(ed.p.bit_length(), bits)
            self.assertEqual(curve_order(ed.W, Rng("test/order")), 4 * N)
            self.assertTrue(is_prime(N))
            T4, T2 = (1, 0), (0, ed.p - 1)
            self.assertEqual(ed.mul(2, T4), T2)
            self.assertEqual(ed.mul(2, T2), ed.O)
            self.assertEqual(ed.mul(N, G), ed.O)
            self.assertNotEqual(G, ed.O)
            inst = E.instance(bits, 0)
            self.assertEqual(ed.mul(N, inst.R), ed.O)
            self.assertEqual(inst.R, ed.mul(inst.k, G))

    def test_group_law_matches_weierstrass(self):
        ed, N, G = E.edwards_curve_for(14)
        rng = Rng("test/edwards/law")
        T2, T4 = (0, ed.p - 1), (1, 0)
        pts = [ed.O, T2, T4, ed.neg(T4)]
        while len(pts) < 30:
            P = ed.lift_y(rng.below(ed.p))
            if P is not None:
                pts.append(P)
        for i, P in enumerate(pts):
            self.assertTrue(ed.contains(P))
            self.assertTrue(ed.W.contains(ed.to_weierstrass(P)))
            self.assertEqual(ed.from_weierstrass(ed.to_weierstrass(P)), P)
            for Q in pts[i:]:
                self.assertEqual(ed.to_weierstrass(ed.add(P, Q)), ed.W.add(ed.to_weierstrass(P), ed.to_weierstrass(Q)))
            self.assertEqual(ed.add(P, T2), ((-P[0]) % ed.p, (-P[1]) % ed.p))  # y -> -y
            self.assertEqual(ed.add(P, T4), (P[1], (-P[0]) % ed.p))
        self.assertEqual(ed.to_weierstrass(ed.mul(1234, G)), ed.W.mul(1234, ed.to_weierstrass(G)))


class SummationPolynomials(unittest.TestCase):
    def test_tables_match_sympy_derivation(self):
        try:
            import sympy  # noqa: F401
        except ImportError:  # pragma: no cover
            self.skipTest("sympy not installed")
        tabs = E.derive_s3()
        for name, table in (("plain", E.S3_PLAIN), ("symmetric", E.S3_SYMMETRIC), ("invariant", E.S3_INVARIANT),
                            ("inv_z", E.S3_INV_Z), ("inv_t2", E.S3_INV_T2)):
            self.assertEqual(_norm(tabs[name]), _norm(table), name)

    def test_s3_on_points_and_torsion_translates(self):
        ed, _, _ = E.edwards_curve_for(16)
        p, d = ed.p, ed.d
        rng = Rng("test/edwards/s3")
        T2 = (0, p - 1)
        hits = 0
        for _ in range(60):
            P, Q = ed.lift_y(rng.below(p)), ed.lift_y(rng.below(p))
            if P is None or Q is None:
                continue
            for P1, P2 in ((P, Q), (ed.add(P, T2), ed.add(Q, T2)), (ed.add(P, T2), Q)):
                S = ed.add(P1, ed.neg(P2) if rng.below(2) else P2)
                y1, y2, y3 = P1[1], P2[1], S[1]
                w1, w2, w3 = y1 * y1 % p, y2 * y2 % p, y3 * y3 % p
                self.assertEqual(E.s3(p, d, y1, y2, y3), 0)
                self.assertEqual(E.evaluate_table(E.S3_PLAIN, (y1, y2, y3), d, p), 0)
                self.assertEqual(E.evaluate_table(E.S3_SYMMETRIC, ((y1 + y2) % p, y1 * y2 % p, y3), d, p), 0)
                e = elementary_values((w1, w2, w3), p)
                self.assertEqual(E.evaluate_table(E.S3_INVARIANT, e + (y1 * y2 * y3 % p,), d, p), 0)
                self.assertEqual(E.evaluate_table(E.S3_INV_Z, ((w1 + w2) % p, y1 * y2 % p, y3), d, p), 0)
                # even sign changes leave S3 invariant (translation of two points by T2)
                self.assertEqual(E.s3(p, d, -y1 % p, y2, -y3 % p), 0)
                # the z-free form vanishes for the target and its T2 translate
                for yr in (y3, -y3 % p):
                    self.assertEqual(E.evaluate_table(E.S3_INV_T2, ((w1 + w2) % p, w1 * w2 % p, yr * yr % p), d, p), 0)
                hits += 1
            # a non-solution: one point translated by T2 changes the sum by T2
            S = ed.add(P, Q)
            if S[1] != 0:
                self.assertNotEqual(E.s3(p, d, P[1], (-Q[1]) % p, S[1]), 0)
        self.assertGreater(hits, 30)

    def test_s4_tables(self):
        ed, _, _ = E.edwards_curve_for(12)
        p, d = ed.p, ed.d
        rng = Rng("test/edwards/s4")
        T2 = (0, p - 1)

        def pt():
            while True:
                P = ed.lift_y(rng.below(p))
                if P:
                    return P

        for _ in range(8):
            P1, P2, P3 = pt(), pt(), pt()
            R = ed.add(ed.add(P1, ed.neg(P2)), P3)
            P1, P3 = ed.add(P1, T2), ed.add(P3, T2)  # same sum
            ys = (P1[1], P2[1], P3[1])
            tabs = E.s4_tables(p, d, R[1])
            plain = E.s4_plain(p, d, R[1])
            self.assertEqual(p_eval(plain, ys, p), 0)
            self.assertLessEqual(len(plain), 35)
            self.assertEqual(max(max(k) for k in plain), 4)
            ws = tuple(y * y % p for y in ys)
            s = elementary_values(ws, p)
            z = ys[0] * ys[1] * ys[2] % p
            self.assertEqual(E.evaluate_table(tabs["edy"], elementary_values(ys, p), d, p), 0)
            self.assertEqual(E.evaluate_table(tabs["invy"], s + (z,), d, p), 0)
            self.assertEqual(E.evaluate_table(tabs["invw"], s, d, p), 0)
            self.assertEqual(E.evaluate_table(E.s4_tables(p, d, -R[1] % p)["invw"], s, d, p), 0)
            self.assertLessEqual(len(tabs["invy"]), 14)


class Encodings(unittest.TestCase):
    def check(self, bits, m, ell, variants, targets):
        seen = 0
        for t in targets:
            inst = E.instance(bits, t)
            ed, R = inst.ed, inst.R
            n = E.baseline_fb_size(ed, ell)
            for v in variants:
                kind, mode = E.VARIANTS[v]
                values = E.fb_values(ed, kind, n)
                self.assertEqual(len(values), n)
                truth = E.decompositions(ed, R, values, kind, m, mode)
                seen += bool(truth)
                res = E.solve(E.encode(ed, R, v, m, values), "cadical195", all_solutions=True)
                got = sorted(tuple(sorted(s)) for s in res["solutions"])
                self.assertEqual(got, truth, (bits, t, v))
                self.assertEqual(res["spurious"], 0)
        return seen

    def test_m2_against_brute_force(self):
        self.assertGreater(self.check(10, 2, 5, ["edy", "invy-T2", "invw"], range(4)), 0)
        self.assertGreater(self.check(12, 2, 6, ["edy", "invy-T2", "invw"], range(2)), 0)

    def test_m2_witness_variant(self):
        self.check(8, 2, 4, ["invw-z"], range(3))

    def test_m3_against_brute_force(self):
        self.assertGreater(self.check(12, 3, 4, ["edy", "invy", "invw"], range(3)), 0)

    def test_modes_and_torsion_accounting(self):
        """mod-T2 solutions contain the exact ones; the exact y-decompositions of R and of
        R + T2 together are the mod-T2 ones; mod E[4] contains mod T2."""
        inst = E.instance(12, 1)
        ed, R = inst.ed, inst.R
        values = E.fb_values(ed, "y", E.baseline_fb_size(ed, 6))
        ex = set(E.decompositions(ed, R, values, "y", 2, "exact"))
        ex2 = set(E.decompositions(ed, ed.add(R, (0, ed.p - 1)), values, "y", 2, "exact"))
        t2 = set(E.decompositions(ed, R, values, "y", 2, "T2"))
        e4 = set(E.decompositions(ed, R, values, "y", 2, "E4"))
        self.assertEqual(ex | ex2, t2)
        self.assertLessEqual(t2, e4)

    def test_relation_mod_torsion_gives_dlp_relation(self):
        """A mod-T2 decomposition R = e1 P1 + e2 P2 + T becomes exact after multiplying by h = 4."""
        bits = 12
        inst = E.instance(bits, 0)
        ed, R, N = inst.ed, inst.R, inst.N
        values = E.fb_values(ed, "w", E.baseline_fb_size(ed, 6))
        found = 0
        for t in range(6):
            R = E.instance(bits, t).R
            for c in E.decompositions(ed, R, values, "w", 2, "T2"):
                P1, P2 = (E.value_point(ed, "w", v) for v in c)
                ok = any(ed.add(ed.mul(4 * s1, P1), ed.mul(4 * s2, P2)) == ed.mul(4, R)
                         for s1 in (1, -1) for s2 in (1, -1))
                self.assertTrue(ok)
                self.assertEqual(ed.mul(N, ed.mul(4, P1)), ed.O)
                found += 1
        self.assertGreater(found, 0)


if __name__ == "__main__":
    unittest.main()
