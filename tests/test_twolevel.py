import unittest
from itertools import combinations

from pdpsat.ecc import factor_base
from pdpsat.instances import instance
from pdpsat.multim import MultiOptions, encode_multi
from pdpsat.solve import solve
from pdpsat.truth import decompositions
from pdpsat.twolevel import Ctx, SHAPE_OF, SHAPES, bounded_fraction, large_prime_model, min_max_witness


def brute(E, R, ell, shape, large_prime=False):
    """Direct point arithmetic, no discrete logs: minimal bound B (see min_max_witness)."""
    fb = factor_base(E, ell)
    neg = E.neg
    best = None

    def pair_witnesses(P, Q):
        return [W for W in (E.add(P, Q), E.sub(P, Q)) if W is not None]

    def upd(v):
        nonlocal best
        if best is None or v < best:
            best = v

    if shape in ("chain3", "tree3"):
        for i, j, k in combinations(range(len(fb)), 3):
            single, pair = (fb[k], (fb[i], fb[j])) if shape == "chain3" else (fb[i], (fb[j], fb[k]))
            for W in pair_witnesses(*pair):
                for sW in (W, neg(W)):
                    for sS in (single, neg(single)):
                        if E.add(sW, sS) == R:
                            upd(W[0])
    else:
        for i, j, k, l in combinations(range(len(fb)), 4):
            for W1 in pair_witnesses(fb[i], fb[j]):
                for W2 in pair_witnesses(fb[k], fb[l]):
                    if any(E.add(a, b) == R for a in (W1, neg(W1)) for b in (W2, neg(W2))):
                        upd({False: max(W1[0], W2[0]), "any": min(W1[0], W2[0]), "A": W2[0], "B": W1[0]}[large_prime])
    return best


class TestTwoLevel(unittest.TestCase):
    def test_truth_matches_point_arithmetic(self):
        for bits, ell in [(8, 4), (10, 5)]:
            ctx = Ctx(bits, ell)
            for t in range(6):
                inst = instance(bits, "random", t)
                kR = ctx.target_log(t)
                for shape in SHAPES:
                    for lp in ([False, "any", "A", "B"] if shape == "tree4" else [False]):
                        self.assertEqual(min_max_witness(ctx, kR, shape, lp), brute(inst.E, inst.R, ell, shape, lp),
                                         (bits, ell, t, shape, lp))

    def test_unbounded_reproduces_existing_truth(self):
        # w = L: bounded decomposability equals the existence of a sorted distinct decomposition.
        for bits, ell, m, shape in [(8, 4, 3, "chain3"), (8, 4, 3, "tree3"), (10, 4, 4, "tree4"), (8, 4, 4, "tree4")]:
            ctx = Ctx(bits, ell)
            for t in range(8):
                inst = instance(bits, "random", t)
                truth = any(len(set(x)) == m for x in decompositions(inst.E, inst.R, ell, m))
                # tree4 needs a pairing of the sorted tuple, so a decomposition does not always
                # have a tree witness: bounded-by-L is only implied by the tree truth.
                got = min_max_witness(ctx, ctx.target_log(t), shape) is not None
                if m == 3:
                    self.assertEqual(got, truth)
                else:
                    self.assertTrue(truth or not got)

    def test_sat_agrees_with_bounded_truth(self):
        bits, ell = 8, 4
        ctx = Ctx(bits, ell)
        L = ctx.E.p.bit_length()
        for (shape_name, m, mo_shape) in [("chain3", 3, "chain"), ("tree3", 3, "tree"), ("tree4", 4, "tree")]:
            for t in range(4):
                inst = instance(bits, "random", t)
                mm = min_max_witness(ctx, ctx.target_log(t), shape_name)
                for w in (3, 5, 6, L):
                    enc = encode_multi(inst.E, inst.R, ell, m, MultiOptions(shape=mo_shape, witness_bits=w))
                    res = solve(enc)
                    expect = mm is not None and (w >= L or mm < (1 << w))
                    self.assertEqual(res.status == "sat", expect, (shape_name, t, w, mm))
                    self.assertEqual(res.spurious, 0)
                    if res.status == "sat":
                        self.assertTrue(all(len(b) == (w if w < L else L) for b in enc.witnesses))

    def test_large_witness_option(self):
        inst = instance(8, "random", 0)
        L = inst.E.p.bit_length()
        enc = encode_multi(inst.E, inst.R, 4, 4, MultiOptions(witness_bits=3, large_witness=0))
        self.assertEqual([len(b) for b in enc.witnesses], [L, 3])
        # default is unchanged
        enc = encode_multi(inst.E, inst.R, 4, 4)
        self.assertEqual([len(b) for b in enc.witnesses], [L, L])

    def test_model(self):
        r = large_prime_model(2 ** 16, 20, 0.9, 1e5)
        self.assertGreater(r["vs_rho_sqrt_p"], 1)


if __name__ == "__main__":
    unittest.main()
