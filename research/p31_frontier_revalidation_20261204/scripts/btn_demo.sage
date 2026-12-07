"""
Toy demonstration of the paper's search step (Lemma 11 + Lemma 1) on the
same p=1009 curve:

  - a Boolean tensor network whose vertices check  A in F1,  B in F2,  A+B=R
    (this is the *interface* of the decomposition network; the paper's
    contribution is the compact low-degree encoding of the same predicates),
  - exact contraction  Contract(BTN) = #decompositions,
  - extraction of one decomposition by fixing interface bits and re-contracting,
    exactly the procedure of Lemma 1.

The contraction here is done by enumerating the factor-base lists consistent
with the fixed prefix (a legitimate exact solver at this size).
"""
import json
import random
import sys

from sage.all import EllipticCurve, GF, ZZ

exec(open('/Users/adamburan/subexp/toy2.sage').read().split('if __name__')[0])

p, m, seed = 1009, 2, 21
rng = random.Random(int(seed))
E, n, b = pick_curve(p)
pts = list(E)
ell = (2 * p).bit_length()   # enc = (x<<1)|parity fits in ell bits
h = next(q for q in range(1 << ell, 1 << (ell + 1)) if ZZ(q).is_prime())
L0 = max(int(round(n ** (1.0 / m))), 10 * m)
bases, params, tau = seed_bases(E, pts, n, m, L0, rng, h)

# a target with a known decomposition
A0 = rng.choice(bases[0])
B0 = rng.choice(bases[1])
R = A0 + B0
F1, F2 = set(bases[0]), set(bases[1])


def bits(P, L):
    e = enc(P)
    return [(e >> i) & 1 for i in range(L)]


def count(fixA, fixB):
    """Contract the network with the given interface-prefix bits."""
    c = 0
    for A in bases[0]:
        ba = bits(A, ell)
        if any(ba[i] != v for i, v in fixA.items()):
            continue
        for B in bases[1]:
            bb = bits(B, ell)
            if any(bb[i] != v for i, v in fixB.items()):
                continue
            if A + B == R:          # the group-operation vertex
                c += 1
    return c


total = count({}, {})
assert total >= 1, "planted decomposition not counted"

# Lemma 1: fix interface bits one at a time, keeping the contraction positive
fixA, fixB = {}, {}
for i in range(ell):
    fixA[i] = 0
    if count(fixA, fixB) == 0:
        fixA[i] = 1
        assert count(fixA, fixB) > 0
for i in range(ell):
    fixB[i] = 0
    if count(fixA, fixB) == 0:
        fixB[i] = 1
        assert count(fixA, fixB) > 0

# reconstruct and verify
def val(fix):
    return sum(v << i for i, v in fix.items())

A = next(a for a in bases[0] if enc(a) == val(fixA))
B = next(bb for bb in bases[1] if enc(bb) == val(fixB))
assert A in F1 and B in F2 and A + B == R

print(json.dumps({"p": p, "n": n, "R": list(map(int, R)),
                  "decompositions": total, "A": list(map(int, A)),
                  "B": list(map(int, B)), "A+B==R": A + B == R,
                  "bits_fixed": 2 * ell, "ok": True}, default=int))
