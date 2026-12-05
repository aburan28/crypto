"""
Plain-box coverage test (Kaarelson v2, open problem 1).

For the *given* model (no random isomorphism), factor base F = {A : x(A) <= B}
with B = ceil(p^{1/m}), measure the fraction of targets R that decompose as
R = A_1 + ... + A_m, A_i in F.  The heuristic density is B^m/p; the question is
whether the plain model already has constant coverage.
"""
import json
import random
import sys

from sage.all import EllipticCurve, GF, ZZ

exec(open('/Users/adamburan/subexp/toy2.sage').read().split('if __name__')[0])


def measure(p, m, samples, seed):
    rng = random.Random(int(seed))
    E, n, b = pick_curve(p)
    B = int(round(p ** (1.0 / m))) + 1
    F = [A for A in E if A.is_zero() or int(A[0]) <= B]
    # pair table of the first m-1 bases (all equal here)
    table = set()
    for A in F:
        for C in F:
            table.add(A + C)
    hits = 0
    for _ in range(samples):
        R = E.random_point()
        ok = any((R - A) in table for A in F)
        hits += ok
    return {"p": p, "m": m, "B": B, "F": len(F), "samples": samples,
            "hits": hits, "rate": hits / samples,
            "density_estimate": len(F) ** m / p}


if __name__ == "__main__":
    p, m, samples, seed = (int(sys.argv[1]), int(sys.argv[2]),
                           int(sys.argv[3]), int(sys.argv[4]))
    print(json.dumps(measure(p, m, samples, seed), default=int))
