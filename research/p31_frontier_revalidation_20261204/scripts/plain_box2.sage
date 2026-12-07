"""
Plain interval box vs random (hashed) base: coverage comparison.

Kaarelson v2 open problem 1 asks whether the plain interval factor base
{x <= p^{1/m}} already has constant coverage.  This measures it against a
random base of the same size, which is the setting of Akshima et al.
"""
import json
import random
import sys

from sage.all import EllipticCurve, GF, ZZ

exec(open('/Users/adamburan/subexp/toy2.sage').read().split('if __name__')[0])


def coverage(p, m, samples, seed, mode):
    rng = random.Random(int(seed))
    E, n, b = pick_curve(p)
    B = int(round(p ** (1.0 / m))) + 1
    pts = list(E)
    if mode == "interval":
        F = [A for A in pts if A.is_zero() or int(A[0]) <= B]
    else:
        F = rng.sample(pts, min(len(pts), max(10, int(round(len(pts) ** (1.0 / m))))))
    Fset = set(F)
    table = set()
    for A in F:
        for C in F:
            table.add(A + C)
    hits = 0
    for _ in range(samples):
        R = E.random_point()
        if any((R - A) in table for A in F):
            hits += 1
    return {"p": p, "m": m, "mode": mode, "F": len(F), "samples": samples,
            "hits": hits, "rate": float(hits) / samples,
            "density": len(F) ** m / p}


if __name__ == "__main__":
    p, m, samples, seed = (int(sys.argv[1]), int(sys.argv[2]),
                           int(sys.argv[3]), int(sys.argv[4]))
    out = [coverage(p, m, samples, seed, mode)
           for mode in ("interval", "random")]
    for r in out:
        print(json.dumps(r, default=int))
