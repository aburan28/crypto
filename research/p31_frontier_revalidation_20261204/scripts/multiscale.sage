"""
Multi-scale interval factor base: a deterministic alternative to hashing.

F = union over j of {A : u_j^2 <= x(A) <= u_j^2 * B}, i.e. the image of the
plain interval [1,B] under k random model scalings x -> u^2 x.  Membership is
k comparisons (cheap in a BTN), no modular multiplication hash.  Measure
coverage against the single interval and a size-matched random base.
"""
import json
import random
import sys

from sage.all import EllipticCurve, GF, ZZ

def pick_curve(p, a=-3):
    for b in range(1, 500):
        if (4 * a ** 3 + 27 * b ** 2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        N = E.order()
        if N.is_prime():
            return E, int(N), b
    return None


def build(E, p, mode, target, rng, k=8):
    pts = list(E)
    if mode == "interval":
        B = target
        return [A for A in pts if A.is_zero() or int(A[0]) <= B]
    if mode == "random":
        return rng.sample(pts, min(len(pts), target))
    # multi-scale
    per = max(2, target // k)
    F = {}
    for _ in range(k):
        u = rng.randrange(2, p)
        lo = (u * u) % p
        hi = (lo * per) % p
        a, b = sorted((lo, hi))
        for A in pts:
            if not A.is_zero() and a <= int(A[0]) <= b:
                F[A] = True
    return list(F)


def coverage(p, m, samples, seed, mode, target):
    rng = random.Random(int(seed))
    E, n, b = pick_curve(p)
    F = build(E, p, mode, target, rng)
    if len(F) < m:
        return None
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
    target = int(round(p ** (1.0 / m))) + 1
    for mode in ("interval", "random", "multiscale"):
        r = coverage(p, m, samples, seed, mode, target)
        if r:
            print(json.dumps(r, default=int))
