"""
Factor-base shape sweep at fixed density.

At p = 65537, m = 3, compare coverage (fraction of targets R with
R = A1+A2+A3, Ai in Fi) for three deterministic/algebraic base shapes,
each with roughly the same size, using independent parameters per slot:

  interval : x(A) in [lo, lo+B)
  hash     : (alpha*x + beta) mod p < T          (published baseline)
  coset    : x(A) in c*H, H = subgroup of F_p^* of order 2^k

Reference: 1 - exp(-|F1||F2||F3| / p) for independent slots.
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
        if E.order().is_prime():
            return E
    return None


def make(p, E, kind, target, rng, slot):
    pts = list(E)
    if kind == "interval":
        lo = (slot * 977) % (p // 2)
        B = target
        return [A for A in pts if A.is_zero() or lo <= int(A[0]) < lo + B]
    if kind == "hash":
        alpha = rng.randrange(1, p)
        beta = rng.randrange(0, p)
        T = max(1, int(round(target * p / len(pts))))
        return [A for A in pts if (alpha * (0 if A.is_zero() else int(A[0])) + beta) % p < T]
    if kind == "coset":
        # subgroup of F_p^* of order 2^k with ~target elements
        k = max(1, int(round((target).bit_length())) - 1)
        g = GF(p).multiplicative_generator()
        H = [g ** (i * ((p - 1) // (1 << k))) for i in range(1 << k)]
        c = int(GF(p)(rng.randrange(2, p)) ** ((slot + 1) * 7))
        Hs = set(int(c * h) for h in H)
        return [A for A in pts if not A.is_zero() and int(A[0]) in Hs]
    return []


def coverage(p, m, samples, seed, kind, target):
    rng = random.Random(int(seed))
    E = pick_curve(p)
    bases = [make(p, E, kind, target, rng, i) for i in range(m)]
    if min(len(F) for F in bases) < 2:
        return {"kind": kind, "error": "empty", "sizes": [len(F) for F in bases]}
    table = set()
    for A in bases[0]:
        for B in bases[1]:
            table.add(A + B)
    hits = 0
    for _ in range(samples):
        R = E.random_point()
        if any((R - A) in table for A in bases[2]):
            hits += 1
    sizes = [len(F) for F in bases]
    dens = sizes[0] * sizes[1] * sizes[2] / p
    return {"kind": kind, "sizes": sizes, "samples": samples, "hits": hits,
            "rate": float(hits) / samples,
            "density": dens,
            "poisson": 1 - 2.718281828459045 ** (-dens)}


if __name__ == "__main__":
    p, m, samples, seed, target = (int(sys.argv[1]), int(sys.argv[2]),
                                   int(sys.argv[3]), int(sys.argv[4]),
                                   int(sys.argv[5]))
    for kind in ("interval", "hash", "coset"):
        print(json.dumps(coverage(p, m, samples, seed, kind, target), default=int))
