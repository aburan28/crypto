"""
Multi-scale deterministic base: union of scaled copies of a short interval.

F = union_j { A : x(A) = u_j^2 * t, 1 <= t <= per }.
Membership: for some j, u_j^2 | x and x/u_j^2 <= per (k divisibility tests,
no modular-multiplication hash).  Compare coverage with the plain interval of
the same total size and a size-matched random base.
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


def points_with_x(E, p, xs, a, b):
    out = []
    for x in xs:
        rhs = (x * x * x + a * x + b) % p
        y2 = pow(rhs, (p - 1) // 2, p)
        if y2 != 1 and rhs != 0:
            continue
        # sqrt mod p
        if p % 4 == 3:
            y = pow(rhs, (p + 1) // 4, p)
        else:
            from sage.all import GF as _GF
            y = _GF(p)(rhs).sqrt()
            y = int(y) if y is not None else None
            if y is None:
                continue
        out.append(E((x, y)))
        if y != 0:
            out.append(E((x, p - y)))
    return out


def build(E, p, mode, target, rng, k=8):
    if mode == "random":
        return rng.sample(list(E), min(len(list(E)), target))
    if mode == "interval":
        return [A for A in E if A.is_zero() or int(A[0]) <= target]
    per = max(1, target // k)
    xs = set()
    for u in range(2, 2 + k):
        for t in range(1, per + 1):
            x = u * u * t
            if x < p:
                xs.add(x)
    return points_with_x(E, p, xs, int(E.a4()), int(E.a6()))


def coverage(p, m, samples, seed, mode, target):
    rng = random.Random(int(seed))
    E, n, b = pick_curve(p)
    F = build(E, p, mode, target, rng)
    if len(F) < m:
        return {"p": p, "m": m, "mode": mode, "F": len(F), "error": "too small"}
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
        print(json.dumps(coverage(p, m, samples, seed, mode, target), default=int))
