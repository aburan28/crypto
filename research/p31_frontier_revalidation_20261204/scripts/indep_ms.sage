"""
Independent multi-scale interval bases (new lead).

Kaarelson uses the same interval for all m summands, so the m-fold sum is
symmetric and the usable density carries a 1/m! factor.  Akshima et al. use
independent hashed bases to avoid this, at the cost of a modular-multiplication
hash per summand.  Here each slot gets its own *scaled interval*

    F_i = { A : x(A) = u_i^2 * t, 1 <= t <= per },

which is deterministic, needs only a divisibility test plus a comparison, and
breaks the symmetry.  Measure coverage against the shared-base version.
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


def pts_with_x(E, p, xs):
    out = []
    a, b = int(E.a4()), int(E.a6())
    for x in xs:
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            out.append(E((x, 0)))
            continue
        if pow(rhs, (p - 1) // 2, p) != 1:
            continue
        if p % 4 == 3:
            y = pow(rhs, (p + 1) // 4, p)
        else:
            y = int(GF(p)(rhs).sqrt())
        out.append(E((x, y)))
        out.append(E((x, p - y)))
    return out


def base_for_slot(E, p, u, per):
    xs = [u * u * t for t in range(1, per + 1) if u * u * t < p]
    return pts_with_x(E, p, xs)


def measure(p, m, samples, seed, mode, per):
    rng = random.Random(int(seed))
    E = pick_curve(p)
    if mode == "shared":
        us = [2] * m
    else:
        us = [2 + i for i in range(m)]
    bases = [base_for_slot(E, p, u, per) for u in us]
    table = set()
    for A in bases[0]:
        for B in bases[1]:
            table.add(A + B)
    hits = 0
    for _ in range(samples):
        R = E.random_point()
        if any((R - A) in table for A in bases[-1]):
            hits += 1
    sizes = [len(F) for F in bases]
    return {"p": p, "m": m, "mode": mode, "per": per, "sizes": sizes,
            "samples": samples, "hits": hits, "rate": float(hits) / samples,
            "density": (sizes[0] * sizes[1] * sizes[2]) / p}


if __name__ == "__main__":
    p, m, samples, seed, per = (int(sys.argv[1]), int(sys.argv[2]),
                                int(sys.argv[3]), int(sys.argv[4]),
                                int(sys.argv[5]))
    for mode in ("shared", "independent"):
        print(json.dumps(measure(p, m, samples, seed, mode, per), default=int))
