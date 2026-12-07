#!/usr/bin/env sage
# Confinement census for partial selectors: is the failure set of the
# canonical residue-condition families ever confined to one scalar-sign
# class (one doubling cycle)?
#
# Theory (this lane): with chi_r(2) = +1 and <2> = squares, a partial
# selector with constant default is exact only if its failure set
#   F_h = {P in E(F_p)* : h(P) not an n-th power in F_p^*}   (n | p-1)
# lies inside a single sign class.  Confinement of F_h is a character
# condition on the low-degree function h implying the scalar sign on a
# density-(1 - 1/g) set (g = gcd(n, p-1)), permitted only at small gate
# ratio (r-2)/(2 sqrt p) by the degree gate, and quantitatively
# improbable for larger sets: under a random-set null with |F| failures
# among 2m = r-1 nonzero marks split into two classes of size m, the
# exact confinement probability is 2*C(m,|F|)/C(2m,|F|).
#
# The census: primes ladder, three prime-order curves each, h in a
# structured set, n in {2, 3, 5} with gcd(n, p-1) > 1 (partial), exhaustive
# panels.  Records confinement, set sizes, class counts, the null
# probability, and the imbalance |F^sq - F^nsq| / sqrt(r) (expected O(1),
# vs r/2 for confinement).
#
# Deterministic; writes CONFINEMENT_CENSUS.json.

import json
from sage.all import GF, EllipticCurve, is_prime, kronecker, ZZ, binomial, RR, sqrt


def lcg_stream(seed):
    state = seed % (2**31)
    while True:
        state = (1103515245 * state + 12345) % (2**31)
        yield state


def find_prime_curves(p, count=3, seed=3):
    rng = lcg_stream(seed * 7600003 + p)
    curves = []
    tried = 0
    while len(curves) < count and tried < 4000:
        tried += 1
        a = next(rng) % p
        b = (next(rng) % (p - 1)) + 1
        if (4 * a**3 + 27 * b**2) % p == 0:
            continue
        E = EllipticCurve(GF(p), [a, b])
        N = E.order()
        if is_prime(ZZ(N)) and ZZ(N) >= 11:
            curves.append((E, ZZ(N)))
    return curves


LADDER = [11, 17, 19, 23, 31, 41, 61, 101, 199, 401]
HS = ["x", "x+1", "x-xG", "y", "3x^2-3"]


def run():
    rows = []
    for p in LADDER:
        ns = [n for n in (2, 3, 5) if gcd(n, p - 1) > 1]
        curves = find_prime_curves(p, count=3, seed=3)
        for E, r in curves:
            G = E.gens()[0]
            m = (ZZ(r) - 1) // 2
            marks = []
            cur = None
            for d in range(1, r):
                cur = G if cur is None else cur + G
                marks.append((ZZ(d), cur))
            sign = {d: kronecker(d, ZZ(r)) for d, _ in marks}
            for n in ns:
                g = gcd(n, p - 1)
                e = (p - 1) // g
                for hname in HS:
                    fsq = 0
                    fnsq = 0
                    for d, P in marks:
                        x, y = P[0], P[1]
                        if hname == "x":
                            v = x
                        elif hname == "x+1":
                            v = x + 1
                        elif hname == "x-xG":
                            v = x - G[0]
                        elif hname == "y":
                            v = y
                        else:
                            v = 3 * x**2 - 3
                        if v == 0:
                            continue
                        # v is an n-th power iff v^e == 1 (e = (p-1)/g)
                        if v**e != 1:
                            if sign[d] == 1:
                                fsq += 1
                            else:
                                fnsq += 1
                    fsize = fsq + fnsq
                    if fsize == 0:
                        continue
                    confined = (fsq == 0) != (fnsq == 0)
                    null_prob = None
                    if fsize <= m:
                        null_prob = float(2 * binomial(m, fsize) / binomial(2 * m, fsize))
                    imbalance = abs(fsq - fnsq)
                    rows.append({
                        "p": int(p), "r": int(r),
                        "ratio": float((ZZ(r) - 2) / (2 * RR(sqrt(RR(p))))),
                        "n": int(n), "g": int(g), "h": hname,
                        "F_size": int(fsize), "F_sq": int(fsq), "F_nsq": int(fnsq),
                        "confined": bool(confined),
                        "null_prob": null_prob,
                        "imbalance_over_sqrtr": float(imbalance / RR(sqrt(RR(r)))),
                    })
    return rows


with open("CONFINEMENT_CENSUS.json", "w") as f:
    data = {"rows": [], "errors": []}
    try:
        data["rows"] = run()
    except Exception as exc:
        import traceback

        data["errors"].append(repr(exc) + "\n" + traceback.format_exc()[-1200:])
    json.dump(data, f, indent=1, default=str)

print(json.dumps(data, indent=1, default=str)[:2500])
