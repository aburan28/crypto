#!/usr/bin/env python3
"""Independent replay of every E40 relation recorded by p25 (out/e40-n*.json).

Verification, not measurement: it rebuilds the multiplicative-root x-base of
E40: y^2 = x^3 - 3x + 40 over p = 2^61 - 1 from first principles (least primitive
root g, z = g^((p-1)/n), keep x = z^i with f(x) a nonzero square, y <= (p-1)/2,
index order i = 0..n-1), with its own affine arithmetic, and checks for every hit
that sum_i s_i [7]P_i = [a_t] G, where G is the recorded order-r generator.
Usage: python3 -I reports/replay_e40_relations.py out/e40-n4950.json [...]
"""
import json
import sys

P = 2**61 - 1
N = 2305843009662956113
R_ORDER = 329406144237565159
H = 7
P_MINUS_1_PRIMES = [2, 3, 5, 7, 11, 13, 31, 41, 61, 151, 331, 1321]


def inv(a):
    return pow(a, P - 2, P)


def add(A, B):
    if A is None:
        return B
    if B is None:
        return A
    x1, y1 = A
    x2, y2 = B
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        lam = (3 * x1 * x1 - 3) * inv(2 * y1) % P
    else:
        lam = (y2 - y1) * inv(x2 - x1) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def mul(k, A):
    out = None
    while k:
        if k & 1:
            out = add(out, A)
        A = add(A, A)
        k >>= 1
    return out


def neg(A):
    return None if A is None else (A[0], (-A[1]) % P)


def root_base(n):
    assert (P - 1) % n == 0
    g = 2
    while any(pow(g, (P - 1) // q, P) == 1 for q in P_MINUS_1_PRIMES):
        g += 1
    z = pow(g, (P - 1) // n, P)
    base, x = [], 1
    for _ in range(n):
        f = (x * x * x - 3 * x + 40) % P
        if f and pow(f, (P - 1) // 2, P) == 1:
            y = pow(f, (P + 1) // 4, P)
            assert y * y % P == f
            if y > (P - 1) // 2:
                y = P - y
            base.append((x, y))
        x = x * z % P
    return base


def main(paths):
    total = good = 0
    for path in paths:
        with open(path) as fh:
            rec = json.load(fh)
        base = root_base(rec["n"])
        assert len(base) == rec["B"], (len(base), rec["B"])
        G = tuple(rec["generator"])
        assert (G[1] ** 2 - (G[0] ** 3 - 3 * G[0] + 40)) % P == 0
        assert mul(R_ORDER, G) is None
        hits = rec["hit_list"]
        assert len(hits) == rec["hits"], "hit list truncated"
        for hit in hits:
            idx = [i for i, _ in hit["terms"]]
            assert len(set(idx)) == 4
            S = None
            for i, s in hit["terms"]:
                Q = mul(H, base[i])
                S = add(S, Q if s == 1 else neg(Q))
            ok = S == mul(hit["a_t"], G)
            print(f"{path}: t={hit['t']} terms={hit['terms']} relation holds: {ok}")
            total += 1
            good += ok
    print(f"verified {good} of {total} relations")
    return 0 if good == total else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
