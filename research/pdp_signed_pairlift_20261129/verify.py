#!/usr/bin/env python3
"""Exhaustive chart check for a signed-ordinate S3 pair lift over F_101."""
import json
from collections import Counter

P_MOD, A, B = 101, 2, 3


def f(x):
    return (x*x*x + A*x + B) % P_MOD


def points():
    squares = {}
    for y in range(P_MOD):
        squares.setdefault(y*y % P_MOD, []).append(y)
    return [None] + [(x, y) for x in range(P_MOD) for y in squares.get(f(x), [])]


def neg(point):
    return None if point is None else (point[0], -point[1] % P_MOD)


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y+v) % P_MOD == 0:
        return None
    slope = ((3*x*x + A) * pow(2*y, -1, P_MOD) if x == u
             else (v-y) * pow(u-x, -1, P_MOD)) % P_MOD
    z = (slope*slope-x-u) % P_MOD
    return (z, (slope*(x-z)-y) % P_MOD)


def raw_cubic(U, P, z):
    u, v = U
    x, y = P
    return ((u-x)**2 * (z+u+x) - (v+y)**2) % P_MOD == 0


def charted(U, P, z):
    if U is None:
        return z == P[0]
    u, v = U
    x, y = P
    if u != x:
        return raw_cubic(U, P, z)
    return (y+v) % P_MOD == 0 and v != 0 and (
        4*v*v*z - (3*u*u+A)**2 + 8*u*v*v) % P_MOD == 0


def main():
    assert (-16*(4*A**3 + 27*B*B)) % P_MOD != 0
    pts = points()
    finite = pts[1:]
    T = (P_MOD-1, 0)
    assert T in finite and add(T, T) is None
    counts = Counter()
    for U in finite:
        for P in finite:
            expected = add(U, neg(P))
            for z in range(P_MOD):
                raw = raw_cubic(U, P, z)
                chart = charted(U, P, z)
                actual = expected is not None and expected[0] == z
                assert chart == actual, (U, P, z, expected)
                if actual:
                    counts['true_finite_pairs'] += 1
                if raw and not actual:
                    counts['raw_false_positives'] += 1
                    counts['false_positive_v_zero' if U[1] == 0
                           else 'false_positive_collision'] += 1
                if actual and not raw:
                    counts['raw_false_negatives'] += 1
            if U[0] == P[0] and (U[1]+P[1]) % P_MOD == 0 and U[1] != 0:
                counts['duplication_collisions'] += 1
                z2 = expected[0]
                u, v = U
                assert (4*v*v*z2 - (3*u*u+A)**2 + 8*u*v*v) % P_MOD == 0
    for P in finite:
        expected = neg(P)
        for z in range(P_MOD):
            assert charted(None, P, z) == (expected[0] == z)
    counts['identity_output_checks'] = len(finite) * P_MOD
    counts['finite_point_count'] = len(finite)
    counts['finite_U_P_z_checks'] = len(finite)**2 * P_MOD
    counts['random_streams'] = 0
    assert counts['raw_false_positives'] > 0
    assert counts['raw_false_negatives'] == 0
    print(json.dumps(dict(sorted(counts.items())), indent=2))


if __name__ == '__main__':
    main()
