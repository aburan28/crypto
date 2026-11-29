#!/usr/bin/env python3
"""Deterministic public-toy checks for fixed-sum S3 pair curves."""
import json
from collections import Counter


def points(p, a, b):
    by_square = {}
    for y in range(p):
        by_square.setdefault(y * y % p, []).append(y)
    return [None] + [(x, y) for x in range(p)
                     for y in by_square.get((x**3 + a*x + b) % p, [])]


def neg(P, p):
    return None if P is None else (P[0], -P[1] % p)


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    z, w = Q
    if x == z and (y + w) % p == 0:
        return None
    if x == z:
        slope = (3*x*x + a) * pow(2*y, -1, p) % p
    else:
        slope = (w - y) * pow(z - x, -1, p) % p
    u = (slope*slope - x - z) % p
    return (u, (slope*(x-u) - y) % p)


def abscissa(P):
    return None if P is None else P[0]


def coefficients(p, a, b, t):
    c = Counter()
    c[2, 0] += t*t
    c[1, 1] += -2*t*t - 2*a
    c[0, 2] += t*t
    c[2, 1] += -2*t
    c[1, 2] += -2*t
    c[1, 0] += -2*a*t - 4*b
    c[0, 1] += -2*a*t - 4*b
    c[0, 0] += a*a - 4*b*t
    c[2, 2] += 1
    return {ij: value % p for ij, value in c.items()}


def value_gradient(c, x, z, p):
    # Local coordinates are x or 1/x in each P1 factor.
    x_inf, z_inf = x is None, z is None
    u, v = (0 if x_inf else x), (0 if z_inf else z)
    val = dx = dz = 0
    for (i, j), coeff in c.items():
        ei, ej = (2-i if x_inf else i), (2-j if z_inf else j)
        val += coeff * pow(u, ei, p) * pow(v, ej, p)
        if ei:
            dx += coeff * ei * pow(u, ei-1, p) * pow(v, ej, p)
        if ej:
            dz += coeff * ej * pow(u, ei, p) * pow(v, ej-1, p)
    return val % p, dx % p, dz % p


def zero_set(c, p):
    chart = [None] + list(range(p))
    return {(x, z) for x in chart for z in chart
            if value_gradient(c, x, z, p)[0] == 0}


def image(curve_points, Q, p, a):
    return Counter((abscissa(P), abscissa(add(Q, neg(P, p), p, a)))
                   for P in curve_points)


def main():
    p, a, b = 769, 2, 5
    assert (-16*(4*a**3 + 27*b*b)) % p != 0
    e = points(p, a, b)
    G = next(P for P in e[1:] if P[1] != 0)
    c = coefficients(p, a, b, G[0])
    img = image(e, G, p, a)
    zeros = zero_set(c, p)
    assert zeros == set(img)
    assert set(img.values()) == {1}, "generic pair map is not bijective"
    singular_rational = [pair for pair in zeros
                         if value_gradient(c, *pair, p)[1:] == (0, 0)]
    assert not singular_rational
    assert (None, G[0]) in zeros and (G[0], None) in zeros
    diagonal = {(x, x) for x in [None] + list(range(p))}
    c_identity = {(2, 0): 1, (1, 1): -2, (0, 2): 1}
    assert zero_set(c_identity, p) == diagonal
    assert set(image(e, None, p, a)) == {(abscissa(P), abscissa(P)) for P in e}

    p2, a2, b2, r = 101, 2, 3, -1
    assert (-16*(4*a2**3 + 27*b2*b2)) % p2 != 0
    assert (r**3 + a2*r + b2) % p2 == 0
    T = (r % p2, 0)
    assert add(T, T, p2, a2) is None
    e2 = points(p2, a2, b2)
    fp = (3*r*r + a2) % p2
    c2 = coefficients(p2, a2, b2, T[0])
    chart2 = [None] + list(range(p2))
    for x in chart2:
        for z in chart2:
            # Bihomogeneous graph equation, locally normalized on each chart.
            bx = 1 if x is None else (x-r) % p2
            bz = 1 if z is None else (z-r) % p2
            ux = 0 if x is None else 1
            uz = 0 if z is None else 1
            graph = (bx*bz - fp*ux*uz) % p2
            assert value_gradient(c2, x, z, p2)[0] == graph*graph % p2
    img2 = image(e2, T, p2, a2)
    zeros2 = zero_set(c2, p2)
    assert set(img2) <= zeros2
    assert set(img2.values()) == {1, 2}
    assert sum(img2.values()) == len(e2)
    result = {
        "generic": {"field": p, "curve": [a, b], "Q": G,
                    "curve_points": len(e), "s3_zero_pairs": len(zeros),
                    "image_pairs": len(img), "image_multiplicities": dict(Counter(img.values())),
                    "rational_singular_pairs": len(singular_rational)},
        "identity": {"field": p, "affine_form": "(x1-x2)^2",
                     "projective_zero_set": "diagonal"},
        "two_torsion": {"field": p2, "curve": [a2, b2], "T": T,
                        "f_prime_r": fp, "curve_points": len(e2),
                        "s3_zero_pairs": len(zeros2), "image_pairs": len(img2),
                        "rational_zero_pairs_without_rational_preimage": len(zeros2-set(img2)),
                        "image_multiplicities": dict(Counter(img2.values())),
                        "polynomial_square_checked_pairs": (p2+1)**2},
        "random_streams": 0,
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
