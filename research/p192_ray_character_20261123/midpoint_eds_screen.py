#!/usr/bin/env python3
"""Screen negation-invariant midpoint EDS signs against the ray character.

Run: PYTHONDONTWRITEBYTECODE=1 sage -python midpoint_eds_screen.py
The evaluator functions take point coordinates; scalars generate and label
the control markings only. The output is one deterministic JSON record.
"""

from functools import lru_cache
import json
import random

from sage.all import EllipticCurve, GF, ZZ, kronecker


P192 = 6277101735386680763835789423207666416083908700390324961279
R192 = 6277101735386680763835789423176059013767194773182842284081
B192 = int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16)
GX = int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16)
GY = int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16)


def character(value, modulus):
    return int(kronecker(ZZ(value), ZZ(modulus)))


def psi_at(curve, point):
    """Division-polynomial value recurrence using a fixed point as input."""
    x, two_y = point[0], 2 * point[1]
    field = x.parent()
    assert two_y != 0
    seed = {0: field(0), 1: field(1), 2: two_y,
            3: curve.division_polynomial(3)(x),
            4: curve.division_polynomial(4)(x) / two_y}

    @lru_cache(None)
    def psi(m):
        if m in seed:
            return seed[m]
        k = m // 2
        if m & 1:
            return psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3
        return psi(k) * (psi(k + 2) * psi(k - 1) ** 2
                         - psi(k - 2) * psi(k + 1) ** 2) / two_y

    return psi


def symmetric_signs(curve, point, field_size, order):
    """Three point-only signs, each invariant under point negation."""
    n = (order - 1) // 2
    psi = psi_at(curve, point)
    values = (psi(n - 1), psi(n) / (2 * point[1]), psi(n + 1))
    assert all(value != 0 for value in values)
    return tuple(character(value, field_size) for value in values)


def product_screen(curve, generator, field_size, order, scalars):
    assert order * generator == curve(0)
    base = symmetric_signs(curve, generator, field_size, order)
    agreements = [0] * 7
    first_failures = [None] * 7
    for d in scalars:
        signs = symmetric_signs(curve, d * generator, field_size, order)
        normalized = tuple(a * b for a, b in zip(signs, base))
        expected = character(d, order)
        for mask in range(1, 8):
            observed = 1
            for bit in range(3):
                if mask & (1 << bit):
                    observed *= normalized[bit]
            agreements[mask - 1] += observed == expected
            if observed != expected and first_failures[mask - 1] is None:
                first_failures[mask - 1] = int(d)
    return {"count": len(scalars), "agreements": agreements,
            "first_failures": first_failures}


def midpoint_difference_holdout(curve, generator):
    """Test the selected outer-term product via an equivalent x formula."""
    half = (R192 + 1) // 2
    half_generator = half * generator
    assert 2 * half_generator == generator
    base = character(generator[0] - half_generator[0], P192)
    n = (R192 - 1) // 2
    for d in range(1, 17):
        point = d * generator
        psi = psi_at(curve, point)
        assert character(psi(n - 1) * psi(n + 1), P192) == character(
            point[0] - (half * point)[0], P192)
    start, count = 200000, 8192
    correct = 0
    for i in range(start, start + count):
        d = random.Random(20261128 + i).randrange(1, R192)
        half_point = d * half_generator
        point = 2 * half_point
        observed = character(point[0] - half_point[0], P192) * base
        correct += observed == character(d, R192)
    return {"start": start, "count": count, "correct": correct,
            "correlation_numerator": 2 * correct - count,
            "identity_checks": 16}


def main():
    first = EllipticCurve(GF(79), [1, 6])
    second = EllipticCurve(GF(1009), [1, 24])
    p192 = EllipticCurve(GF(P192), [-3, B192])
    generator = p192(GX, GY)
    assert R192 * generator == p192(0)
    for curve, point in ((first, first(19, 66)),
                         (second, second(553, 748)), (p192, generator)):
        psi = psi_at(curve, point)
        for k in (3, 5, 7, 11):
            assert psi(k) == curve.division_polynomial(k)(point[0])
    control_97 = product_screen(first, first(19, 66), 79, 97, range(1, 97))
    control_997 = product_screen(second, second(553, 748),
                                 1009, 997, range(1, 997))
    marks = [random.Random(20261128 + 100000 + i).randrange(1, R192)
             for i in range(1024)]
    p192_result = product_screen(p192, generator, P192, R192, marks)
    holdout = midpoint_difference_holdout(p192, generator)
    assert control_97["agreements"] == [44, 52, 64, 52, 60, 52, 52]
    assert control_997["agreements"] == [494, 478, 470, 494, 514, 494, 494]
    assert p192_result["agreements"] == [496, 485, 521, 517, 543, 522, 524]
    assert holdout["correct"] == 4085
    print(json.dumps({"feature_order": ["psi_(n-1)", "psi_n/(2y)",
                                        "psi_(n+1)"],
                      "masks": "1..7 in feature bit order",
                      "sample_seed": "Random(20261128 + 100000 + i)",
                      "holdout_seed": "Random(20261128 + i)",
                      "control_97": control_97, "control_997": control_997,
                      "p192": p192_result, "holdout": holdout}, sort_keys=True))


if __name__ == "__main__":
    main()
