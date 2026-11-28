#!/usr/bin/env python3
"""Replay the Lattes second-jet sign and its formal derivative identity.

Run: PYTHONDONTWRITEBYTECODE=1 sage -python lattes_jet_screen.py
The sign evaluator uses point coordinates. Scalars label control rows only.
"""

import json

from sage.all import EllipticCurve, GF, PowerSeriesRing, ZZ, kronecker


P192 = 6277101735386680763835789423207666416083908700390324961279
R192 = 6277101735386680763835789423176059013767194773182842284081
B192 = int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16)
GX = int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16)
GY = int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16)


def character(value, prime):
    return int(kronecker(ZZ(value), ZZ(prime)))


def second_jet_sign(generator, target, prime, a):
    """Normalized field sign of f_m'' for any mP=-P and m(m+1)!=0."""
    field = generator[0].parent()
    base = 3 * generator[0] ** 2 + field(a)
    value = 3 * target[0] ** 2 + field(a)
    if base == 0 or value == 0:
        return 0
    return character(value / base, prime)


def series_add(left, right, a):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1[0] == x2[0]:
        if y1[0] != y2[0]:
            return None
        slope = (3 * x1 * x1 + a) / (2 * y1)
    else:
        slope = (y2 - y1) / (x2 - x1)
    x3 = (slope * slope - x1 - x2).add_bigoh(3)
    y3 = (slope * (x1 - x3) - y1).add_bigoh(3)
    return x3, y3


def series_mul(integer, point, a):
    result = None
    while integer:
        if integer & 1:
            result = series_add(result, point, a)
        integer //= 2
        if integer:
            point = series_add(point, point, a)
    return result


def check_formal_jet(curve, point, order, a, b):
    """Independently evaluate [r-1] on x(P)+t through t^2."""
    field = point[0].parent()
    series = PowerSeriesRing(field, "t", default_prec=3)
    t = series.gen()
    x0, y0 = point[0], point[1]
    y1 = (3 * x0 * x0 + a) / (2 * y0)
    y2 = (3 * x0 - y1 * y1) / (2 * y0)
    x_lift = series(x0) + t
    y_lift = series(y0) + y1 * t + y2 * t * t
    assert (y_lift * y_lift - (x_lift**3 + a * x_lift + b)).add_bigoh(3) == 0
    m = order - 1
    x_result, y_result = series_mul(m, (x_lift, y_lift), a)
    assert x_result[0] == x0 and y_result[0] == -y0
    expected_first = -field(m)
    expected_second = field(m) * field(m + 1) * (3 * x0 * x0 + a) / (4 * y0 * y0)
    assert x_result[1] == expected_first
    assert x_result[2] == expected_second
    return {"first": int(x_result[1]), "second_coefficient": int(x_result[2])}


def complete_panel(curve, generator, prime, order, a):
    assert order * generator == curve(0)
    agreements = 0
    zeros = 0
    first_failure = None
    for d in range(1, order):
        observed = second_jet_sign(generator, d * generator, prime, a)
        expected = character(d, order)
        agreements += observed == expected
        zeros += observed == 0
        if observed != expected and first_failure is None:
            first_failure = d
    return {"count": order - 1, "agreements": agreements,
            "zeros": zeros, "first_failure": first_failure}


def main():
    controls = [(79, 1, 6, (19, 66), 97),
                (1009, 1, 24, (553, 748), 997)]
    output = {"controls": {}, "p192": {}}
    for prime, a, b, coordinates, order in controls:
        curve = EllipticCurve(GF(prime), [a, b])
        generator = curve(*coordinates)
        panel = complete_panel(curve, generator, prime, order, a)
        panel["formal_jet"] = check_formal_jet(curve, generator, order, a, b)
        output["controls"][str(order)] = panel

    curve = EllipticCurve(GF(P192), [-3, B192])
    generator = curve(GX, GY)
    assert R192 * generator == curve(0)
    cycle_length = (R192 - 1) // 4
    assert pow(2, cycle_length, R192) == R192 - 1
    cycle_multiplier_mod_p = pow(2, cycle_length, P192)
    assert cycle_multiplier_mod_p not in (0, P192 - 1)
    p192_rows = []
    for d in range(1, 17):
        point = d * generator
        p192_rows.append({"d": d,
                          "observed": second_jet_sign(generator, point, P192, -3),
                          "expected": character(d, R192)})
    assert p192_rows[3] == {"d": 4, "observed": -1, "expected": 1}
    formal_at_generator = check_formal_jet(
        curve, generator, R192, curve.base_field()(-3), curve.base_field()(B192))
    formal_at_four = check_formal_jet(
        curve, 4 * generator, R192, curve.base_field()(-3), curve.base_field()(B192))
    assert character(formal_at_four["second_coefficient"] /
                     curve.base_field()(formal_at_generator["second_coefficient"]),
                     P192) == -1
    output["p192"] = {
        "cycle_multiplier_mod_p": cycle_multiplier_mod_p,
        "formal_jet_at_G_for_m_r_minus_1": formal_at_generator,
        "formal_jet_at_4G_for_m_r_minus_1": formal_at_four,
        "rows": p192_rows,
    }
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    main()
