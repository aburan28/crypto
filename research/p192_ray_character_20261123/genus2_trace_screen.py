#!/usr/bin/env python3
"""Screen a point-dependent split-cover trace against the ray sign.

Run: PYTHONDONTWRITEBYTECODE=1 sage -python genus2_trace_screen.py
Only the verifier uses the marking scalar. The feature takes x(Q).
"""

import argparse
import json
import time

from sage.all import EllipticCurve, GF, ZZ, kronecker


P192 = 6277101735386680763835789423207666416083908700390324961279
R192 = 6277101735386680763835789423176059013767194773182842284081
B192 = int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16)
GX = int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16)
GY = int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16)


def sign(value, prime):
    return int(kronecker(ZZ(value), ZZ(prime)))


def parity_sign(integer):
    return 1 if integer % 2 == 0 else -1


def companion_curve(field, a, b, c):
    """Elliptic model birational to v^2=u F(c+u)."""
    c = field(c)
    f_c = c**3 + a * c + b
    assert f_c != 0
    return EllipticCurve(field, [0, 3 * c**2 + a, 0, 3 * c * f_c, f_c**2])


def direct_quartic_count(prime, a, b, c, chi=None, chi_f=None):
    """Independent affine count plus the two rational points at infinity."""
    if chi is None:
        chi = [sign(i, prime) for i in range(prime)]
    if chi_f is None:
        chi_f = [chi[(i**3 + a * i + b) % prime] for i in range(prime)]
    return prime + 2 + sum(chi[u] * chi_f[(c + u) % prime]
                           for u in range(prime))


def derivative_sign(prime, roots, c):
    product = 1
    for root in roots:
        if root != c:
            product = (product * (c - root)) % prime
    return sign(product, prime)


def control_panel(prime, a, b, coordinates, order):
    field = GF(prime)
    curve = EllipticCurve(field, [a, b])
    generator = curve(*coordinates)
    assert curve.cardinality() == order
    assert order * generator == curve(0)
    assert order % 4 == 1
    n = (order - 1) // 2
    marks = [(d, int((d * generator)[0])) for d in range(1, order)]
    roots = sorted({c for _, c in marks})
    assert len(roots) == n
    chi = [sign(i, prime) for i in range(prime)]
    chi_f = [chi[(i**3 + a * i + b) % prime] for i in range(prime)]
    counts = {c: direct_quartic_count(prime, a, b, c, chi, chi_f)
              for c in roots}
    assert all(count % 4 == prime % 4 for count in counts.values())
    base_c = int(generator[0])
    base_count = counts[base_c]
    base_derivative = derivative_sign(prime, roots, base_c)
    agreements = 0
    first_failure = None
    feature_plus = {1: 0, -1: 0}
    for d, c in marks:
        observed = parity_sign((counts[c] - base_count) // 4)
        expected = sign(d, order)
        derivative_ratio = derivative_sign(prime, roots, c) * base_derivative
        assert observed == derivative_ratio
        agreements += observed == expected
        feature_plus[expected] += observed == 1
        if observed != expected and first_failure is None:
            first_failure = {"d": d, "x": c, "observed": observed,
                             "expected": expected}
    samples = []
    for d in (1, 2, 3, 4):
        c = marks[d - 1][1]
        direct = counts[c]
        cubic = int(companion_curve(field, field(a), field(b), c).cardinality())
        assert direct == cubic
        samples.append({"d": d, "x": c, "companion_order": direct})
    return {"prime": prime, "order": order, "points": order - 1,
            "distinct_x": n, "agreements": agreements,
            "first_failure": first_failure,
            "feature_plus_by_expected": feature_plus,
            "independent_cubic_checks": samples}


def p192_panel(max_d, timing):
    field = GF(P192)
    curve = EllipticCurve(field, [-3, B192])
    generator = curve(GX, GY)
    assert R192 * generator == curve(0)
    assert max_d >= 2
    rows = []
    for d in range(1, max_d + 1):
        point = d * generator
        c = int(point[0])
        start_wall = time.perf_counter()
        start_cpu = time.process_time()
        count = int(companion_curve(field, field(-3), field(B192), c).cardinality())
        row = {"d": d, "x": c, "companion_order": count}
        if timing:
            row["wall_seconds"] = round(time.perf_counter() - start_wall, 6)
            row["cpu_seconds"] = round(time.process_time() - start_cpu, 6)
        rows.append(row)
    base = rows[0]["companion_order"]
    assert all((row["companion_order"] - base) % 4 == 0 for row in rows)
    for row in rows:
        row["observed"] = parity_sign((row["companion_order"] - base) // 4)
        row["expected"] = sign(row["d"], R192)
    return {"rows": rows, "agreements": sum(row["observed"] == row["expected"]
                                               for row in rows)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--controls-only", action="store_true")
    parser.add_argument("--p192-max-d", type=int, default=4)
    parser.add_argument("--timing", action="store_true")
    parser.add_argument("--coordinate-x", type=int)
    args = parser.parse_args()
    if args.coordinate_x is not None:
        field = GF(P192)
        x = field(args.coordinate_x)
        f_x = x**3 - 3 * x + field(B192)
        assert f_x != 0 and f_x.is_square()
        base = companion_curve(field, field(-3), field(B192), GX).cardinality()
        target = companion_curve(field, field(-3), field(B192), x).cardinality()
        assert (target - base) % 4 == 0
        print(json.dumps({"x": int(x), "companion_order": int(target),
                          "observed": parity_sign((int(target) - int(base)) // 4)},
                         sort_keys=True))
        return
    output = {"method": "split_genus2_companion_trace_mod8", "controls": {}}
    for parameters in ((79, 1, 6, (19, 66), 97),
                       (1009, 1, 24, (553, 748), 997)):
        row = control_panel(*parameters)
        output["controls"][str(row["order"])] = row
    if not args.controls_only:
        output["p192"] = p192_panel(args.p192_max_d, args.timing)
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    main()
