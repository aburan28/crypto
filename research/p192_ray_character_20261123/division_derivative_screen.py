#!/usr/bin/env python3
"""Screen the r-division-polynomial derivative as a point-input sign feature.

The evaluator receives Q through its coordinates. Scalars occur only in the
control harness, where they generate marks and supply expected signs.
"""

import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path

from miller_even_screen import Curve, Point


def derivative_at(curve: Curve, q: Point) -> int:
    """Return d(psi_r)/dx at Q using dual numbers modulo e^2."""
    assert q is not None and curve.on_curve(q) and q[1] != 0
    p, a, b = curve.p, curve.a, curve.b
    x, y = q
    Dual = tuple[int, int]

    def add(z: Dual, w: Dual) -> Dual:
        return ((z[0] + w[0]) % p, (z[1] + w[1]) % p)

    def neg(z: Dual) -> Dual:
        return (-z[0] % p, -z[1] % p)

    def sub(z: Dual, w: Dual) -> Dual:
        return add(z, neg(w))

    def mul(z: Dual, w: Dual) -> Dual:
        return (z[0] * w[0] % p, (z[0] * w[1] + z[1] * w[0]) % p)

    def scale(z: Dual, k: int) -> Dual:
        return (z[0] * k % p, z[1] * k % p)

    def power(z: Dual, k: int) -> Dual:
        out = (1, 0)
        while k:
            if k & 1:
                out = mul(out, z)
            z = mul(z, z)
            k >>= 1
        return out

    x_dual = (x, 1)
    y_dual = (y, (3 * x * x + a) * pow(2 * y, -1, p) % p)
    two_y = scale(y_dual, 2)
    inv_two_y_0 = pow(two_y[0], -1, p)
    inv_two_y = (inv_two_y_0, -two_y[1] * inv_two_y_0**2 % p)
    x2 = power(x_dual, 2)
    x3 = mul(x2, x_dual)
    x4 = mul(x2, x2)
    x6 = mul(x3, x3)
    psi3 = add(
        sub(add(scale(x4, 3), scale(x2, 6 * a)), (a * a % p, 0)),
        scale(x_dual, 12 * b),
    )
    quartic = sub(
        add(
            sub(
                add(add(x6, scale(x4, 5 * a)), scale(x3, 20 * b)),
                scale(x2, 5 * a * a),
            ),
            scale(x_dual, -4 * a * b),
        ),
        ((8 * b * b + a**3) % p, 0),
    )
    psi4 = scale(mul(y_dual, quartic), 4)
    seed = {0: (0, 0), 1: (1, 0), 2: two_y, 3: psi3, 4: psi4}

    @lru_cache(None)
    def psi(n: int) -> Dual:
        if n in seed:
            return seed[n]
        k = n // 2
        if n & 1:
            return sub(mul(psi(k + 2), power(psi(k), 3)),
                       mul(psi(k - 1), power(psi(k + 1), 3)))
        term = sub(mul(psi(k + 2), power(psi(k - 1), 2)),
                   mul(psi(k - 2), power(psi(k + 1), 2)))
        return mul(mul(psi(k), term), inv_two_y)

    value, derivative = psi(curve.r)
    assert value == 0 and derivative != 0, (q, value, derivative)
    return derivative


def p192_curve() -> Curve:
    p = 6277101735386680763835789423207666416083908700390324961279
    r = 6277101735386680763835789423176059013767194773182842284081
    g = (
        int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16),
        int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16),
    )
    return Curve(p, p - 3,
                 int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16),
                 g, r)


def screen(name: str, curve: Curve, marks: range | tuple[int, ...]) -> None:
    assert curve.on_curve(curve.g) and curve.scale(curve.g, curve.r) is None
    base = curve.character(derivative_at(curve, curve.g))
    agreements = 0
    rows = []
    for d in marks:
        q = curve.scale(curve.g, d)
        observed = base * curve.character(derivative_at(curve, q))
        expected = curve.character(d, curve.r)
        agreements += observed == expected
        rows.append({"d": d, "observed": observed, "expected": expected})
    if len(marks) == curve.r - 1:
        assert all(rows[d - 1]["observed"] == rows[curve.r - d - 1]["observed"]
                   for d in marks)
    print(json.dumps({"curve": name, "marks": len(marks), "agreements": agreements,
                      "rows": rows}, sort_keys=True))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qx", help="P-192 target x coordinate in hexadecimal")
    parser.add_argument("--qy", help="P-192 target y coordinate in hexadecimal")
    parser.add_argument("--sage-check", action="store_true",
                        help="compare six finite-control values to direct Sage polynomials")
    args = parser.parse_args()
    if (args.qx is None) != (args.qy is None):
        parser.error("both --qx and --qy are required for a target")
    if args.sage_check:
        from sage.all import EllipticCurve, GF, ZZ

        for a, b, g in ((0, 3, (1, 2)), (1, 6, (1, 18))):
            curve = Curve(79, a, b, g, 97)
            elliptic = EllipticCurve(GF(79), [a, b])
            generator = elliptic(*g)
            direct = elliptic.division_polynomial(97).derivative()
            for d in (1, 2, 3):
                q = d * generator
                compact = derivative_at(curve, (int(ZZ(q[0])), int(ZZ(q[1]))))
                assert compact == int(ZZ(direct(q[0]))), (a, b, d)
        print(json.dumps({"kind": "sage_direct_check", "points": 6}, sort_keys=True))
        return
    if args.qx is not None:
        curve = p192_curve()
        q = (int(args.qx, 16), int(args.qy, 16))
        if not curve.on_curve(q) or curve.scale(q, curve.r) is not None:
            parser.error("target must be P-192 rational r-torsion")
        base = curve.character(derivative_at(curve, curve.g))
        observed = base * curve.character(derivative_at(curve, q))
        print(json.dumps({"kind": "coordinate_input", "observed": observed}, sort_keys=True))
        return
    print(json.dumps({"kind": "metadata", "source_sha256":
                      hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}, sort_keys=True))
    screen("F79_a0_b3", Curve(79, 0, 3, (1, 2), 97), range(1, 97))
    screen("F79_a1_b6", Curve(79, 1, 6, (1, 18), 97), range(1, 97))
    screen("P192", p192_curve(),
           (1, 2, 3, 4, 5, 7, 10, 11, 13, 17, 19, 23, 29, 31))


if __name__ == "__main__":
    main()
