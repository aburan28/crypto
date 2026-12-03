#!/usr/bin/env python3
"""Exact finite-field screen of two even combinations of the Miller constant.

The scalar is used only to construct and label control points. The candidate
features receive point coordinates and the public curve, generator and order.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass

Point = tuple[int, int] | None


@dataclass(frozen=True)
class Curve:
    p: int
    a: int
    b: int
    g: Point
    r: int

    def on_curve(self, q: Point) -> bool:
        if q is None:
            return True
        x, y = q
        return 0 <= x < self.p and 0 <= y < self.p and (
            y * y - x * x * x - self.a * x - self.b
        ) % self.p == 0

    def inv(self, x: int) -> int:
        return pow(x % self.p, -1, self.p)

    def neg(self, q: Point) -> Point:
        return None if q is None else (q[0], -q[1] % self.p)

    def add(self, q: Point, t: Point) -> Point:
        if q is None:
            return t
        if t is None:
            return q
        x, y = q
        u, v = t
        if x == u and (y + v) % self.p == 0:
            return None
        if q == t:
            slope = (3 * x * x + self.a) * self.inv(2 * y) % self.p
        else:
            slope = (v - y) * self.inv(u - x) % self.p
        rx = (slope * slope - x - u) % self.p
        return rx, (slope * (x - rx) - y) % self.p

    def scale(self, q: Point, n: int) -> Point:
        out = None
        while n:
            if n & 1:
                out = self.add(out, q)
            q = self.add(q, q)
            n >>= 1
        return out

    def line_step(self, t: Point, u: Point, at: Point) -> tuple[int, Point] | None:
        if t is None or u is None or at is None:
            return None
        x, y = t
        ux, uy = u
        ax, ay = at
        if x == ux and (y + uy) % self.p == 0:
            vertical = (ax - x) % self.p
            return (vertical, None) if vertical else None
        if t == u:
            slope = (3 * x * x + self.a) * self.inv(2 * y) % self.p
        else:
            slope = (uy - y) * self.inv(ux - x) % self.p
        next_point = self.add(t, u)
        numerator = (ay - y - slope * (ax - x)) % self.p
        denominator = (ax - next_point[0]) % self.p if next_point else 1
        if numerator == 0 or denominator == 0:
            return None
        return numerator * self.inv(denominator) % self.p, next_point

    def miller(self, at: Point) -> int | None:
        t = self.g
        value = 1
        for bit in bin(self.r)[3:]:
            step = self.line_step(t, t, at)
            if step is None:
                return None
            line, t = step
            value = value * value * line % self.p
            if bit == "1":
                step = self.line_step(t, self.g, at)
                if step is None:
                    return None
                line, t = step
                value = value * line % self.p
        assert t is None
        return value

    def corrected_constant(self, q: Point) -> int:
        assert q is not None
        values = []
        for j in range(2, 4096):
            shift = self.scale(self.g, j)
            shifted_q = self.add(q, shift)
            if shift is None or shifted_q is None:
                continue
            numerator = self.miller(shifted_q)
            denominator = self.miller(shift)
            correction = self.line_step(self.g, self.neg(q), shift)
            if numerator is None or denominator is None or correction is None:
                continue
            value = numerator * self.inv(denominator) * pow(correction[0], self.r, self.p) % self.p
            values.append(value)
            if len(values) == 3:
                assert values[0] == values[1] == values[2], (q, values)
                return value
        raise AssertionError("fewer than three valid public shifts")

    def character(self, value: int, modulus: int | None = None) -> int:
        modulus = self.p if modulus is None else modulus
        result = pow(value % modulus, (modulus - 1) // 2, modulus)
        return 0 if result == 0 else 1 if result == 1 else -1

    def even_features(self, q: Point) -> tuple[int, int]:
        assert q is not None and q[1] != 0
        plus = self.corrected_constant(q)
        minus = self.corrected_constant(self.neg(q))
        return (plus + minus) % self.p, (plus - minus) * self.inv(q[1]) % self.p


def screen(name: str, curve: Curve, marks: list[int]) -> None:
    assert curve.on_curve(curve.g)
    assert curve.scale(curve.g, curve.r) is None
    features = []
    for d in marks:
        q = curve.scale(curve.g, d)
        features.append((d, curve.even_features(q)))
    assert marks[0] == 1
    base_sum, base_difference = features[0][1]
    assert base_sum and base_difference
    for index, base in enumerate((base_sum, base_difference)):
        observed = [curve.character(value[index] * curve.inv(base)) for _, value in features]
        expected = [curve.character(d, curve.r) for d, _ in features]
        agreement = sum(got == want for got, want in zip(observed, expected))
        print(f"{name} feature={('sum', 'difference_over_y')[index]} marks={len(marks)} "
              f"agreements={agreement} zeros={observed.count(0)} "
              f"base=0x{base:x} observed={observed} expected={expected}")
        if len(marks) == curve.r - 1:
            assert all(observed[d - 1] == observed[curve.r - d - 1]
                       for d in range(1, curve.r))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qx", help="P-192 target x coordinate in hexadecimal")
    parser.add_argument("--qy", help="P-192 target y coordinate in hexadecimal")
    args = parser.parse_args()
    if (args.qx is None) != (args.qy is None):
        parser.error("both --qx and --qy are required for a target")
    if args.qx is None:
        screen("F79_a0_b3", Curve(79, 0, 3, (1, 2), 97), list(range(1, 97)))
        screen("F79_a1_b6", Curve(79, 1, 6, (1, 18), 97), list(range(1, 97)))
    p = 6277101735386680763835789423207666416083908700390324961279
    r = 6277101735386680763835789423176059013767194773182842284081
    generator = (
        int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16),
        int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16),
    )
    curve = Curve(p, p - 3,
                  int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16),
                  generator, r)
    if args.qx is not None:
        q = (int(args.qx, 16), int(args.qy, 16))
        if not curve.on_curve(q) or curve.scale(q, r) is not None:
            parser.error("target must be P-192 rational r-torsion")
        base = curve.even_features(generator)
        values = curve.even_features(q)
        signs = [curve.character(values[i] * curve.inv(base[i])) for i in range(2)]
        print(f"P192_coordinate_input sum_sign={signs[0]} "
              f"difference_over_y_sign={signs[1]}")
    else:
        screen("P192", curve, [1, 2, 3, 4, 5, 7, 10, 11, 13, 17, 19, 23, 29, 31])


if __name__ == "__main__":
    main()
