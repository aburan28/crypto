#!/usr/bin/env python3
"""Deterministic finite-field controls for the m=5 Hermite-jet determinant.

The checker uses only the Python standard library.  It works on short
Weierstrass curves in characteristic p > 5 and tests the confluent evaluation
matrix for effective affine divisors of degree six.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import random
from collections import Counter
from dataclasses import dataclass
from typing import Iterable


Point = tuple[int, int] | None
Polynomial = list[int]
Element = tuple[Polynomial, Polynomial]  # A(x) + B(x) y


def trim(poly: Polynomial) -> Polynomial:
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def poly_add(left: Polynomial, right: Polynomial, p: int) -> Polynomial:
    out = [0] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] = (out[index] + value) % p
    for index, value in enumerate(right):
        out[index] = (out[index] + value) % p
    return trim(out)


def poly_scale(poly: Polynomial, scalar: int, p: int) -> Polynomial:
    return trim([(scalar * value) % p for value in poly])


def poly_mul(left: Polynomial, right: Polynomial, p: int) -> Polynomial:
    if not left or not right:
        return []
    out = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] = (out[i + j] + a * b) % p
    return trim(out)


def poly_derivative(poly: Polynomial, p: int) -> Polynomial:
    return trim([(index * poly[index]) % p for index in range(1, len(poly))])


def poly_eval(poly: Polynomial, x: int, p: int) -> int:
    value = 0
    for coefficient in reversed(poly):
        value = (value * x + coefficient) % p
    return value


@dataclass(frozen=True)
class Curve:
    p: int
    a: int
    b: int

    def __post_init__(self) -> None:
        if self.p <= 5:
            raise ValueError("Hermite controls require characteristic p > 5")
        if (4 * self.a**3 + 27 * self.b**2) % self.p == 0:
            raise ValueError("singular short-Weierstrass curve")

    def rhs(self, x: int) -> int:
        return (x**3 + self.a * x + self.b) % self.p

    def affine_points(self) -> list[tuple[int, int]]:
        return [
            (x, y)
            for x in range(self.p)
            for y in range(self.p)
            if y * y % self.p == self.rhs(x)
        ]

    def neg(self, point: Point) -> Point:
        if point is None:
            return None
        return (point[0], (-point[1]) % self.p)

    def add(self, left: Point, right: Point) -> Point:
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 == x2 and (y1 + y2) % self.p == 0:
            return None
        if left == right:
            slope = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, self.p)
        else:
            slope = (y2 - y1) * pow((x2 - x1) % self.p, -1, self.p)
        slope %= self.p
        x3 = (slope * slope - x1 - x2) % self.p
        y3 = (slope * (x1 - x3) - y1) % self.p
        return (x3, y3)

    def mul(self, scalar: int, point: Point) -> Point:
        if scalar < 0:
            return self.mul(-scalar, self.neg(point))
        result = None
        addend = point
        while scalar:
            if scalar & 1:
                result = self.add(result, addend)
            addend = self.add(addend, addend)
            scalar >>= 1
        return result

    def sum(self, points: Iterable[Point]) -> Point:
        total = None
        for point in points:
            total = self.add(total, point)
        return total

    def tangent_vector(self, point: tuple[int, int]) -> tuple[int, int]:
        x, y = point
        return ((2 * y) % self.p, (3 * x * x + self.a) % self.p)


def tangent_derivative(curve: Curve, element: Element) -> Element:
    """Apply D=2y*d/dx+(3x^2+a)*d/dy in Fp[x,y]/(y^2-f)."""

    a_poly, b_poly = element
    p = curve.p
    cubic = [curve.b % p, curve.a % p, 0, 1]
    cubic_prime = [curve.a % p, 0, 3 % p]
    new_a = poly_add(
        poly_scale(poly_mul(cubic, poly_derivative(b_poly, p), p), 2, p),
        poly_mul(cubic_prime, b_poly, p),
        p,
    )
    new_b = poly_scale(poly_derivative(a_poly, p), 2, p)
    return (new_a, new_b)


BASIS_L6: tuple[Element, ...] = (
    ([1], []),
    ([0, 1], []),
    ([], [1]),
    ([0, 0, 1], []),
    ([], [0, 1]),
    ([0, 0, 0, 1], []),
)


def derivative_table(curve: Curve) -> list[list[Element]]:
    table: list[list[Element]] = []
    for basis_element in BASIS_L6:
        column = [basis_element]
        for _ in range(5):
            column.append(tangent_derivative(curve, column[-1]))
        table.append(column)
    return table


def evaluate_element(curve: Curve, element: Element, point: tuple[int, int]) -> int:
    x, y = point
    return (
        poly_eval(element[0], x, curve.p)
        + y * poly_eval(element[1], x, curve.p)
    ) % curve.p


def jet_row(
    curve: Curve,
    table: list[list[Element]],
    point: tuple[int, int],
    order: int,
) -> list[int]:
    factorial_inverse = pow(math.factorial(order), -1, curve.p)
    return [
        factorial_inverse * evaluate_element(curve, column[order], point)
        % curve.p
        for column in table
    ]


def determinant(matrix: list[list[int]], p: int) -> int:
    if not matrix:
        return 1
    work = [[entry % p for entry in row] for row in matrix]
    rows = len(work)
    columns = len(work[0])
    if rows != columns or any(len(row) != columns for row in work):
        raise ValueError("determinant requires a square matrix")
    result = 1
    for column in range(columns):
        pivot = next((row for row in range(column, rows) if work[row][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            result = -result
        pivot_value = work[column][column]
        result = result * pivot_value % p
        inverse = pow(pivot_value, -1, p)
        for row in range(column + 1, rows):
            if work[row][column] == 0:
                continue
            factor = work[row][column] * inverse % p
            for index in range(column, columns):
                work[row][index] = (work[row][index] - factor * work[column][index]) % p
    return result % p


def multiplicities(points: Iterable[tuple[int, int]]) -> list[tuple[tuple[int, int], int]]:
    return sorted(Counter(points).items())


def hermite_matrix(
    curve: Curve,
    table: list[list[Element]],
    points: list[tuple[int, int]],
) -> list[list[int]]:
    if len(points) != 6:
        raise ValueError("L(6O) control requires an effective divisor of degree six")
    rows: list[list[int]] = []
    for point, count in multiplicities(points):
        rows.extend(jet_row(curve, table, point, order) for order in range(count))
    if len(rows) != 6:
        raise AssertionError(len(rows))
    return rows


def integer_partitions(total: int, maximum: int | None = None) -> list[tuple[int, ...]]:
    if total == 0:
        return [()]
    if maximum is None:
        maximum = total
    out = []
    for first in range(min(total, maximum), 0, -1):
        for rest in integer_partitions(total - first, first):
            out.append((first,) + rest)
    return out


def weighted_sum(
    curve: Curve,
    support: list[tuple[int, int]],
    weights: list[int],
) -> Point:
    return curve.sum(curve.mul(weight, point) for point, weight in zip(support, weights))


def find_positive_divisor(
    curve: Curve,
    pattern: tuple[int, ...],
    seed: int,
) -> tuple[list[tuple[int, int]], list[int]] | None:
    points = curve.affine_points()
    if len(pattern) == 1:
        for point in points:
            if curve.mul(pattern[0], point) is None:
                return ([point], [pattern[0]])
        return None

    if 1 in pattern:
        weights = list(pattern)
        weights.remove(1)
        rng = random.Random(seed)
        for _ in range(50_000):
            chosen = rng.sample(points, len(weights))
            subtotal = weighted_sum(curve, chosen, weights)
            last = curve.neg(subtotal)
            if last is not None and last not in chosen:
                support = chosen + [last]
                full_weights = weights + [1]
                if weighted_sum(curve, support, full_weights) is None:
                    return (support, full_weights)
        return None

    # The only degree-six partitions without a 1 have at most three parts.
    for support in itertools.permutations(points, len(pattern)):
        if weighted_sum(curve, list(support), list(pattern)) is None:
            return (list(support), list(pattern))
    return None


def expanded_points(
    support: list[tuple[int, int]], weights: list[int]
) -> list[tuple[int, int]]:
    return [point for point, weight in zip(support, weights) for _ in range(weight)]


def matrix_mutation_is_sensitive(matrix: list[list[int]], p: int) -> bool:
    if determinant(matrix, p) != 0:
        return False
    for row in range(6):
        for column in range(6):
            mutated = [values[:] for values in matrix]
            mutated[row][column] = (mutated[row][column] + 1) % p
            if determinant(mutated, p) != 0:
                return True
    return False


def divisor_mutation(
    curve: Curve,
    table: list[list[Element]],
    leaves: list[tuple[int, int]],
    target: tuple[int, int],
) -> bool:
    for index in range(len(leaves)):
        for replacement in curve.affine_points():
            if replacement == leaves[index]:
                continue
            mutated = leaves[:]
            mutated[index] = replacement
            if curve.sum(mutated) == target:
                continue
            combined = mutated + [curve.neg(target)]
            if determinant(hermite_matrix(curve, table, combined), curve.p) != 0:
                return True
    return False


CURVES = (
    Curve(11, 10, 0),  # y^2=x^3-x; three rational two-torsion points
    Curve(13, 2, 3),
    Curve(17, 0, 1),   # includes (-1,0)
    Curve(19, 2, 2),
)


def run(random_cases_per_curve: int) -> dict[str, object]:
    partitions = integer_partitions(6)
    if len(partitions) != 11:
        raise AssertionError(partitions)

    curve_rows = []
    positive_by_pattern: dict[str, dict[str, object]] = {}
    total_positive_target_controls = 0
    total_mutation_controls = 0
    total_matrix_mutations = 0

    for curve_index, curve in enumerate(CURVES):
        points = curve.affine_points()
        table = derivative_table(curve)
        tangent_nonzero = 0
        two_torsion = 0
        for point in points:
            dx, dy = curve.tangent_vector(point)
            if dx == 0 and dy == 0:
                raise AssertionError((curve, point, "zero tangent derivation"))
            tangent_nonzero += 1
            if point[1] == 0:
                two_torsion += 1
                if dx != 0 or dy == 0:
                    raise AssertionError((curve, point, dx, dy))

        random_positive = 0
        random_negative = 0
        random_target_collisions = 0
        random_two_torsion_cases = 0
        seen_patterns: Counter[tuple[int, ...]] = Counter()
        rng = random.Random(0xA5_20261129 + curve_index)
        for _ in range(random_cases_per_curve):
            leaves = [rng.choice(points) for _ in range(5)]
            target = rng.choice(points)
            target_negative = curve.neg(target)
            combined = leaves + [target_negative]
            matrix = hermite_matrix(curve, table, combined)
            det = determinant(matrix, curve.p)
            is_solution = curve.sum(leaves) == target
            if (det == 0) != is_solution:
                raise AssertionError(
                    {
                        "curve": (curve.p, curve.a, curve.b),
                        "leaves": leaves,
                        "target": target,
                        "det": det,
                        "sum": curve.sum(leaves),
                    }
                )
            if is_solution:
                random_positive += 1
            else:
                random_negative += 1
            if target_negative in leaves:
                random_target_collisions += 1
            if any(point[1] == 0 for point in combined):
                random_two_torsion_cases += 1
            seen_patterns[tuple(sorted(Counter(combined).values(), reverse=True))] += 1

        curve_rows.append(
            {
                "p": curve.p,
                "a": curve.a,
                "b": curve.b,
                "affine_points": len(points),
                "group_order": len(points) + 1,
                "tangent_nonzero_checks": tangent_nonzero,
                "rational_two_torsion_points": two_torsion,
                "random_cases": random_cases_per_curve,
                "random_positive": random_positive,
                "random_negative": random_negative,
                "random_target_collisions": random_target_collisions,
                "random_two_torsion_cases": random_two_torsion_cases,
                "random_patterns": {
                    "+".join(map(str, pattern)): count
                    for pattern, count in sorted(seen_patterns.items(), reverse=True)
                },
            }
        )

    # Find and check at least one positive divisor for every partition of six.
    for pattern_index, pattern in enumerate(partitions):
        fixture = None
        fixture_curve = None
        for curve_index, curve in enumerate(CURVES):
            candidate = find_positive_divisor(
                curve, pattern, 0xA5_600000 + 100 * pattern_index + curve_index
            )
            if candidate is not None:
                fixture = candidate
                fixture_curve = curve
                break
        if fixture is None or fixture_curve is None:
            raise AssertionError(("missing positive partition", pattern))

        support, weights = fixture
        points = expanded_points(support, weights)
        table = derivative_table(fixture_curve)
        matrix = hermite_matrix(fixture_curve, table, points)
        if weighted_sum(fixture_curve, support, weights) is not None:
            raise AssertionError((pattern, support, weights, "nonzero weighted sum"))
        if determinant(matrix, fixture_curve.p) != 0:
            raise AssertionError((pattern, support, weights, "nonzero determinant"))
        if not matrix_mutation_is_sensitive(matrix, fixture_curve.p):
            raise AssertionError((pattern, "matrix mutation not detected"))
        total_matrix_mutations += 1

        # Designate each support point in turn as the -T occurrence.  Removing
        # one occurrence leaves exactly five leaves, including target/leaf
        # collisions whenever that support multiplicity exceeds one.
        target_controls = 0
        divisor_mutations = 0
        for support_index, target_negative in enumerate(support):
            leaves = points[:]
            leaves.remove(target_negative)
            target = fixture_curve.neg(target_negative)
            if fixture_curve.sum(leaves) != target:
                raise AssertionError((pattern, leaves, target))
            combined = leaves + [target_negative]
            if determinant(hermite_matrix(fixture_curve, table, combined), fixture_curve.p):
                raise AssertionError((pattern, "target-mapped determinant"))
            target_controls += 1
            total_positive_target_controls += 1
            if not divisor_mutation(fixture_curve, table, leaves, target):
                raise AssertionError((pattern, "divisor mutation not detected"))
            divisor_mutations += 1
            total_mutation_controls += 1

        key = "+".join(map(str, pattern))
        positive_by_pattern[key] = {
            "curve": {
                "p": fixture_curve.p,
                "a": fixture_curve.a,
                "b": fixture_curve.b,
            },
            "support": [list(point) for point in support],
            "weights": weights,
            "includes_two_torsion": any(point[1] == 0 for point in support),
            "positive_target_controls": target_controls,
            "divisor_mutation_controls": divisor_mutations,
            "matrix_mutation_control": True,
        }

    return {
        "schema": "a5-hermite-jet-desk-check/v1",
        "scope": "producer-local deterministic finite-field desk check; pcc:unverified",
        "hypotheses": {
            "model": "short Weierstrass y^2=x^3+a*x+b",
            "characteristic": "prime p>5",
            "divisor": "effective affine degree six; target T affine and nonzero",
            "basis_L6": ["1", "x", "y", "x^2", "x*y", "x^3"],
            "derivation": "D=2*y*d/dx+(3*x^2+a)*d/dy",
            "jet_orders": "0 through multiplicity-1, at most 5",
        },
        "partition_count": len(partitions),
        "partitions": [list(pattern) for pattern in partitions],
        "positive_by_pattern": positive_by_pattern,
        "positive_target_controls": total_positive_target_controls,
        "divisor_mutation_controls": total_mutation_controls,
        "matrix_mutation_controls": total_matrix_mutations,
        "curves": curve_rows,
        "totals": {
            "curves": len(CURVES),
            "random_cases": len(CURVES) * random_cases_per_curve,
            "random_positive": sum(row["random_positive"] for row in curve_rows),
            "random_negative": sum(row["random_negative"] for row in curve_rows),
            "random_target_collisions": sum(
                row["random_target_collisions"] for row in curve_rows
            ),
            "random_two_torsion_cases": sum(
                row["random_two_torsion_cases"] for row in curve_rows
            ),
            "tangent_nonzero_checks": sum(
                row["tangent_nonzero_checks"] for row in curve_rows
            ),
        },
        "verdict": "PASS",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--random-cases-per-curve", type=int, default=2000)
    args = parser.parse_args()
    print(json.dumps(run(args.random_cases_per_curve), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
