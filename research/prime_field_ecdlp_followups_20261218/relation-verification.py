"""Check and time verification of supplied synthetic point-addition witnesses."""

import argparse
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
from statistics import median
import sys
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools.sitegen.worked.arith import ec_add, ec_neg, ec_points


def affine_check(left, right, result, a, p):
    return ec_add(left, right, a, p) == result


def cleared_check(left, right, result, a, p):
    """Clear the addition denominators, assuming canonical on-curve points."""
    if left is None:
        return right == result
    if right is None:
        return left == result
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return result is None
    if result is None:
        return False
    x3, y3 = result
    if x1 == x2:
        numerator, denominator = 3 * x1 * x1 + a, 2 * y1
    else:
        numerator, denominator = y2 - y1, x2 - x1
    return (
        (numerator * numerator - (x1 + x2 + x3) * (denominator * denominator)) % p == 0
        and ((y3 + y1) * denominator - numerator * (x1 - x3)) % p == 0
    )


def collinear_check(left, right, result, a, p):
    """Check the chord when all abscissas differ and use the exact fallback otherwise."""
    if left is not None and right is not None and result is not None:
        x1, y1 = left
        x2, y2 = right
        x3, y3 = result
        if x1 != x2 and x1 != x3 and x2 != x3:
            return ((y2 - y1) * (x3 - x1) + (y3 + y1) * (x2 - x1)) % p == 0
    return cleared_check(left, right, result, a, p)


def on_curve(point, a, b, p):
    if point is None:
        return True
    x, y = point
    return 0 <= x < p and 0 <= y < p and (y * y - (x * x + a) * x - b) % p == 0


def check_membership(check, row, a, b, p):
    left, right, result = row
    return (
        on_curve(left, a, b, p)
        and on_curve(right, a, b, p)
        and on_curve(result, a, b, p)
        and check(left, right, result, a, p)
    )


CHECKS = (affine_check, cleared_check, collinear_check)


def certify_small_fields():
    """Exhaust every point triple on every smooth short model over F5, F7 and F11."""
    checked = accepted = 0
    for p in (5, 7, 11):
        for a, b in product(range(p), repeat=2):
            if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                continue
            points = [None, *ec_points(a, b, p)]
            for left, right in product(points, repeat=2):
                expected = ec_add(left, right, a, p)
                for result in points:
                    decision = result == expected
                    assert cleared_check(left, right, result, a, p) == decision
                    assert collinear_check(left, right, result, a, p) == decision
                    checked += 1
                    accepted += decision

    # Doubling when 2P is affine, and one repeated intersection of the chord.
    p, a, b = 17, 2, 2
    point = (0, 6)
    witness = (point, ec_neg(ec_add(point, point, a, p), p), ec_neg(point, p))
    assert all(check(*witness, a, p) for check in CHECKS)
    # Repeating the reflected result would make the unguarded determinant zero.
    p, a, b = 17, 0, 1
    witness = ((0, 1), (2, 3), (0, 16))
    assert all(on_curve(point, a, b, p) for point in witness)
    assert all(not check(*witness, a, p) for check in CHECKS)
    # This off-curve result lies on the reflected chord, so the bare test accepts it.
    witness = ((0, 1), (2, 3), (1, 15))
    assert collinear_check(*witness, a, p)
    assert all(not check_membership(check, witness, a, b, p) for check in CHECKS)
    # Reject noncanonical representatives even for coordinates with the right residue.
    witness = (None, (0, 1), (p, 1))
    assert all(not check_membership(check, witness, a, b, p) for check in CHECKS)
    print(f"exhaustive point triples={checked} correct relations={accepted}")


def fixture_points(rng, a, b, p):
    assert p % 4 == 3 and all(p % i for i in range(2, isqrt(p) + 1))
    assert (4 * a ** 3 + 27 * b ** 2) % p != 0
    points = set()
    while len(points) < 256:
        x = rng.randrange(p)
        rhs = (x * x * x + a * x + b) % p
        y = pow(rhs, (p + 1) // 4, p)
        if y * y % p == rhs:
            points.add((x, y if rng.randrange(2) else -y % p))
    return sorted(points)


def workloads(p, a, b, size):
    rng = Random(p)
    points = fixture_points(rng, a, b, p)
    ordinary, mixed, edge = [], [], []
    for i in range(size):
        while True:
            left, right = rng.sample(points, 2)
            result = ec_add(left, right, a, p)
            if result is not None and len({left[0], right[0], result[0]}) == 3:
                break
        ordinary.append((left, right, result))
        false_result = next(pt for pt in points if pt != result)
        mixed.append((left, right, result if i % 2 == 0 else false_result))
        double = ec_add(left, left, a, p)
        kind = i % 4
        if kind == 0:
            edge.append((None, left, left))
        elif kind == 1:
            edge.append((left, ec_neg(left, p), None))
        elif kind == 2:
            edge.append((left, left, double))
        else:
            edge.append((left, ec_neg(double, p), ec_neg(left, p)))
    for rows in (ordinary, mixed, edge):
        rng.shuffle(rows)
    return {"valid": ordinary, "half-false": mixed, "exceptional": edge}


def benchmark(p, a, b, size, repeats):
    for name, rows in workloads(p, a, b, size).items():
        expected = tuple(affine_check(*row, a, p) for row in rows)
        assert sum(expected) == (size // 2 if name == "half-false" else size)
        for check in CHECKS:
            assert tuple(check(*row, a, p) for row in rows) == expected
            assert tuple(check_membership(check, row, a, b, p) for row in rows) == expected
        for validate in (False, True):
            samples = {check: [] for check in CHECKS}
            for i in range(repeats):
                for check in CHECKS[i % 3:] + CHECKS[:i % 3]:
                    start = perf_counter_ns()
                    if validate:
                        accepted = sum(check_membership(check, row, a, b, p) for row in rows)
                    else:
                        accepted = sum(check(*row, a, p) for row in rows)
                    samples[check].append((perf_counter_ns() - start) / size)
                    assert accepted == sum(expected)
            direct, cleared, chord = (median(samples[check]) for check in CHECKS)
            baseline = min(direct, cleared)
            print(
                f"{p.bit_length():2} {name:11} {str(validate):5} "
                f"{direct:8.1f} {cleared:8.1f} {chord:8.1f} "
                f"{direct / chord:5.2f} {baseline / chord:5.2f}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checks-only", action="store_true", help="omit wall-clock timing")
    parser.add_argument("--rows", type=int, default=8192)
    parser.add_argument("--repeats", type=int, default=9)
    args = parser.parse_args()
    if args.rows < 2 or args.rows % 2 or args.repeats < 3:
        parser.error("--rows must be positive and even and --repeats must be at least three")
    certify_small_fields()
    if not args.checks_only:
        print("bits workload    check      affine  cleared    chord vs-affine vs-best")
        for p in (1019, 65519, 16777199, 2147483647):
            benchmark(p, 2, 3, args.rows, args.repeats)


if __name__ == "__main__":
    main()
