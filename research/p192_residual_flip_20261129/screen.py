#!/usr/bin/env python3
"""Frozen two-line residual cancellation diagnostic for the P-192 quartic."""

import json
import resource
import time
from collections import Counter

P = 0xfffffffffffffffffffffffffffffffeffffffffffffffff
R = 0xffffffffffffffffffffffff99def836146bc9b1b4d22831
B = 0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1
X_LIMIT = 10_000
PAIR_LIMIT = 10_000


def inv(value):
    assert value % P
    return pow(value, P - 2, P)


def sqrt(value):
    value %= P
    root = pow(value, (P + 1) // 4, P)
    return root if root * root % P == value else None


def rhs(x):
    return (x * x * x - 3 * x + B) % P


def fourth_root(value):
    y = sqrt(value)
    if y is None:
        return None
    v = sqrt(y)
    if v is None:
        v = sqrt(-y)
    assert v is not None and pow(v, 4, P) == value
    return v


def divide_root(coefficients, root):
    quotient = [0] * (len(coefficients) - 1)
    quotient[-1] = coefficients[-1]
    for i in range(len(quotient) - 2, -1, -1):
        quotient[i] = (coefficients[i + 1] + root * quotient[i + 1]) % P
    assert (coefficients[0] + root * quotient[0]) % P == 0
    return quotient


def elliptic_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if x1 == x2:
        slope = ((3 * x1 * x1 - 3) * inv(2 * y1 % P)) % P
    else:
        slope = ((y2 - y1) * inv((x2 - x1) % P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return (x3, (slope * (x1 - x3) - y1) % P)


def image(point):
    x, v = point
    assert pow(v, 4, P) == rhs(x)
    return x, v * v % P


def sum_points(points):
    total = None
    for point in points:
        total = elliptic_add(total, point)
    return total


def section(left, right, counts, label):
    x1, v1 = left
    x2, v2 = right
    if x1 == x2:
        counts[label + "_same_x"] += 1
        return None
    m = (v2 - v1) * inv((x2 - x1) % P) % P
    if m == 0:
        counts[label + "_horizontal"] += 1
        return None
    t = (v1 - m * x1) % P
    m2, t2 = m * m % P, t * t % P
    coefficients = [
        (B - t2 * t2) % P,
        (-3 - 4 * m * t2 * t) % P,
        (-6 * m2 * t2) % P,
        (1 - 4 * m2 * m * t) % P,
        (-m2 * m2) % P,
    ]
    quadratic = divide_root(divide_root(coefficients, x1), x2)
    disc = (quadratic[1] ** 2 - 4 * quadratic[2] * quadratic[0]) % P
    root = sqrt(disc)
    if root is None:
        counts[label + "_nonsplit"] += 1
        return None
    if disc == 0:
        counts[label + "_repeated"] += 1
        return None
    denominator = inv(2 * quadratic[2] % P)
    x3 = (-quadratic[1] + root) * denominator % P
    x4 = (-quadratic[1] - root) * denominator % P
    if len({x1, x2, x3, x4}) != 4:
        counts[label + "_repeated"] += 1
        return None
    third, fourth = (x3, (m * x3 + t) % P), (x4, (m * x4 + t) % P)
    points = (left, right, third, fourth)
    assert sum_points(map(image, points)) is None
    counts[label + "_complete"] += 1
    return points


def rank(rows, order):
    basis = {}
    for row in rows:
        vector = {key: value % order for key, value in row.items() if value % order}
        while vector:
            pivot = min(vector)
            if pivot not in basis:
                factor = pow(vector[pivot], -1, order)
                basis[pivot] = {k: v * factor % order for k, v in vector.items()}
                break
            factor = vector[pivot]
            for key, value in basis[pivot].items():
                next_value = (vector.get(key, 0) - factor * value) % order
                if next_value:
                    vector[key] = next_value
                else:
                    vector.pop(key, None)
    return len(basis)


def main():
    started = time.perf_counter()
    assert P == 6277101735386680763835789423207666416083908700390324961279
    assert R == 6277101735386680763835789423176059013767194773182842284081
    assert P % 4 == 3
    counts = Counter()
    lifts = []
    for x in range(X_LIMIT):
        v = fourth_root(rhs(x))
        if v is not None:
            counts["factor_base_abscissae"] += 1
            lifts.append((x, v))
            if v:
                lifts.append((x, -v % P))
    base = {image(point) for point in lifts}
    assert len(base) == counts["factor_base_abscissae"]
    seen_original, seen_two_line = set(), set()
    closed_rows = []
    all_rows = []
    for gap in range(1, len(lifts)):
        for i in range(len(lifts) - gap):
            if counts["candidate_pairs"] == PAIR_LIMIT:
                break
            left, right = lifts[i], lifts[i + gap]
            if left[0] == right[0]:
                continue
            counts["candidate_pairs"] += 1
            first = section(left, right, counts, "original")
            if first is None:
                continue
            original_key = tuple(sorted(map(image, first)))
            if original_key in seen_original:
                counts["duplicate_original_rows"] += 1
                continue
            seen_original.add(original_key)
            a, b, r, s = first
            counts["alternate_candidates"] += 1
            second = section(r, (s[0], -s[1] % P), counts, "alternate")
            if second is None:
                continue
            _, _, u, v = second
            ia, ib, iu, iv = image(a), image(b), image(u), image(v)
            assert sum_points((ia, ib, (iu[0], -iu[1] % P), (iv[0], -iv[1] % P))) is None
            row = Counter((ia, ib))
            row.subtract((iu, iv))
            row = {key: value for key, value in row.items() if value}
            if not row:
                counts["zero_signed_rows"] += 1
                continue
            key = tuple(sorted(row.items()))
            if key in seen_two_line:
                counts["duplicate_two_line_rows"] += 1
                continue
            seen_two_line.add(key)
            all_rows.append(row)
            if iu in base and iv in base:
                counts["closed_rows"] += 1
                closed_rows.append(row)
            elif iu in base or iv in base:
                counts["one_new_residual"] += 1
            else:
                counts["two_new_residuals"] += 1
        if counts["candidate_pairs"] == PAIR_LIMIT:
            break
    frequencies = Counter()
    for row in all_rows:
        for point in row:
            if point not in base:
                frequencies[point] += 1
    private_rows = sum(
        any(point not in base and frequencies[point] == 1 for point in row)
        for row in all_rows
    )
    all_rank = rank(all_rows, R)
    closed_rank = rank(closed_rows, R)
    assert closed_rank + 1 < len(base), "unexpected rank gate: add full solver"
    result = {
        "curve": "NIST P-192; C: v^4=x^3-3x+b",
        "protocol": "10,000 x; 10,000 distinct-x seed pairs; residual deck flip",
        "counts": dict(sorted(counts.items())),
        "factor_base_columns": len(base),
        "unique_original_rows": len(seen_original),
        "unique_nonzero_two_line_rows": len(seen_two_line),
        "two_line_row_rank": all_rank,
        "off_base_columns": len(frequencies),
        "private_off_base_columns": sum(freq == 1 for freq in frequencies.values()),
        "rows_with_private_off_base_column": private_rows,
        "closed_rank": closed_rank,
        "rank_gate": False,
        "linear_algebra": "not reached: closed rank plus anchor below base columns",
        "target_descent": "not reached",
        "final_target_log_verification": "not reached",
        "signed_relation_checks": counts["alternate_complete"],
        "wall_seconds": round(time.perf_counter() - started, 6),
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "standing": "producer-side bounded diagnostic; no PCC or speedup claim",
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
