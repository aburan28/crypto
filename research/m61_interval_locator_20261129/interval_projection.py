"""Exact cofactor-7 projection census for E40 interval bases.

Run: python3 interval_projection.py 3500
Checks point coordinates, nonzero cofactor images, and distinct projected
prime-subgroup columns without using precomputed logs or point tables.
"""

import hashlib
import sys

from curve_ops import add, interval_points


P = (1 << 61) - 1
R = 329406144237565159


def scalar(point, n):
    result = None
    while n:
        if n & 1:
            result = add(result, point, P)
        point = add(point, point, P)
        n >>= 1
    return result


def main(bound):
    assert bound in (3500, 5000)
    canonical = [(x, y) for x, y in interval_points(P, bound) if y <= P // 2]
    assert len(canonical) == {3500: 1764, 5000: 2503}[bound]
    assert all(y * y % P == (x * x * x - 3 * x + 40) % P for x, y in canonical)
    projected = [scalar(point, 7) for point in canonical]
    assert all(point is not None for point in projected)
    assert all(y * y % P == (x * x * x - 3 * x + 40) % P for x, y in projected)
    assert len(set(projected)) == len(projected)
    assert len({point[0] for point in projected}) == len(projected)
    for index in (0, len(projected) // 2, len(projected) - 1):
        assert scalar(projected[index], R) is None
    digest = hashlib.sha256()
    for x, y in projected:
        digest.update(x.to_bytes(8, "big"))
        digest.update(y.to_bytes(8, "big"))
    print("p", P, "bound", bound, "raw_canonical_columns", len(canonical))
    print("projected_nonzero_distinct_points", len(set(projected)),
          "distinct_x_classes", len({point[0] for point in projected}))
    print("sample_prime_order_checks", 3, "all_pass", True)
    print("first_raw", canonical[0], "first_projected", projected[0])
    print("last_raw", canonical[-1], "last_projected", projected[-1])
    print("projected_coordinate_sha256", digest.hexdigest())


if __name__ == "__main__":
    assert len(sys.argv) <= 2
    main(int(sys.argv[1]) if len(sys.argv) == 2 else 3500)
