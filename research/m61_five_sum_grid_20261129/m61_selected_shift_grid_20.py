"""Selected M61 exact 1+5 residual-grid expansion with column exclusion.

Run: python3 m61_selected_shift_grid_20.py
Only a 20-column/20-target finite control; it tests materialized-grid size,
not a lower bound on an implicit coefficient circuit.
"""

import random
from itertools import combinations, product

from m61_curve_controls import add, interval_points, neg, sqrt_mod


P = (1 << 61) - 1


def random_curve_point(p, rng):
    while True:
        x = rng.randrange(p)
        y = sqrt_mod(x * x * x - 3 * x + 40, p)
        if y is not None:
            return x, y if rng.randrange(2) else -y % p


def scalar(point, n):
    result = None
    while n:
        if n & 1:
            result = add(result, point, P)
        point = add(point, point, P)
        n >>= 1
    return result


def main():
    n = k = 20
    raw = [(x, y) for x, y in interval_points(P, 3500) if y <= P // 2][:n]
    base = [scalar(point, 7) for point in raw]
    assert all(point is not None for point in base)
    rng = random.Random(20261129)
    while True:
        generator = scalar(random_curve_point(P, rng), 7)
        if generator is not None and generator[0] not in {point[0] for point in base}:
            break
    targets = [scalar(generator, j + 17) for j in range(k)]
    assert all(point is not None for point in targets)
    assert len(set(targets)) == k
    first = {}
    for j, target in enumerate(targets):
        for i, point in enumerate(base):
            for sign in (-1, 1):
                leaf = point if sign == 1 else neg(point, P)
                residual = add(target, neg(leaf, P), P)
                assert residual is not None
                first.setdefault(residual[0], []).append((j, i, sign))
    pair_sums = []
    for i, h in combinations(range(n), 2):
        for sign_i, sign_h in product((-1, 1), repeat=2):
            left = base[i] if sign_i == 1 else neg(base[i], P)
            right = base[h] if sign_h == 1 else neg(base[h], P)
            pair_sums.append((i, h, sign_i, sign_h, add(left, right, P)))
    second = {}
    for j, target in enumerate(targets):
        for i, h, si, sh, pair in pair_sums:
            residual = add(target, neg(pair, P), P)
            assert residual is not None
            second.setdefault(residual[0], []).append((j, i, h, si, sh))
    first_total = 2 * n * k
    second_total = 4 * k * n * (n - 1) // 2
    assert sum(map(len, first.values())) == first_total
    assert sum(map(len, second.values())) == second_total
    print("p", P, "base_columns", n, "targets", k)
    print("first_residual_candidates", first_total,
          "distinct_x", len(first), "x_collision_classes", sum(len(v) > 1 for v in first.values()))
    print("second_distinct_column_candidates", second_total,
          "distinct_x", len(second), "x_collision_classes", sum(len(v) > 1 for v in second.values()))
    print("explicit_expansion_ratio", f"{second_total / first_total:.3f}")


if __name__ == "__main__":
    main()
