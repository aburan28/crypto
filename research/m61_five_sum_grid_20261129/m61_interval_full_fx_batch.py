"""Full F_X and pair-resultant multipoint evaluation on a first residual grid.

The toy polynomial arithmetic is deliberately simple, so timings do not model
fast multiplication. The product/remainder tree is the standard batched
evaluation algorithm. Every reported hit is checked with curve addition and
column provenance. No five-point locator is claimed.
"""

from itertools import combinations, product
from math import comb
from random import Random

from m61_curve_controls import add, interval_points, neg, random_curve_point

p = 131071
bound = 24
base_signed = interval_points(p, bound)
columns = [(x, min(y, -y % p)) for x, y in base_signed if y <= p // 2]
B = len(columns)
assert B == 12 and len(base_signed) == 2 * B


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mul_poly(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = (out[i + j] + ai * bj) % p
    return trim(out)


def rem_poly(a, divisor):
    out = a[:]
    degree = len(divisor) - 1
    assert divisor[-1] == 1
    while len(out) >= len(divisor):
        value = out[-1]
        shift = len(out) - len(divisor)
        if value:
            for j in range(degree):
                out[shift + j] = (out[shift + j] - value * divisor[j]) % p
        out.pop()
    return trim(out or [0])


def root_polynomial(roots):
    out = [1]
    for root in roots:
        out = mul_poly(out, [-root % p, 1])
    return out


def eval_direct(a, x):
    value = 0
    for coefficient in reversed(a):
        value = (value * x + coefficient) % p
    return value


def multipoint(a, xs):
    leaves = [[-x % p, 1] for x in xs]
    levels = [leaves]
    while len(levels[-1]) > 1:
        prev = levels[-1]
        levels.append([mul_poly(prev[i], prev[i + 1]) if i + 1 < len(prev) else prev[i] for i in range(0, len(prev), 2)])
    remainders = [rem_poly(a, levels[-1][0])]
    for level in range(len(levels) - 2, -1, -1):
        next_remainders = []
        for i, parent_remainder in enumerate(remainders):
            for child in (2 * i, 2 * i + 1):
                if child < len(levels[level]):
                    next_remainders.append(rem_poly(parent_remainder, levels[level][child]))
        remainders = next_remainders
    return [value[0] for value in remainders]


F_X = root_polynomial(list(range(bound)))
F_lift = root_polynomial([point[0] for point in columns])
assert len(F_X) - 1 == bound and len(F_lift) - 1 == B
column_by_x = {point[0]: point for point in columns}
pair_by_x = {}
pair_points = []
for i, j in combinations(range(B), 2):
    for sign_i, sign_j in product((1, -1), repeat=2):
        left = columns[i] if sign_i == 1 else neg(columns[i], p)
        right = columns[j] if sign_j == 1 else neg(columns[j], p)
        value = add(left, right, p)
        assert value is not None
        pair_points.append(value)
        pair_by_x.setdefault(value[0], []).append((value, i, j, sign_i, sign_j))
pair_xs = sorted(pair_by_x)
assert len(pair_points) == 4 * comb(B, 2) and len(pair_xs) == 2 * comb(B, 2)
F_2 = root_polynomial(pair_xs)

rng = Random(20261129)
targets = []
for triple in ((0, 1, 2), (2, 3, 4), (4, 5, 6)):
    target = None
    for i in triple:
        target = add(target, columns[i], p)
    targets.append(target)
repeated = add(add(columns[0], columns[0], p), columns[1], p)
targets.append(repeated)
while len(targets) < B:
    target = random_curve_point(p, rng)
    if target is not None:
        targets.append(target)

residuals = []
for target_index, target in enumerate(targets):
    for first_index, first in enumerate(columns):
        for first_sign in (1, -1):
            signed_first = first if first_sign == 1 else neg(first, p)
            residual = add(target, neg(signed_first, p), p)
            assert residual is not None
            residuals.append((target_index, first_index, first_sign, residual))

abscissae = [entry[3][0] for entry in residuals]
one_values = multipoint(F_X, abscissae)
lift_values = multipoint(F_lift, abscissae)
two_values = multipoint(F_2, abscissae)
assert one_values == [eval_direct(F_X, x) for x in abscissae]
assert lift_values == [eval_direct(F_lift, x) for x in abscissae]
assert [value == 0 for value in one_values] == [value == 0 for value in lift_values]
assert two_values == [eval_direct(F_2, x) for x in abscissae]

one_hits = 0
two_hits = 0
valid_three_rows = 0
reused_first_column = 0
for (target_index, first_index, first_sign, residual), one_value, two_value in zip(residuals, one_values, two_values):
    if one_value == 0:
        one_hits += 1
        point = column_by_x[residual[0]]
        assert residual in (point, neg(point, p))
    if two_value == 0:
        two_hits += 1
        witnesses = [item for item in pair_by_x[residual[0]] if item[0] == residual]
        assert witnesses
        for _, i, j, sign_i, sign_j in witnesses:
            if first_index in (i, j):
                reused_first_column += 1
            else:
                left = columns[first_index] if first_sign == 1 else neg(columns[first_index], p)
                right_i = columns[i] if sign_i == 1 else neg(columns[i], p)
                right_j = columns[j] if sign_j == 1 else neg(columns[j], p)
                assert add(add(left, right_i, p), right_j, p) == targets[target_index]
                valid_three_rows += 1

print("toy_p", p, "interval_bound", bound, "columns", B, "targets", len(targets), "first_residuals", len(residuals))
print("full_F_X_degree", len(F_X) - 1, "rational_lift_factor_degree", len(F_lift) - 1, "pair_x_eliminant_degree", len(F_2) - 1, "pair_signed_tuples", len(pair_points))
print("product_remainder_tree_matches_direct", True, "one_point_hits", one_hits, "two_point_residual_hits", two_hits, "valid_distinct_three_rows", valid_three_rows, "reused_first_column_witnesses", reused_first_column)
print("nominal_five_sum_x_eliminant_degree", 16 * comb(B, 5), "first_grid_size", len(residuals), "second_grid_distinct_column_candidate_count", 4 * len(targets) * comb(B, 2))
