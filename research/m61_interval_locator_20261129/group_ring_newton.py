"""Exact selected-E40 group-ring/Newton control for five-sum incidence.

Run: python3 m61_interval_group_ring_newton.py
This verifies a small arithmetic circuit for the five-sum group-ring element,
but does not give fast coefficient extraction at arbitrary target points.
"""

from collections import defaultdict
from itertools import combinations
from math import comb

from curve_ops import add, interval_points, neg

P = (1 << 61) - 1
B = 8


def cleaned(values):
    return {point: value for point, value in values.items() if value}


def convolution(left, right):
    result = defaultdict(int)
    for p1, c1 in left.items():
        for p2, c2 in right.items():
            result[add(p1, p2, P)] += c1 * c2
    return cleaned(result), len(left) * len(right)


def direct_dp(columns, degree):
    states = [{None: 1}] + [{} for _ in range(degree)]
    operations = 0
    for point in columns:
        for k in range(degree, 0, -1):
            if not states[k - 1]:
                continue
            updated = defaultdict(int, states[k])
            for earlier, count in states[k - 1].items():
                updated[add(earlier, point, P)] += count
                updated[add(earlier, neg(point, P), P)] += count
                operations += 2
            states[k] = cleaned(updated)
    return states, operations


def multiple(point, n):
    if n < 0:
        return neg(multiple(point, -n), P)
    value = None
    for _ in range(n):
        value = add(value, point, P)
    return value


def power_sum(columns, degree):
    """S_k=sum_i ([P_i]+[-P_i])^k in the integral group ring."""
    result = defaultdict(int)
    for point in columns:
        for ell in range(degree + 1):
            result[multiple(point, 2 * ell - degree)] += comb(degree, ell)
    return cleaned(result)


def newton_dp(columns, degree):
    states = [{None: 1}]
    powers = [None] + [power_sum(columns, k) for k in range(1, degree + 1)]
    convolution_pairs = 0
    for k in range(1, degree + 1):
        rhs = defaultdict(int)
        for j in range(1, k + 1):
            term, count = convolution(states[k - j], powers[j])
            convolution_pairs += count
            sign = 1 if j % 2 else -1
            for point, value in term.items():
                rhs[point] += sign * value
        assert all(value % k == 0 for value in rhs.values())
        states.append(cleaned({point: value // k for point, value in rhs.items()}))
    return states, convolution_pairs


def leave_one_out_from_full(states, point, degree):
    """Divide sum_k e_k z^k by 1+z([P]+[-P]) coefficientwise."""
    leaveout = [{None: 1}]
    shift = {point: 1, neg(point, P): 1}
    for k in range(1, degree + 1):
        product, _ = convolution(leaveout[k - 1], shift)
        values = defaultdict(int, states[k])
        for target, count in product.items():
            values[target] -= count
        leaveout.append(cleaned(values))
    return leaveout


def main():
    columns = [(x, y) for x, y in interval_points(P, 40) if y <= P // 2][:B]
    assert len(columns) == B and len({x for x, _ in columns}) == B
    direct, direct_ops = direct_dp(columns, 6)
    via_newton, conv_pairs = newton_dp(columns, 5)
    assert direct[:6] == via_newton
    print("selected_p", P, "columns", B, "B_squared", B * B)
    print("direct_support_by_degree", [len(part) for part in direct])
    print("direct_group_additions", direct_ops,
          "newton_group_ring_convolution_pairs", conv_pairs,
          "newton_exact_match", True)

    leaveouts = []
    for i, point in enumerate(columns):
        from_division = leave_one_out_from_full(direct, point, 5)
        brute, _ = direct_dp(columns[:i] + columns[i + 1 :], 5)
        assert from_division == brute
        leaveouts.append(from_division[5])
    print("leave_one_out_division_checks", B, "all_match", True)

    # A planted six-tuple guarantees a positive target in this short progression.
    planted = None
    for point in columns[:6]:
        planted = add(planted, point, P)
    targets = [add(planted, multiple(columns[6], j), P) for j in range(B)]
    true_grid_hits = 0
    common_grid_hits = 0
    for target in targets:
        true_at_target = 0
        for i, point in enumerate(columns):
            for leaf in (point, neg(point, P)):
                residual = add(target, neg(leaf, P), P)
                true_at_target += leaveouts[i].get(residual, 0)
                common_grid_hits += direct[5].get(residual, 0)
        assert true_at_target == 6 * direct[6].get(target, 0)
        true_grid_hits += true_at_target
    print("target_grid_size_with_multiplicity", 2 * B * B,
          "true_leaveout_tuple_hits", true_grid_hits,
          "common_five_sum_tuple_hits", common_grid_hits,
          "six_tuple_hits", sum(direct[6].get(t, 0) for t in targets))

    false_example = None
    for i in range(B):
        others = [j for j in range(B) if j != i]
        for subset in combinations(others, 4):
            residual = columns[i]
            for j in subset:
                residual = add(residual, columns[j], P)
            if direct[5].get(residual, 0) and not leaveouts[i].get(residual, 0):
                false_example = (i, subset, residual, direct[5][residual])
                break
        if false_example:
            break
    assert false_example is not None
    print("shared_D5_repeated_column_false_hit", false_example)


if __name__ == "__main__":
    main()
