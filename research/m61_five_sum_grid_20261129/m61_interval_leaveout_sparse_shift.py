"""Exact constant-shift first-column exclusion in the 1+5 interval grid.

Run: python3 m61_interval_leaveout_sparse_shift.py
This verifies the 21-term shared-coefficient formula on selected E40/M61.
It does not compute those coefficients in O(1) time.
"""

from collections import defaultdict
from math import comb

from m61_curve_controls import add, direct_dp, interval_points, multiple, neg


P = (1 << 61) - 1
B = 8


def leaveout_via_sparse_shifts(states, point, degree):
    output = defaultdict(int)
    for m in range(degree + 1):
        sign = -1 if m % 2 else 1
        for h in range(m + 1):
            shift = multiple(point, 2 * h - m, P)
            factor = sign * comb(m, h)
            for target, count in states[degree - m].items():
                output[add(target, shift, P)] += factor * count
    return {point: count for point, count in output.items() if count}


def count_from_shared(states, point, target, first_sign):
    """e5^(-i)[Q-first_sign*Pi] using 21 shared e_k coefficient queries."""
    total = 0
    requests = []
    for m in range(6):
        for h in range(m + 1):
            shift = multiple(point, first_sign + 2 * h - m, P)
            query = add(target, neg(shift, P), P)
            requests.append((5 - m, query))
            total += (-1 if m % 2 else 1) * comb(m, h) * states[5 - m].get(query, 0)
    assert len(requests) == 21
    return total, requests


def main():
    columns = [(x, y) for x, y in interval_points(P, 40) if y <= P // 2][:B]
    assert len(columns) == B
    states, _ = direct_dp(columns, 6, P)
    leaveouts = []
    for i, point in enumerate(columns):
        direct, _ = direct_dp(columns[:i] + columns[i + 1 :], 5, P)
        sparse = leaveout_via_sparse_shifts(states, point, 5)
        assert sparse == direct[5]
        leaveouts.append(sparse)
    print("selected_p", P, "columns", B,
          "full_dictionary_leaveout_checks", B, "all_match", True)

    planted = None
    for point in columns[:6]:
        planted = add(planted, point, P)
    targets = [add(planted, multiple(columns[6], j, P), P) for j in range(B)]
    raw_requests = 0
    unique_requests = set()
    raw_high_arity_requests = 0
    unique_high_arity_requests = set()
    true_hits = 0
    for target in targets:
        for i, point in enumerate(columns):
            for first_sign in (-1, 1):
                residual = add(target, neg(multiple(point, first_sign, P), P), P)
                count, requests = count_from_shared(states, point, target, first_sign)
                assert count == leaveouts[i].get(residual, 0)
                raw_requests += len(requests)
                unique_requests.update(requests)
                high = [(degree, at) for degree, at in requests if degree >= 3]
                raw_high_arity_requests += len(high)
                unique_high_arity_requests.update(high)
                true_hits += count
    assert true_hits == 6 * sum(states[6].get(target, 0) for target in targets)
    shifts = {first_sign + 2 * h - m
              for first_sign in (-1, 1) for m in range(6) for h in range(m + 1)}
    assert shifts == set(range(-6, 7))
    print("target_grid_entries", 2 * B * B,
          "raw_shared_coefficient_requests", raw_requests,
          "distinct_degree_point_requests", len(unique_requests),
          "raw_arity_3_to_5_requests", raw_high_arity_requests,
          "distinct_arity_3_to_5_requests", len(unique_high_arity_requests),
          "integer_shift_range", (min(shifts), max(shifts)),
          "all_grid_counts_match", True)
    print("true_leaveout_tuple_hits", true_hits,
          "six_tuple_hits", sum(states[6].get(target, 0) for target in targets))


if __name__ == "__main__":
    main()
