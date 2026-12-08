"""Recover bounded-multiplicity six-sum witnesses from static 1+5 marginals.

Run: python3 m61_static_grid_witness_toy.py
The five-sum count dictionaries here are exhaustive, so this proves only that
the *static count values* contain enough witness information at low count.
"""

from collections import defaultdict
from itertools import combinations

from m61_curve_controls import add, interval_points, neg


P = 131071
B = 12


def dp(columns, degree):
    states = [{None: 1}] + [{} for _ in range(degree)]
    for point in columns:
        for k in range(degree, 0, -1):
            updated = defaultdict(int, states[k])
            for earlier, count in states[k - 1].items():
                updated[add(earlier, point, P)] += count
                updated[add(earlier, neg(point, P), P)] += count
            states[k] = dict(updated)
    return states


def recover(target, columns, leaveouts, expected):
    positive = []
    multiplicity_sum = 0
    for i, point in enumerate(columns):
        for sign in (-1, 1):
            signed = point if sign == 1 else neg(point, P)
            residual = add(target, neg(signed, P), P)
            count = leaveouts[i][5].get(residual, 0)
            multiplicity_sum += count
            if count:
                positive.append((i, sign, count))
    assert multiplicity_sum == 6 * expected
    assert len(positive) <= 6 * expected
    if expected == 1:
        assert len(positive) == 6 and all(count == 1 for _, _, count in positive)
    verified = []
    tested = 0
    for labels in combinations(positive, 6):
        if len({i for i, _, _ in labels}) != 6:
            continue
        tested += 1
        total = None
        for i, sign, _ in labels:
            point = columns[i]
            total = add(total, point if sign == 1 else neg(point, P), P)
        if total == target:
            verified.append(tuple((i, sign) for i, sign, _ in labels))
    assert len(verified) == expected
    return len(positive), tested, verified


def main():
    columns = [(x, y) for x, y in interval_points(P, 24) if y <= P // 2]
    assert len(columns) == B
    full = dp(columns, 6)
    leaveouts = [dp(columns[:i] + columns[i + 1 :], 5) for i in range(B)]
    by_count = defaultdict(list)
    for point, count in full[6].items():
        if point is not None:
            by_count[count].append(point)
    print("toy_p", P, "columns", B,
          "six_signed_tuples", 64 * len(list(combinations(range(B), 6))),
          "distinct_nonzero_six_targets", sum(map(len, by_count.values())))
    print("targets_with_exactly_one_witness", len(by_count[1]),
          "targets_with_exactly_two_witnesses", len(by_count[2]))
    for expected in (1, 2):
        assert by_count[expected]
        target = sorted(by_count[expected])[0]
        positive, tested, verified = recover(target, columns, leaveouts, expected)
        print("target_count", expected, "target", target,
              "positive_signed_first_leaf_labels", positive,
              "candidate_six_subsets_checked", tested,
              "verified_witnesses", len(verified), "all_match", True)


if __name__ == "__main__":
    main()
