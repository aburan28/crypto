"""Exact coordinate control for the rational part of full-interval F_X.

The input polynomial is F_X(T)=prod(T-a), 0 <= a < X.  Some roots do not
lift to E(F_p); the control measures the rational distinct-five subfactor of
the x-only eliminant.  It does not build the enormous resultant itself.
"""

from itertools import combinations, product
from math import comb, prod

from m61_curve_controls import add, interval_points, neg


P = (1 << 61) - 1


def control(bound):
    # This exact consecutive-root input is the *full* F_X, not its rational
    # subfactor.  Check its roots without paying for a coefficient expansion.
    roots = list(range(bound))
    assert len(roots) == bound and len(set(roots)) == bound
    columns = [(x, y) for x, y in interval_points(P, bound) if y <= P // 2]
    assert len({x for x, _ in columns}) == len(columns)
    b = len(columns)
    all_x = set()
    signed_sums = set()
    local_canonical_roots = 0
    infinity_tuples = 0
    for indices in combinations(range(b), 5):
        local_x = set()
        for signs in product((0, 1), repeat=5):
            q = None
            for i, sign in zip(indices, signs):
                q = add(q, columns[i] if sign else neg(columns[i], P), P)
            if q is None:
                infinity_tuples += 1
            else:
                local_x.add(q[0])
            signed_sums.add(q)
        # The 32 sign vectors pair under simultaneous negation and give
        # 16 roots of S_6(x_1,...,x_5,U) in the generic rational case.
        assert len(local_x) == 16, (bound, indices, len(local_x))
        local_canonical_roots += len(local_x)
        all_x.update(local_x)
    expected = 16 * comb(b, 5)
    assert not infinity_tuples
    assert local_canonical_roots == expected
    assert len(all_x) == expected
    assert len(signed_sums) == 2 * expected
    # Direct ordered resultant over all five rational roots has each
    # distinct tuple's S_6 factor 5! times, before diagonal terms.
    ordered_distinct_degree = 16 * prod(range(b - 4, b + 1))
    assert ordered_distinct_degree == 120 * expected
    print("X", bound, "F_X_degree", bound, "rational_B", b,
          "five_subsets", comb(b, 5), "rational_unordered_degree", expected,
          "rational_x_support", len(all_x),
          "ordered_distinct_degree", ordered_distinct_degree,
          "ordered_multiplicity", 120, "infinity_tuples", infinity_tuples)


if __name__ == "__main__":
    for X in (12, 15, 18):
        control(X)
