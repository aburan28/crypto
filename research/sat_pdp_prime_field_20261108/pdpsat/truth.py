"""Ground truth for the point decomposition problem, by exhaustive search.

Given R on E, a decomposition is a multiset of x-coordinates {x_1 <= ... <= x_m}
in [0, 2^ell) with signs s_i such that sum s_i * P_i = R, where P_i is the
point with abscissa x_i and the smaller y.  This module finds all of them by
brute force, so that a SAT encoding of the same problem can be checked for
soundness and completeness on small instances.
"""

from __future__ import annotations

from itertools import product
from typing import Iterator

from .ecc import Curve, Point, factor_base
from .rng import Rng


def _iter_decompositions(E: Curve, R: Point, ell: int, m: int) -> Iterator[tuple[int, ...]]:
    """Yield each sorted x-tuple once per way of reaching it (duplicates possible)."""
    base = factor_base(E, ell)
    by_x = {P[0]: P for P in base}

    def rec(target: Point, remaining: int, min_x: int, prefix: tuple[int, ...]) -> Iterator[tuple[int, ...]]:
        if remaining == 1:
            # target must be +-P for some P in the factor base.  An affine
            # target lies on the curve, so its x alone decides this.
            if target is not None and target[0] >= min_x and target[0] in by_x:
                yield prefix + (target[0],)
            return
        for P in base:
            if P[0] < min_x:
                continue
            for target_next in (E.sub(target, P), E.add(target, P)):
                yield from rec(target_next, remaining - 1, P[0], prefix + (P[0],))

    if m >= 1:
        yield from rec(R, m, 0, ())


def decompositions(E: Curve, R: Point, ell: int, m: int) -> list[tuple[int, ...]]:
    """All sorted m-tuples of x in [0, 2^ell) with signs summing to R, no duplicates."""
    return sorted(set(_iter_decompositions(E, R, ell, m)))


def signed_decomposition(E: Curve, R: Point, xs: tuple[int, ...]) -> tuple[int, ...] | None:
    """Signs (+1/-1) with sum s_i * lift_x(x_i) == R, or None if there are none."""
    points = []
    for x in xs:
        P = E.lift_x(x)
        if P is None:
            return None
        points.append(P)
    for signs in product((1, -1), repeat=len(xs)):
        total: Point = None
        for s, P in zip(signs, points):
            total = E.add(total, P if s == 1 else E.neg(P))
        if total == R:
            return signs
    return None


def decomposable_fraction(
    E: Curve, ell: int, m: int, trials: int, rng: Rng, G: Point, N: int
) -> tuple[int, int]:
    """(count, trials): how many random R = k*G (k in [1, N-1]) have a decomposition."""
    count = 0
    for _ in range(trials):
        R = E.mul(rng.between(1, N - 1), G)
        if next(_iter_decompositions(E, R, ell, m), None) is not None:
            count += 1
    return count, trials
