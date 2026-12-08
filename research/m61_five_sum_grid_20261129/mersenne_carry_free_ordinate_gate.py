#!/usr/bin/env python3
"""Exact integer-height screen for an interval-x chord specialization."""
from math import isqrt


def census(p, b, bound):
    assert p % 4 == 3
    values = [x*x*x - 3*x + b for x in range(bound)]
    assert min(values) > 0 and max(values) < p
    liftable = []
    integer_lifts = []
    for x, f in enumerate(values):
        if pow(f, (p-1)//2, p) == 1:
            liftable.append(x)
        y = isqrt(f)
        if y*y == f:
            integer_lifts.append((x, y))
            assert x in liftable
    # For f(x)<p, a least-absolute-value ordinate |y|<sqrt(p) forces
    # the integer equality y^2=f(x). Thus this list is the entire slice.
    assert all(y < isqrt(p) for _, y in integer_lifts)
    return min(values), max(values), len(liftable), integer_lifts


for p, b, bound in ((131071, 36, 50), ((1 << 61)-1, 40, 3500)):
    lo, hi, count, small = census(p, b, bound)
    print('p', p, 'b', b, 'X', bound, 'f_min', lo, 'f_max', hi,
          'sqrt_p_floor', isqrt(p), 'liftable_x', count,
          'small_ordinate_points', small)

assert census(131071, 36, 50)[-1] == [(0, 6), (28, 148)]
assert census((1 << 61)-1, 40, 3500)[-2:] == (1764, [])
