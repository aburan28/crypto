#!/usr/bin/env python3
"""Check arithmetic hypotheses for one A=0 coverage-theorem example.

This does not instantiate Lean's theorem or calculate elliptic-curve points.
"""

from math import isqrt

p, n, x_bound, b = 12289, 1, 111, 1
coordinates = tuple(range(1, 112))
t = len(coordinates)
checks = {
    "prime_trial_division": p >= 2 and all(p % d for d in range(2, isqrt(p) + 1)),
    "characteristic_not_two": p != 2,
    "two_nonzero": 2 % p != 0,
    "coefficient_nonzero": b % p != 0,
    "discriminant_nonzero": (-432 * b * b) % p != 0,
    "cubic_nonsingular": (27 * b * b) % p != 0,
    "arity_at_least_one": 1 <= n,
    "distinct_coordinates": len(set(coordinates)) == t,
    "positive_bounded_coordinates": all(0 < value <= x_bound < p for value in coordinates),
    "t_arity": 12 * n < t,
    "field_large": 324 <= p,
    "factor_base_at_least_two": 2 <= t,
    "minimal_root": (t - 1) ** (n + 1) < p,
    "root_covers": p <= t ** (n + 1),
    "interval_short": 3 * x_bound < p,
    "arity_below": 3 * (2 ** (2 * (n + 1)) * (2 * (n + 1))) ** 2 < p,
}
for label, valid in checks.items():
    print(f"{label}: {'pass' if valid else 'FAIL'}")
if not all(checks.values()):
    raise SystemExit(1)
