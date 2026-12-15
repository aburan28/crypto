#!/usr/bin/env python3
"""Exact public finite-field checks of a conditional variance bound."""
import json
import math
from fractions import Fraction

primes = (101, 103, 109, 127)
results = []
violations = []
control_mismatches = []
control_checks = 0

for p in primes:
    assert all(p % d for d in range(2, math.isqrt(p) + 1))
    xmax = math.isqrt(p)
    ycounts = [0] * p
    for y in range(p):
        ycounts[(y * y) % p] += 1
    chi = [v - 1 for v in ycounts]
    assert set(chi) == {-1, 0, 1}
    squares = sorted({pow(u, -2, p) for u in range(1, p)})
    assert len(squares) * 2 == p - 1
    positions = [[(s * x) % p for x in range(1, xmax + 1)] for s in squares]
    cubes = [x * x * x % p for x in range(p)]
    curves = checks = 0
    worst = {'generic': None, 'j0': None}

    for a in range(p):
        ax = [(a * x) % p for x in range(p)]
        for b in range(p):
            if (4 * a * a * a + 27 * b * b) % p == 0:
                continue
            curves += 1
            values = [chi[(cubes[x] + ax[x] + b) % p] for x in range(p)]
            sums = [0] * xmax
            for row in positions:
                partial = 0
                for i, x in enumerate(row):
                    partial += values[x]
                    sums[i] += partial * partial
            kind = 'j0' if a == 0 else 'generic'
            for i, half_sum in enumerate(sums):
                x = i + 1
                numerator = 2 * half_sum
                checks += 1
                bound_numerator = (p - 1) * (12 * x + (2 if a == 0 else 0))
                if numerator > bound_numerator:
                    violations.append({'p': p, 'a': a, 'b': b, 'x': x,
                                       'numerator': numerator, 'bound': bound_numerator})
                ratio = Fraction(numerator, (p - 1) * x)
                if worst[kind] is None or ratio > worst[kind][0]:
                    worst[kind] = (ratio, {'a': a, 'b': b, 'x': x})

            if (a, b) in ((0, 1), (1, 0), (1, 1)):
                for u in range(1, p):
                    s = pow(u, -2, p)
                    a_scaled, b_scaled = pow(u, 4, p) * a, pow(u, 6, p) * b
                    count = 0
                    h = 0
                    for x in range(1, xmax + 1):
                        count += ycounts[(cubes[x] + a_scaled * x + b_scaled) % p]
                        h += values[(s * x) % p]
                        control_checks += 1
                        if count - x != h:
                            control_mismatches.append({'p': p, 'a': a, 'b': b,
                                                       'u': u, 'x': x})

    summary = {}
    for kind, item in worst.items():
        if item is not None:
            ratio, case = item
            summary[kind] = {'ratio_numerator': ratio.numerator,
                             'ratio_denominator': ratio.denominator, **case}
    results.append({'p': p, 'x_max': xmax, 'nonsingular_curves': curves,
                    'curve_x_checks': checks, 'worst_variance_over_x': summary})

print(json.dumps({'results': results, 'violations': violations,
                  'direct_point_count_checks': control_checks,
                  'direct_point_count_mismatches': control_mismatches}, indent=2))
raise SystemExit(bool(violations or control_mismatches))
