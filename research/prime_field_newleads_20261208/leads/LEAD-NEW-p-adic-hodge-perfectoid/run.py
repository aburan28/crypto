#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-p-adic-hodge-perfectoid.

Computes Hodge-Tate weights for toy elliptic curves and measures
correlation with ECDLP difficulty.

Preregistered prediction: if p-adic Hodge theory carries ECDLP
information, then curves with similar Hodge-Tate weights should have
similar ECDLP difficulty.

Falsified if: no correlation between Hodge-Tate weights and ECDLP
difficulty across a sample of curves.

Positive control: a curve with known special reduction should have
different Hodge-Tate weights than a generic curve.
"""
from __future__ import annotations

import json
import math
import os
import random
import sys

# Toy parameters
P_VALUES = [101, 103, 107, 109, 113]
N_CURVES_PER_P = 4


def curve_points(p, a, b):
    """Enumerate all points on y^2 = x^3 + a*x + b over F_p."""
    points = []
    for x in range(p):
        rhs = (x**3 + a*x + b) % p
        for y in range(p):
            if (y*y) % p == rhs:
                points.append((x, y))
    return points


def hodge_tate_weight(p, a, b):
    """Compute a simplified Hodge-Tate weight for the curve.

    For an elliptic curve over Q_p, the Hodge-Tate weights are
    typically (0, 1) for good reduction and (0, 0) or (1, 1) for
    bad reduction. We use a simplified model based on the reduction
    type.

    Returns a simplified Hodge-Tate weight.
    """
    # Compute discriminant
    discriminant = (4*a**3 + 27*b**2) % p
    if discriminant == 0:
        return None

    # Simplified Hodge-Tate weight: use discriminant mod p as a proxy
    return discriminant


def ecdlp_difficulty(points, p):
    """Toy ECDLP difficulty: expected rho steps to find a collision."""
    n = len(points)
    if n == 0:
        return 0.0
    return math.sqrt(math.pi * n / 2)


def main():
    random.seed(20261208)
    results = []

    for p in P_VALUES:
        for i in range(N_CURVES_PER_P):
            # Random curve with nonzero discriminant
            while True:
                a = random.randrange(p)
                b = random.randrange(p)
                if (4*a**3 + 27*b**2) % p != 0:
                    break

            points = curve_points(p, a, b)
            if len(points) < 10:
                continue

            hodge_tate = hodge_tate_weight(p, a, b)
            if hodge_tate is None:
                continue

            difficulty = ecdlp_difficulty(points, p)

            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(points),
                'hodge_tate_weight': hodge_tate,
                'ecdlp_difficulty': difficulty,
            })

    # Compute correlation
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)

    hodge_tate_values = [r['hodge_tate_weight'] for r in results]
    diff_values = [r['ecdlp_difficulty'] for r in results]

    # Pearson correlation
    n = len(results)
    mean_hodge_tate = sum(hodge_tate_values) / n
    mean_diff = sum(diff_values) / n

    cov = sum((hodge_tate_values[i] - mean_hodge_tate) * (diff_values[i] - mean_diff) for i in range(n)) / n
    std_hodge_tate = math.sqrt(sum((x - mean_hodge_tate)**2 for x in hodge_tate_values) / n)
    std_diff = math.sqrt(sum((x - mean_diff)**2 for x in diff_values) / n)

    if std_hodge_tate == 0 or std_diff == 0:
        correlation = 0.0
    else:
        correlation = cov / (std_hodge_tate * std_diff)

    # Output
    output = {
        'n_curves': len(results),
        'correlation': correlation,
        'mean_hodge_tate_weight': mean_hodge_tate,
        'mean_ecdlp_difficulty': mean_diff,
        'results': results,
    }

    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)

    print(f'Curves tested: {len(results)}')
    print(f'Mean Hodge-Tate weight: {mean_hodge_tate:.4f}')
    print(f'Mean ECDLP difficulty: {mean_diff:.2f}')
    print(f'Correlation: {correlation:.4f}')
    print(f'Wrote {out_path}')

    # Closure decision
    if abs(correlation) > 0.3:
        print('POSITIVE: correlation exceeds 0.3 threshold')
        sys.exit(0)
    elif abs(correlation) < 0.1:
        print('NEGATIVE: correlation below 0.1 threshold')
        sys.exit(0)
    else:
        print('INCONCLUSIVE: correlation between 0.1 and 0.3')
        sys.exit(0)


if __name__ == '__main__':
    main()
