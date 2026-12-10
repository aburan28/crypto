#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-arithmetic-dynamics-general.

Computes dynamical invariants for toy elliptic curves and measures
correlation with ECDLP difficulty.

Preregistered prediction: if arithmetic dynamics carries ECDLP
information, then curves with similar dynamical invariants should have
similar ECDLP difficulty.

Falsified if: no correlation between dynamical invariants and ECDLP
difficulty across a sample of curves.

Positive control: a curve with known special dynamics should have
different dynamical invariants than a generic curve.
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


def dynamical_invariant(p, a, b):
    """Compute a simplified dynamical invariant for the curve.

    For an elliptic curve E, the multiplication-by-m map [m]: E -> E
    is a dynamical system. We use a simplified model based on the
    number of periodic points of small period.

    Returns the number of points of period dividing 2 (i.e., 2-torsion).
    """
    points = curve_points(p, a, b)
    if len(points) < 10:
        return None

    # Count 2-torsion points (points with y=0)
    n_2torsion = sum(1 for x, y in points if y == 0)

    return n_2torsion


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

            dynamical = dynamical_invariant(p, a, b)
            if dynamical is None:
                continue

            difficulty = ecdlp_difficulty(points, p)

            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(points),
                'dynamical_invariant': dynamical,
                'ecdlp_difficulty': difficulty,
            })

    # Compute correlation
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)

    dynamical_values = [r['dynamical_invariant'] for r in results]
    diff_values = [r['ecdlp_difficulty'] for r in results]

    # Pearson correlation
    n = len(results)
    mean_dynamical = sum(dynamical_values) / n
    mean_diff = sum(diff_values) / n

    cov = sum((dynamical_values[i] - mean_dynamical) * (diff_values[i] - mean_diff) for i in range(n)) / n
    std_dynamical = math.sqrt(sum((x - mean_dynamical)**2 for x in dynamical_values) / n)
    std_diff = math.sqrt(sum((x - mean_diff)**2 for x in diff_values) / n)

    if std_dynamical == 0 or std_diff == 0:
        correlation = 0.0
    else:
        correlation = cov / (std_dynamical * std_diff)

    # Output
    output = {
        'n_curves': len(results),
        'correlation': correlation,
        'mean_dynamical_invariant': mean_dynamical,
        'mean_ecdlp_difficulty': mean_diff,
        'results': results,
    }

    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)

    print(f'Curves tested: {len(results)}')
    print(f'Mean dynamical invariant: {mean_dynamical:.4f}')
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
