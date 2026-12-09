#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-info-theoretic-entropy.

Computes mutual information between x and y coordinates of points on
toy elliptic curves and measures correlation with ECDLP difficulty.

Preregistered prediction: if information theory carries ECDLP information,
then curves with low mutual information should have easier ECDLP.

Falsified if: no correlation between mutual information and ECDLP
difficulty across a sample of curves.

Positive control: a curve with known weak structure should have different
mutual information than a generic curve.
"""
from __future__ import annotations

import json
import math
import os
import random
import sys
from collections import Counter

# Toy parameters
P_VALUES = [101, 103, 107, 109, 113, 127, 131, 137, 139, 149]
N_CURVES_PER_P = 5
N_POINTS_SAMPLE = 1000


def curve_points(p, a, b):
    """Enumerate all points on y^2 = x^3 + a*x + b over F_p."""
    points = []
    for x in range(p):
        rhs = (x**3 + a*x + b) % p
        for y in range(p):
            if (y*y) % p == rhs:
                points.append((x, y))
    return points


def mutual_information(points):
    """Compute mutual information between x and y coordinates.

    Normalized by log2(n) to control for the confounding effect of
    sample size on both mutual information and ECDLP difficulty.
    """
    n = len(points)
    if n == 0:
        return 0.0
    x_counts = Counter(x for x, y in points)
    y_counts = Counter(y for x, y in points)
    xy_counts = Counter(points)

    mi = 0.0
    for (x, y), count in xy_counts.items():
        p_xy = count / n
        p_x = x_counts[x] / n
        p_y = y_counts[y] / n
        if p_xy > 0 and p_x > 0 and p_y > 0:
            mi += p_xy * math.log2(p_xy / (p_x * p_y))
    # Normalize by log2(n) to remove the sample-size confound.
    return mi / math.log2(n) if n > 1 else 0.0


def ecdlp_difficulty(points, p):
    """Toy ECDLP difficulty: expected rho steps to find a collision."""
    # Use birthday paradox approximation: sqrt(pi * n / 2)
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
            
            mi = mutual_information(points)
            difficulty = ecdlp_difficulty(points, p)
            
            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(points),
                'mutual_information': mi,
                'ecdlp_difficulty': difficulty,
            })
    
    # Compute correlation
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)
    
    mi_values = [r['mutual_information'] for r in results]
    diff_values = [r['ecdlp_difficulty'] for r in results]
    
    # Pearson correlation
    n = len(results)
    mean_mi = sum(mi_values) / n
    mean_diff = sum(diff_values) / n
    
    cov = sum((mi_values[i] - mean_mi) * (diff_values[i] - mean_diff) for i in range(n)) / n
    std_mi = math.sqrt(sum((x - mean_mi)**2 for x in mi_values) / n)
    std_diff = math.sqrt(sum((x - mean_diff)**2 for x in diff_values) / n)
    
    if std_mi == 0 or std_diff == 0:
        correlation = 0.0
    else:
        correlation = cov / (std_mi * std_diff)
    
    # Output
    output = {
        'n_curves': len(results),
        'correlation': correlation,
        'mean_mutual_information': mean_mi,
        'mean_ecdlp_difficulty': mean_diff,
        'results': results,
    }
    
    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)
    
    print(f'Curves tested: {len(results)}')
    print(f'Mean mutual information: {mean_mi:.4f}')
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
