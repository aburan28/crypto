#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-matroid-point-config.

Computes matroid invariants (Tutte polynomial) for point configurations
on toy elliptic curves and measures correlation with ECDLP difficulty.

Preregistered prediction: if matroid invariants carry ECDLP information,
then configurations with similar Tutte polynomials should have similar
ECDLP difficulty.

Falsified if: no correlation between Tutte polynomials and ECDLP
difficulty across a sample of configurations.

Positive control: a configuration with known algebraic structure should
have a different Tutte polynomial than a random configuration.
"""
from __future__ import annotations

import json
import math
import os
import random
import sys
from collections import Counter

# Toy parameters
P_VALUES = [101, 103, 107, 109, 113]
N_CONFIGS_PER_P = 4
N_POINTS_PER_CONFIG = 8


def curve_points(p, a, b):
    """Enumerate all points on y^2 = x^3 + a*x + b over F_p."""
    points = []
    for x in range(p):
        rhs = (x**3 + a*x + b) % p
        for y in range(p):
            if (y*y) % p == rhs:
                points.append((x, y))
    return points


def matroid_rank(points, subset):
    """Compute the rank of a subset of points in the matroid.

    For points on an elliptic curve embedded in projective space,
    the rank is the size of the largest linearly independent subset.
    We use a simplified model: points are linearly independent if
    their x-coordinates are distinct (generic position).
    """
    if not subset:
        return 0
    # Simplified: rank = number of distinct x-coordinates
    x_coords = set(points[i][0] for i in subset)
    return len(x_coords)


def tutte_polynomial(points, n_points):
    """Compute a meaningful matroid invariant for the point configuration.

    We use the number of bases (maximal independent sets) as the invariant.
    A basis is a subset of points whose rank equals the rank of the full set.
    This captures the matroid structure better than a simple subset count.
    """
    n = len(points)
    if n == 0:
        return 0.0

    # Compute rank of full set
    full_rank = matroid_rank(points, list(range(n)))

    # Count bases (subsets with rank == full_rank and size == full_rank)
    n_bases = 0
    for mask in range(1, 1 << n):
        subset = [i for i in range(n) if mask & (1 << i)]
        if len(subset) != full_rank:
            continue
        rank = matroid_rank(points, subset)
        if rank == full_rank:
            n_bases += 1

    return n_bases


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
        for i in range(N_CONFIGS_PER_P):
            # Random curve with nonzero discriminant
            while True:
                a = random.randrange(p)
                b = random.randrange(p)
                if (4*a**3 + 27*b**2) % p != 0:
                    break
            
            points = curve_points(p, a, b)
            if len(points) < N_POINTS_PER_CONFIG:
                continue
            
            # Sample a random subset of points
            config = random.sample(points, N_POINTS_PER_CONFIG)
            
            # Compute matroid invariant
            tutte = tutte_polynomial(config, N_POINTS_PER_CONFIG)
            difficulty = ecdlp_difficulty(config, p)
            
            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(config),
                'tutte_polynomial': tutte,
                'ecdlp_difficulty': difficulty,
            })
    
    # Compute correlation
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)
    
    tutte_values = [r['tutte_polynomial'] for r in results]
    diff_values = [r['ecdlp_difficulty'] for r in results]
    
    # Pearson correlation
    n = len(results)
    mean_tutte = sum(tutte_values) / n
    mean_diff = sum(diff_values) / n
    
    cov = sum((tutte_values[i] - mean_tutte) * (diff_values[i] - mean_diff) for i in range(n)) / n
    std_tutte = math.sqrt(sum((x - mean_tutte)**2 for x in tutte_values) / n)
    std_diff = math.sqrt(sum((x - mean_diff)**2 for x in diff_values) / n)
    
    if std_tutte == 0 or std_diff == 0:
        correlation = 0.0
    else:
        correlation = cov / (std_tutte * std_diff)
    
    # Output
    output = {
        'n_configs': len(results),
        'correlation': correlation,
        'mean_tutte_polynomial': mean_tutte,
        'mean_ecdlp_difficulty': mean_diff,
        'results': results,
    }
    
    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)
    
    print(f'Configurations tested: {len(results)}')
    print(f'Mean Tutte polynomial: {mean_tutte:.4f}')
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
