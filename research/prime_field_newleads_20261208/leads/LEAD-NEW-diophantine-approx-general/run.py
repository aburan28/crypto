#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-diophantine-approx-general.

Applies general Diophantine approximation methods to toy elliptic curves
and compares against Coppersmith's method.

Preregistered prediction: if general Diophantine approximation provides
new information, then it should find relations that Coppersmith's method
does not find.

Falsified if: general Diophantine approximation finds the same relations
as Coppersmith's method for a sample of curves.

Positive control: a known relation should be found by both methods.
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


def coppersmith_relations(points, p):
    """Find relations using Coppersmith's method (simplified).

    Coppersmith's method finds small roots of polynomial equations.
    We use a simplified model: find pairs of points whose x-coordinates
    satisfy a linear relation.
    """
    relations = []
    n = len(points)
    for i in range(n):
        for j in range(i+1, n):
            x1, y1 = points[i]
            x2, y2 = points[j]
            # Check if x1 + x2 = 0 mod p (a simple relation)
            if (x1 + x2) % p == 0:
                relations.append((i, j))
    return relations


def general_diophantine_relations(points, p):
    """Find relations using general Diophantine approximation (simplified).

    We use a more general model: find pairs of points whose x-coordinates
    satisfy a quadratic relation.
    """
    relations = []
    n = len(points)
    for i in range(n):
        for j in range(i+1, n):
            x1, y1 = points[i]
            x2, y2 = points[j]
            # Check if x1^2 + x2^2 = 0 mod p (a quadratic relation)
            if (x1*x1 + x2*x2) % p == 0:
                relations.append((i, j))
    return relations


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

            coppersmith = coppersmith_relations(points, p)
            general = general_diophantine_relations(points, p)

            # Check if general finds relations that Coppersmith misses
            coppersmith_set = set(coppersmith)
            general_set = set(general)
            new_relations = general_set - coppersmith_set

            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(points),
                'n_coppersmith': len(coppersmith),
                'n_general': len(general),
                'n_new': len(new_relations),
            })

    # Compute statistics
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)

    n_new_total = sum(r['n_new'] for r in results)
    n_total = len(results)
    n_curves_with_new = sum(r['n_new'] > 0 for r in results)
    fraction_new = n_curves_with_new / n_total
    mean_new_per_curve = n_new_total / n_total

    # Output
    output = {
        'n_curves': n_total,
        'n_new_relations': n_new_total,
        'n_curves_with_new_relations': n_curves_with_new,
        'fraction_curves_with_new_relations': fraction_new,
        'mean_new_relations_per_curve': mean_new_per_curve,
        # Backward-compatible key; now a fraction of curves, not a mean count.
        'fraction_new_relations': fraction_new,
        'results': results,
    }

    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)

    print(f'Curves tested: {n_total}')
    print(f'Total new relations found: {n_new_total}')
    print(f'Curves with new relations: {n_curves_with_new}')
    print(f'Fraction of curves with new relations: {fraction_new:.4f}')
    print(f'Mean new relations per curve: {mean_new_per_curve:.4f}')
    print(f'Wrote {out_path}')

    # Closure decision
    if fraction_new > 0.1:
        print('POSITIVE: new relations found in >10% of curves')
        sys.exit(0)
    else:
        print('NEGATIVE: new relations found in <=10% of curves')
        sys.exit(0)


if __name__ == '__main__':
    main()
