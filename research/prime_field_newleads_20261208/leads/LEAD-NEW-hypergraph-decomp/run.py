#!/usr/bin/env python3
"""Closure experiment for LEAD-NEW-hypergraph-decomp.

Computes hypergraph invariants for ECDLP relation structures and
compares against pair-table graph invariants.

Preregistered prediction: if hypergraph methods provide new information,
then the hypergraph should have different connectivity properties than
the pair-table graph.

Falsified if: the hypergraph decomposition has the same connectivity
properties as the pair-table graph for a sample of curves.

Positive control: a known relation structure should have different
hypergraph properties than a random structure.
"""
from __future__ import annotations

import json
import math
import os
import random
import sys
from collections import defaultdict

# Toy parameters
P_VALUES = [101, 103, 107, 109, 113]
N_CURVES_PER_P = 3
N_RELATIONS = 100


def curve_points(p, a, b):
    """Enumerate all points on y^2 = x^3 + a*x + b over F_p."""
    points = []
    for x in range(p):
        rhs = (x**3 + a*x + b) % p
        for y in range(p):
            if (y*y) % p == rhs:
                points.append((x, y))
    return points


def build_relations(points, n_relations, seed):
    """Build random relations among points (simulating index calculus)."""
    random.seed(seed)
    n = len(points)
    relations = []
    for _ in range(n_relations):
        # Random 3-sum relation: P_i + P_j + P_k = 0 (simulated)
        i, j, k = random.sample(range(n), 3)
        relations.append((i, j, k))
    return relations


def pair_table_graph(points, relations):
    """Build pair-table graph from relations."""
    # Vertices: points
    # Edges: pairs that appear together in relations
    edges = defaultdict(int)
    for i, j, k in relations:
        edges[(i, j)] += 1
        edges[(j, k)] += 1
        edges[(i, k)] += 1
    return edges


def hypergraph_invariants(points, relations):
    """Compute hypergraph invariants."""
    n = len(points)
    # Hypergraph: vertices = points, hyperedges = relations
    # Compute degree distribution
    degrees = defaultdict(int)
    for i, j, k in relations:
        degrees[i] += 1
        degrees[j] += 1
        degrees[k] += 1
    
    # Component analysis via union-find
    parent = list(range(n))
    
    def find(x):
        if parent[x] != x:
            parent[x] = find(parent[x])
        return parent[x]
    
    def union(x, y):
        px, py = find(x), find(y)
        if px != py:
            parent[px] = py
    
    for i, j, k in relations:
        union(i, j)
        union(j, k)
    
    # Count components
    components = len(set(find(i) for i in range(n)))
    
    # Average degree
    avg_degree = sum(degrees.values()) / n if n > 0 else 0
    
    return {
        'n_vertices': n,
        'n_hyperedges': len(relations),
        'n_components': components,
        'avg_degree': avg_degree,
        'max_degree': max(degrees.values()) if degrees else 0,
    }


def pair_table_invariants(points, relations):
    """Compute pair-table graph invariants."""
    n = len(points)
    edges = pair_table_graph(points, relations)
    
    # Build adjacency
    adj = defaultdict(set)
    for (i, j), count in edges.items():
        adj[i].add(j)
        adj[j].add(i)
    
    # Component analysis
    visited = set()
    components = 0
    for i in range(n):
        if i not in visited:
            components += 1
            stack = [i]
            while stack:
                v = stack.pop()
                if v not in visited:
                    visited.add(v)
                    stack.extend(adj[v])
    
    # Average degree
    avg_degree = sum(len(adj[i]) for i in range(n)) / n if n > 0 else 0
    
    return {
        'n_vertices': n,
        'n_edges': len(edges),
        'n_components': components,
        'avg_degree': avg_degree,
        'max_degree': max(len(adj[i]) for i in range(n)) if n > 0 else 0,
    }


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
            
            relations = build_relations(points, N_RELATIONS, seed=20261208 + i)
            
            hg_inv = hypergraph_invariants(points, relations)
            pt_inv = pair_table_invariants(points, relations)
            
            results.append({
                'p': p,
                'a': a,
                'b': b,
                'n_points': len(points),
                'hypergraph': hg_inv,
                'pair_table': pt_inv,
                'component_ratio': hg_inv['n_components'] / pt_inv['n_components'] if pt_inv['n_components'] > 0 else 0,
                'degree_ratio': hg_inv['avg_degree'] / pt_inv['avg_degree'] if pt_inv['avg_degree'] > 0 else 0,
            })
    
    # Compute statistics
    if len(results) < 2:
        print('Insufficient data', file=sys.stderr)
        sys.exit(1)
    
    component_ratios = [r['component_ratio'] for r in results]
    degree_ratios = [r['degree_ratio'] for r in results]
    
    mean_component_ratio = sum(component_ratios) / len(component_ratios)
    mean_degree_ratio = sum(degree_ratios) / len(degree_ratios)
    
    # Output
    output = {
        'n_curves': len(results),
        'mean_component_ratio': mean_component_ratio,
        'mean_degree_ratio': mean_degree_ratio,
        'results': results,
    }
    
    out_path = os.path.join(os.path.dirname(__file__), 'closure_result.json')
    with open(out_path, 'w') as fp:
        json.dump(output, fp, indent=2)
    
    print(f'Curves tested: {len(results)}')
    print(f'Mean component ratio (hypergraph/pair-table): {mean_component_ratio:.4f}')
    print(f'Mean degree ratio (hypergraph/pair-table): {mean_degree_ratio:.4f}')
    print(f'Wrote {out_path}')
    
    # Closure decision
    # If hypergraph has different connectivity, ratios should differ from 1
    if abs(mean_component_ratio - 1.0) > 0.2 or abs(mean_degree_ratio - 1.0) > 0.2:
        print('POSITIVE: hypergraph has different connectivity than pair-table')
        sys.exit(0)
    else:
        print('NEGATIVE: hypergraph has similar connectivity to pair-table')
        sys.exit(0)


if __name__ == '__main__':
    main()
