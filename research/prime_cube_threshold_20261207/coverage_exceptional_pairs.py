#!/usr/bin/env python3
"""Finite control for the exceptional-ratio pair count, not a proof."""
import json
import math
from collections import Counter

limit = 20_000
prime = bytearray(b'\x01') * (limit + 1)
prime[0:2] = b'\x00\x00'
for n in range(2, math.isqrt(limit) + 1):
    if prime[n]:
        prime[n * n:limit + 1:n] = b'\x00' * (((limit - n * n) // n) + 1)

counts = Counter()
examples = {}
failures = []
eligible = 0
for p in range(5, limit + 1):
    if not prime[p]:
        continue
    roots = [r for r in range(2, p) if pow(r, 3, p) == 1]
    if not roots:
        continue
    assert len(roots) == 2
    eligible += 1
    x_max = math.isqrt(p)
    pairs = sorted({(a, b) for a in range(1, x_max + 1) for r in roots
                    for b in [(r * a) % p] if 1 <= b <= x_max})
    counts[len(pairs)] += 1
    examples.setdefault(len(pairs), {'p': p, 'x_max': x_max,
                                     'roots': roots, 'pairs': pairs})
    if len(pairs) > 2:
        failures.append({'p': p, 'x_max': x_max, 'pairs': pairs})

result = {'prime_limit_inclusive': limit, 'primes_with_nontrivial_cube_roots': eligible,
          'pair_count_histogram': dict(sorted(counts.items())),
          'examples': dict(sorted(examples.items())), 'counterexamples': failures}
print(json.dumps(result, indent=2, sort_keys=True))
raise SystemExit(bool(failures))
