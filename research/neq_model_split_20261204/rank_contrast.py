#!/usr/bin/env python3
"""Rank contrast for the NEQ terminal matrix (X1).

Natural split x|y: rank 2^b (J - I). Balanced mixed splits: rank varies,
minimum 2^s + 1 over splits that pair low/high coordinate bits; the
minimum over balanced splits is 2.
"""
import json
import numpy as np

rng = np.random.default_rng(20261204)
out = {"natural": [], "mixed": {}}

for b in (8, 10, 12):
    n = 1 << b
    M = np.ones((n, n), dtype=np.float64) - np.eye(n)
    r = int(np.linalg.matrix_rank(M))
    out["natural"].append({"b": b, "rank": r})
    print(f"natural b={b}: rank={r} (2^b={n})")

b = 8
positions = list(range(2 * b))
splits = [sorted(rng.permutation(positions)[:b].tolist()) for _ in range(20)]
splits.append(sorted(range(0, b)))  # the natural split
splits.append(sorted(range(0, b // 2)) + sorted(range(b, b + b // 2)))  # interleaved


def split_index(bits, side):
    v = 0
    for i in side:
        v = (v << 1) | bits[i]
    return v


ranks = []
for side_a in splits:
    side_b = [i for i in positions if i not in set(side_a)]
    M = np.zeros((1 << b, 1 << b))
    for x in range(1 << b):
        xb = [(x >> i) & 1 for i in range(b)]
        for y in range(1 << b):
            if x == y:
                continue
            bits = xb + [(y >> i) & 1 for i in range(b)]
            M[split_index(bits, side_a), split_index(bits, side_b)] = 1.0
    ranks.append(int(np.linalg.matrix_rank(M)))

out["mixed"] = {"b": b, "splits": len(splits), "ranks": ranks,
                "min_rank": min(ranks), "max_rank": max(ranks)}
print(f"mixed b={b} over {len(splits)} balanced splits: ranks={ranks}")

json.dump(out, open("rank_contrast.json", "w"), indent=1)
