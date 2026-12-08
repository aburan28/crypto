#!/usr/bin/env python3
"""Bonus (X1 control): exhaustive min-split rank of NEQ_b over ALL balanced
partitions of the 2b terminals at b <= 6.

NEQ_b = {(x,y) ∈ {0,1}^b × {0,1}^b : x ≠ y}. A balanced split is a partition of
the 2b terminal bits into A, B with |A| = |B| = b (A ~ B). The split matrix is
M[a][bb] = 1[x(a,bb) ≠ y(a,bb)], of size 2^b × 2^b; rank is over Q (exact,
fraction-free Bareiss elimination).

Index structure: say index i is *paired* when {x_i, y_i} lie on the same side and
*split* when they lie on different sides; S = set of split indices. Claim checked
here:   rank = 2^{|S|} + 1  if each side contains at least one paired index,
        rank = 2^{|S|}      otherwise.
Hence the min over balanced splits is 2 for even b (splits with |S| = 0, i.e.
every pair kept together) and 3 for odd b (some index must be split).
"""
import itertools
import json
import os
import sys
from collections import Counter


def rank_exact(mat):
    a = [row[:] for row in mat]
    n, m = len(a), len(a[0])
    prev, r = 1, 0
    for c in range(m):
        piv = next((i for i in range(r, n) if a[i][c] != 0), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        for i in range(r + 1, n):
            if a[i][c] == 0:
                continue
            for j in range(c + 1, m):
                a[i][j] = (a[i][j] * a[r][c] - a[i][c] * a[r][j]) // prev
            a[i][c] = 0
        prev = a[r][c]
        r += 1
        if r == n:
            break
    return r


def split_matrix(b, A):
    A = set(A)
    aside = sorted(A)
    bside = sorted(set(range(2 * b)) - A)
    mat = [[0] * (1 << b) for _ in range(1 << b)]
    for av in range(1 << b):
        bits = {}
        for k, t in enumerate(aside):
            bits[t] = (av >> k) & 1
        row = mat[av]
        for bv in range(1 << b):
            for k, t in enumerate(bside):
                bits[t] = (bv >> k) & 1
            x = 0
            y = 0
            for i in range(b):
                x |= bits[i] << i
                y |= bits[b + i] << i
            row[bv] = 1 if x != y else 0
    return mat


def name_side(A):
    def nm(t):
        return f"x{t}" if t >= 0 else f"y{-t-1}"
    # terminals encoded as x_i -> i, y_i -> -i-1 ; fall back to generic labels
    return A


def main():
    out = []
    for b in range(1, 7):
        terms = list(range(2 * b))  # i < b: x_i ; i >= b: y_{i-b}
        hist = Counter()
        min_rank = None
        minimizers = []
        formula_ok = True
        n_splits = 0
        seen = set()
        for A in itertools.combinations(terms, b):
            key = tuple(sorted(terms[i] for i in range(2 * b) if terms[i] not in set(A)))
            if key in seen:
                continue
            seen.add(tuple(A))
            n_splits += 1
            s = set(A)
            S = [i for i in range(b) if ((i in s) != (b + i in s))]
            paired_a = any((i in s) and (b + i in s) for i in range(b))
            paired_b = any((i not in s) and (b + i not in s) for i in range(b))
            pred = (1 << len(S)) + (1 if (paired_a and paired_b) else 0)
            rk = rank_exact(split_matrix(b, A))
            if rk != pred:
                formula_ok = False
            hist[rk] += 1
            if min_rank is None or rk < min_rank:
                min_rank = rk
                minimizers = [A]
            elif rk == min_rank:
                minimizers.append(A)
        def fmt(A):
            s = set(A)
            return "|".join(("x%d" % t) if t < b else ("y%d" % (t - b)) for t in sorted(A, key=lambda t: (t % b, t >= b)))
        rec = {
            "b": b,
            "balanced_splits": n_splits,
            "min_rank": min_rank,
            "n_minimizers": len(minimizers),
            "rank_histogram": {str(k): v for k, v in sorted(hist.items())},
            "formula_2^|S|_+_1_holds": formula_ok,
            "minimizers": [fmt(A) for A in minimizers],
        }
        out.append(rec)
        print(json.dumps(rec))
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "out", "neq_min_rank.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
