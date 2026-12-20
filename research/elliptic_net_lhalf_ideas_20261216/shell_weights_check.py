#!/usr/bin/env python3
"""Finite checks of Lemma 6.1 ("common weights") of Zhang, Elliptic Curve
Discrete Logarithms in L[1/2] Time (Hexagon 2612.02490v1, 16 Dec 2026).

Lemma 6.1.  Let A >= 2 be even, B = A^2 + 1, N_0 = 4B, h >= 1 and
H_h = floor(h N_0^2 / 12).  For z in (Z/B)^h put

    a_j(z) = #{ (v, w) in Z^{2h} : v + A w = z (mod B), |v|^2 + |w|^2 = j }.

Claim: there are rationals c_0, ..., c_{H_h} with sum_j c_j a_j(z) = 1 for
every z.

This script enumerates a_j(z) exactly, then tests solvability of the linear
system M c = 1 (rows z, columns j <= H_h):

  * exactly over Q (fraction Gaussian elimination) for the small instances,
    printing one solution with minimal-support heuristics not attempted;
  * modulo several 61-bit primes for the larger instances (rank(M) and
    rank([M | 1]) agree modulo p for every prime tested => consistent over
    Q with overwhelming probability; a rank mismatch modulo any prime would
    be a definite refutation over Q only if it persisted for all primes).

It also reproduces Example 6.2 (A=2, h=2: c_0=1, c_2=-15, c_66=1/3) and
tests whether the truncation H_h is necessary by reporting the least H at
which the system becomes solvable for each instance.
"""
import sys
from fractions import Fraction
from collections import defaultdict

PRIMES = [(1 << 61) - 1, 2305843009213693921, 2305843009213693907]


def rank1_table(A, B, H):
    """a^{(1)}_j(z) for j <= H, z in Z/B as dict z -> list of length H+1."""
    tab = {z: [0] * (H + 1) for z in range(B)}
    r = int(H ** 0.5) + 1
    for v in range(-r, r + 1):
        v2 = v * v
        if v2 > H:
            continue
        for w in range(-r, r + 1):
            j = v2 + w * w
            if j > H:
                continue
            tab[(v + A * w) % B][j] += 1
    return tab


def rank_h_table(A, B, H, h):
    """a^{(h)}_j(z) by coordinatewise convolution of the rank-1 tables."""
    import numpy as np
    t1 = {z: np.array(r, dtype=np.int64) for z, r in rank1_table(A, B, H).items()}
    tabs = {(z,): t1[z] for z in range(B)}
    for _ in range(h - 1):
        new = {}
        for z, row in tabs.items():
            for z1 in range(B):
                new[z + (z1,)] = np.convolve(row, t1[z1])[: H + 1]
        tabs = new
    return {z: [int(x) for x in r] for z, r in tabs.items()}


def dedupe_rows(tabs):
    seen = {}
    for z, row in tabs.items():
        seen.setdefault(tuple(row), z)
    return [list(r) for r in seen]


def rank_mod(rows, ncols, p, augment=None):
    M = [[x % p for x in r] + ([augment % p] if augment is not None else []) for r in rows]
    n = ncols + (1 if augment is not None else 0)
    rank = 0
    col = 0
    nrows = len(M)
    while rank < nrows and col < n:
        piv = next((i for i in range(rank, nrows) if M[i][col]), None)
        if piv is None:
            col += 1
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], p - 2, p)
        M[rank] = [(x * inv) % p for x in M[rank]]
        for i in range(nrows):
            if i != rank and M[i][col]:
                f = M[i][col]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[rank])]
        rank += 1
        col += 1
    return rank


def solve_exact(rows, ncols):
    """Return a rational c with sum_j c_j row_j = 1 for all rows, or None."""
    M = [[Fraction(x) for x in r] + [Fraction(1)] for r in rows]
    nrows = len(M)
    pivots = []
    rank = 0
    for col in range(ncols):
        piv = next((i for i in range(rank, nrows) if M[i][col] != 0), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = 1 / M[rank][col]
        M[rank] = [x * inv for x in M[rank]]
        for i in range(nrows):
            if i != rank and M[i][col] != 0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[rank])]
        pivots.append(col)
        rank += 1
        if rank == nrows:
            break
    for i in range(rank, nrows):
        if M[i][ncols] != 0:
            return None
    c = [Fraction(0)] * ncols
    for i, col in enumerate(pivots):
        c[col] = M[i][ncols]
    return c


def least_solvable_H(rows_full, Hmax, p):
    """Smallest H <= Hmax such that the truncated system is consistent mod p."""
    lo, hi = 0, Hmax
    full = rank_mod(rows_full, Hmax + 1, p)
    if rank_mod(rows_full, Hmax + 1, p, augment=1) != full:
        return None
    while lo < hi:
        mid = (lo + hi) // 2
        rows = [r[: mid + 1] for r in rows_full]
        if rank_mod(rows, mid + 1, p) == rank_mod(rows, mid + 1, p, augment=1):
            hi = mid
        else:
            lo = mid + 1
    return lo


def check(A, h, exact):
    B = A * A + 1
    N0 = 4 * B
    H = (h * N0 * N0) // 12
    tabs = rank_h_table(A, B, H, h)
    rows = dedupe_rows(tabs)
    print(f"A={A} B={B} h={h} H_h={H}: labels={B**h} distinct rows={len(rows)} unknowns={H+1}")
    ok_all = True
    for p in PRIMES:
        r0 = rank_mod(rows, H + 1, p)
        r1 = rank_mod(rows, H + 1, p, augment=1)
        print(f"  mod p={p}: rank M={r0} rank [M|1]={r1} consistent={r0 == r1}")
        ok_all &= r0 == r1
    hmin = least_solvable_H(rows, H, PRIMES[0])
    print(f"  least truncation H with a consistent system (mod p): {hmin}  (lemma allows H_h={H})")
    if exact:
        c = solve_exact(rows, H + 1)
        if c is None:
            print("  EXACT: inconsistent over Q  <-- refutes the lemma at this instance")
            ok_all = False
        else:
            supp = [(j, str(cj)) for j, cj in enumerate(c) if cj != 0]
            print(f"  EXACT: rational solution found, support size {len(supp)}: {supp[:12]}{' ...' if len(supp) > 12 else ''}")
            for z, row in tabs.items():
                assert sum(cj * aj for cj, aj in zip(c, row)) == 1, z
            print("  EXACT: verified sum_j c_j a_j(z) = 1 on all labels")
    return ok_all


def example_6_2():
    A, h = 2, 2
    B = 5
    H = 66
    tabs = rank_h_table(A, B, H, h)
    c = {0: Fraction(1), 2: Fraction(-15), 66: Fraction(1, 3)}
    bad = []
    for z, row in tabs.items():
        s = sum(cj * row[j] for j, cj in c.items())
        if s != 1:
            bad.append((z, s))
    zero = tabs[(0, 0)]
    other = tabs[(1, 0)]
    print(f"Example 6.2 (A=2,h=2): zero label (a_0,a_2,a_66)={(zero[0], zero[2], zero[66])}, label (1,0): {(other[0], other[2], other[66])}")
    print(f"Example 6.2 weights c_0=1,c_2=-15,c_66=1/3 give 1 on all 25 labels: {not bad}")
    return not bad


def main():
    ok = example_6_2()
    plan = [(2, 1, True), (2, 2, True), (2, 3, True), (4, 1, True), (4, 2, False), (6, 1, True), (6, 2, False), (8, 1, False)]
    if len(sys.argv) > 1 and sys.argv[1] == "--quick":
        plan = plan[:5]
    for A, h, exact in plan:
        ok &= check(A, h, exact)
    print("ALL CONSISTENT" if ok else "SOME INSTANCE FAILED")


if __name__ == "__main__":
    main()
