#!/usr/bin/env python3
"""X1 desk check (PROTOCOLS_TONIGHT.md): exponent law of the m-sum index calculus under two cost conventions.
Exact rationals on a beta grid. e(beta) = max over the phases of their exponents, where (B = r^beta):
  setup S: beta (implicit base) or 2*beta (materialised pair spectrum);
  yield exponent: y = r^(m*beta - 1) (constants dropped), attempts A = max(1, B / y) -> exponent max(0, 1 - (m-1)*beta);
  per attempt: convention 'attempt': cost T = r^gamma per attempt returning every decomposition;
               convention 'relation': once y > 1 an attempt costs y*T (one T per decomposition found), i.e. beta + gamma when m*beta > 1;
  LA: 2*beta (sparse, weight m).
No lab data; no randomness. Output: the exponent table and the gamma budgets for e = 2/5 and e < 1/2."""
from fractions import Fraction as F
import sys

def exponent(m, gamma, beta, setup, conv):
    y_exp = m * beta - 1                      # log_r of the mean yield
    attempts = max(F(0), 1 - (m - 1) * beta)  # log_r of A = max(1, B/y)
    if conv == 'attempt':
        rel = attempts + gamma
    else:                                     # per relation: cost = A * max(1, y) * T
        rel = attempts + max(F(0), y_exp) + gamma
    la = 2 * beta
    s = beta if setup == 'B' else 2 * beta
    return max(s, rel, la)

def best(m, gamma, setup, conv, grid):
    return min((exponent(m, gamma, F(k, grid), setup, conv), F(k, grid)) for k in range(1, grid))

def budget(m, setup, conv, grid, target):
    """largest gamma on the grid with best exponent <= target"""
    lo = None
    for g in range(0, grid + 1):
        gamma = F(g, grid)
        e, _ = best(m, gamma, setup, conv, grid)
        if e <= target: lo = gamma
        else: break
    return lo

grid = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
print(f"grid 1/{grid}")
print("controls: m=2 S=B gamma=0 ->", best(2, F(0), 'B', 'attempt', grid)[0], "(expect 2/3);",
      "m=4 S=B gamma=0 ->", best(4, F(0), 'B', 'attempt', grid)[0], "(expect 2/5);",
      "m=3 S=B^2 gamma=0 ->", best(3, F(0), 'B2', 'attempt', grid)[0], "(expect 1/2)")
print("\nm | conv | gamma budget for e=2/5 (S=B) | gamma budget for e=2/5 (S=B^2) | largest gamma with e<1/2 (S=B)")
for m in range(4, 9):
    for conv in ('attempt', 'relation'):
        b1 = budget(m, 'B', conv, grid, F(2, 5)); b2 = budget(m, 'B2', conv, grid, F(2, 5))
        # beat rho: largest gamma with e < 1/2 (strict): search e <= 1/2 - 1/grid
        br = budget(m, 'B', conv, grid, F(1, 2) - F(1, grid))
        print(f"{m} | {conv:8s} | {b1} | {b2} | {br}")
print("\nspot values (m, gamma, conv) -> (e, beta*):")
for m, g, conv in [(5, F(1,4), 'attempt'), (5, F(1,4), 'relation'), (6, F(2,5), 'attempt'), (6, F(2,5), 'relation'), (4, F(1,4), 'attempt')]:
    e, b = best(m, g, 'B', conv, grid); print(f"  ({m}, {g}, {conv}) -> e = {e} ~ {float(e):.4f}, beta* = {b} ~ {float(b):.4f}")
