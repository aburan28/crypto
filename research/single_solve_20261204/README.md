# X6 — single-solve yield: full rank from two all-solutions solves

Date: 2026-12-04. Campaign NEXT.md item 6, from delphi a4-mythos-w2 (the
single-solve regime, the amended accounting's relaxation of door 1's
budget). Same branch/worktree.

## Claim tested

With a = 1/(m−1)-ish factor-base density (a4's toy constant-absorbing
a ≈ 0.2; the asymptotic 1/6 yields < 1 decomposition per target at b = 31
and no matrix at all — noted below), m = 7, b = 31: one all-solutions
solve per target yields ~10² relations, and 1–2 targets give a full-rank
(n+1)-unknown relation matrix. Kill: rank defect ≥ 20% persisting across
targets (structural dependence of same-R relations).

## Setup (`single_solve.py`)

Certified prime-order curve (p = 1512069187, r = 1511997841, BSGS point
count), |FB| = 60 smallest-x points (a = ln 60 / ln r = 0.194), planted
Q = [secret]P, targets R = αP + βQ with known α, β. All signed 7-term
decompositions of R found by a 3|4 x-coordinate meet-in-the-middle
(136,880 signed 3-sums vs 7,780,216 signed 4-sums, compact array storage,
per-target on-the-fly fold T = R − S4, ± resolved by one y-comparison,
every solution verified on the curve). Relation matrix over
(e_1..e_60, k); rank by Gaussian elimination over F_r.

Two implementation notes for the record: the join's ε-sign convention for
the on-the-fly fold is the opposite of tensor-harvest's list-folded
convention (the first run scored 0 solutions until the on-curve check
exposed it — the check earns its keep); and the factor-base density must
be the toy a ≈ 0.2, not the asymptotic 1/(m−1).

## Results (`single_solve.json`)

| target | solutions | cumulative rows | rank / 61 |
|---|---|---|---|
| 1 | 1,478 | 1,478 | **56** |
| 2 | 1,590 | 3,068 | **61 (full)** |

- **Pass**: full rank from two solves; no persistent defect (the kill
  needed rank ≤ 48 persisting). Same-R relations are NOT structurally
  dependent — the a4 worry is closed at this size.
- Raw solution counts (≈1.5k per target) are ~30× the iid subset count
  (C(60,7)·2^7/r ≈ 47): the split-multiplicity effect measured in X2
  (each true 7-term relation matches through many 3|4 splits of the same
  index multiset). The rank shows the underlying distinct coefficient
  vectors: 56 after one target.
- k-recovery not re-run here (the elimination stopped at the rank count);
  the LA→recovery path is already proven 30/30 in X2 with the identical
  solver. Recorded as such.

## Consequence for the campaign map

The single-solve regime — the a4 amended accounting that relaxes door 1's
requirement from `tw ≤ b/4 @ m ≥ 12` to `tw ≤ b/3 @ m ≥ 7` — is now
empirically grounded at toy size: the relation matrix comes from O(1)
all-solutions solves, so the budget really is the solver width, not
|FB|·T. The remaining question for door 1 is unchanged (X2's generic wall
at 0.458b amortized vs the b/3 budget, and X4/X5's cover/rank program for
the impossibility side).

## Reproduction

    python3 research/single_solve_20261204/single_solve.py   # ~15 min
