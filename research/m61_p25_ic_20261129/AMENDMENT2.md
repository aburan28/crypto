# Amendment 2: one-relation-per-target rank (added after the default solves)

Written 2026-11-29 **after** the default-mode `solve` cells of AMENDMENT1 had run and been
read, and after two smoke runs of the new mode by the instrument's author (K = 31 n = 462
unprojected, K = 19 n = 171 projected). It adds an observable; it changes no frozen
prediction and no existing output, and its results are labelled exploratory.

## Why

In every toy cell the default `solve` decomposes a single target into hundreds to millions
of relations, because λ ≫ 1 there. That measures the rank of all decompositions of one
target, which is not the regime of a p^(2/5) index calculus: at B = p^(1/5), λ ≈ (2/3)p^(−1/5)
and each successful trial yields about one relation. The regime that matters is one
relation per target from many independent targets.

## What is added

`p25 solve --one-per-target`: from each target with at least one decomposition, take
exactly one, chosen uniformly from a stream seeded `seed ^ 0x5EEDC0DE5EEDC0DE`; skip
targets with none (counted). Report, for the first B + 16 relations, the rank modulo the
working order, the untouched columns and `dependencies = (B − untouched) − rank`; then keep
adding one relation per target until rank B, reporting `relations_until_full_rank`.
Projected runs (where logarithms are defined) also solve, verify every base log by scalar
multiplication and descend a planted target; unprojected runs (non-cyclic groups at
K = 19, 31) report rank only.

## Expectations stated before these runs

- E1: `dependencies_first_B_plus_extra = 0` in every cell (random sparse ±1 rows of weight 4
  over a large prime field are independent until the touched columns are exhausted).
- E2: `relations_until_full_rank` is close to the coupon-collector time for touching all B
  columns with 4 distinct columns per row, (B/4)(ln B + 0.577), and never below B.

Cells: every K ≤ 31 cell of the protocol, seed 5, extra 16, projected and unprojected
(K = 17: both; K = 19, 31: projected solve and unprojected rank). The instrument change
that added this mode left every previously frozen output byte-identical (checked with
`cmp` against all six default solves and a yield cell).
