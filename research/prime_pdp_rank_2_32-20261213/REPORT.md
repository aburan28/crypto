# Rank closure and e2e descent: the lane's first full-rank cell

Task T-674, 2026-12-13. PR #8091. The lane's oldest gap: PR #7876 and
#7887 both recorded that no measured cell reached full rank, so the batch
table stayed a relation diagnostic. This closes it and extends the e2e
descent to scales where exact order counting is feasible.

## Design

Parameterized prime-field ladder (P_EXP env): exact order counting via the
lane's enumeration, prime-order curve, density-1 Hasse-bound box
(b = 4 n^{1/4}), split-table relations on [k]g targets carrying their known
discrete log as the row right-hand side, rank check over the factor-base
columns, unique-solution solve with row consistency, held-out descent with
two-way verification ([t]g == target and t == k mod n), and a matched rho
reference on the same targets.

Falsification target (declared before running): a recovery counts only
with all phases charged and every scalar checked; a rank cell counts only
at rank == cols; a rung without a measurement is a named gap.

## Measurements (group-addition units, `[pcc:unverified]`)

### 2^24 (p=16777259, prime order n=16773749) -- full pipeline passes

| phase | value |
|---|---|
| order counting | 83s |
| box / cols | b=252, cols=248 |
| split construction | 122016 adds |
| relations | 2000/2000 found, every decomposition re-checked |
| **rank** | **248/248 -- full rank** |
| solve consistency | true |
| descent | 50/50 recovered, verified two ways |
| rho reference | 50/50 recovered, verified |
| e2e/rho | 4.29 |

### 2^28 (p=268435459, prime order n=268420639) -- full pipeline passes

| phase | value |
|---|---|
| order counting | 1516s |
| box / cols | b=508, cols=478 |
| split construction | 455056 adds |
| relations | 1999/2000 found (one miss), every decomposition re-checked |
| **rank** | **478/478 -- full rank** |
| solve consistency | true |
| descent | 50/50 recovered, verified two ways |
| rho reference | 50/50 recovered, verified |
| e2e/rho | 4.70 |

### 2^32 -- launch-pending (named gap)

Order counting at 2^32 scales ~256x from 2^24's 83s to ~6h, beyond this
session's 4-hour background cap. The rung is launch-pending with that exact
reason recorded; the pipeline itself is validated at two scales.

## Findings

1. **The rank gap is closed**: the first measured full-rank cells in the
   lane (248/248 at 2^24, 478/478 at 2^28). The earlier failures were the
   subgroup-size bottleneck of the small batch curves, exactly as PR #7889
   diagnosed.
2. The one relation miss at 2^28 (1999/2000) did not reduce the rank: 1999
   rows still span 478 columns.
3. e2e/rho ~ 4.3-4.7: the one-time construction + collection dominate at
   these sizes; rho is per-target. The cold/warm split is the same shape as
   PR #7896 -- the e2e arm amortizes over the batch, rho wins cold.

## Decision

The lane's relation source is now measured solver-ready at two scales:
full-rank exponent matrices, consistent solves, verified descents, and a
matched rho comparison. Class: engineering [pcc:unverified] -- the missing
rank leg is measured and closed; no new mechanism. The 2^32 rung is
launch-pending on order-counting wall time, not on anything in the pipeline.

## Caveats

- Group-addition units; box construction, root work, hashing, memory
  unpriced and shared.
- Order counting is the lane's exact O(p) enumeration; at 2^32 it dominates
  the wall time (~6h) but not the counted units.
- Deterministic at fixed P_EXP.

## Reproduction

```
cd research/prime_pdp_rank_2_32-20261213/native
P_EXP=24 cargo run --release   # 2^24 rung
P_EXP=28 cargo run --release   # 2^28 rung
```
