# LEAD-MORE-additive-energy-oracle

## Lead record

- **Family**: generic decomposition / additive combinatorics.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Popular sums and additive energy as a target-decomposition oracle.
- **Repository distinction**: the reviewed inventory contains generic tables,
  k-tree joins and structured bases, but not an oracle selected by measured
  representation multiplicity `r_k(R)`.

## Mechanism and hypothesis

For a fixed factor base `V`, let `r_k(R)` be the number of ordered `k`-tuples
of base points whose group sum is `R`.  The additive-energy statistic
`E_k(V) = sum_R r_k(R)^2` measures repeated sums.  A table containing only
sums with `r_k(R) >= tau` might answer a useful fraction of residual queries
without enumerating all `k`-sums.

The hypothesis is not merely that energy varies.  It is that popular sums
produce enough **correct, independent** decompositions to pay for their census
and table while preserving target coverage.  High multiplicity can instead
reduce coverage and relation rank; both are measured.

## Frozen experiment

1. On the common four-prime panel, generate several bases per curve with
   `|V|` chosen so exact pair and triple censuses fit the native memory cap.
2. Compute full `r_2` and `r_3` histograms with canonical signs/order.  Compare
   with cardinality-matched random subsets of the same curve and with a
   support-matched random-label null.
3. For `tau` frozen before outcomes, build popular-sum tables and query a
   frozen sequence of coordinate-only residuals.  Fall back to the identical
   uniform table after a miss.
4. Verify every returned tuple by group arithmetic.  Measure unique residual
   coverage, relation rank, table bytes, misses and all setup/query work.
5. Positive control: plant a duplicated-sum family whose popular sums are
   known.  A/A control: run the uniform oracle against itself.

## Decision conditions

- **Positive**: popular-table hit rate is at least 5%, independent-relation
  yield does not decrease, and fully charged candidate/baseline cost is at
  most 0.90 on three consecutive sizes and fresh holdouts.
- **Negative for this protocol**: hit rate is below 1%, or any yield gain is
  erased by coverage/rank loss across the frozen panel.
- **Obstructed**: popular sums exist but census, memory or fallback cost
  exceeds the uniform oracle.
- **Inconclusive**: the planted control is missed, the null is malformed, or
  the census is incomplete.

## What this cannot establish

A table populated by generic group sums remains a generic-decomposition
method.  Even a positive component result does not change the generic-group
boundary or establish an algebraic Semaev cost reduction.
