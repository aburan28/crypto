# LEAD-SMOOTH-lsh-pair-filter

## Lead record

- **Family**: generic decomposition / locality-sensitive candidate generation.
- **Disposition**: `designed, not run`; high risk; `[pcc:unverified]`.
- **Title**: Locality-sensitive filtering before exact pair-table collision checks.

## Mechanism

Pair-table decomposition spends probes on candidates that are not exact group
collisions.  A locality-sensitive hash could concentrate probes on candidates
whose coordinate/digit features are close to a target-dependent pattern.

Exact group equality has no natural approximate metric.  The lead therefore
requires a frozen feature map and a measured recall bound.  LSH output is only a
candidate set; every candidate receives an exact curve/group check.

## Frozen experiment

1. Freeze the feature map, hash family, bucket counts and target-independent
   table.  Record why the chosen proximity predicate could correlate with an
   exact decomposition rather than merely with coordinate similarity.
2. Generate candidates by LSH and by uniform pair-table probes on identical
   residuals.  Measure true-candidate recall, false positives, bucket sizes and
   exact checks.
3. Charge feature construction, hash tables, all probes, false positives,
   fallback and final verification.  Compare against uniform and random-feature
   controls.
4. Include planted exact collisions and adversarial near-feature non-collisions.
   Any missed planted collision lowers measured recall and is retained.
5. Report cold one-target cost and any table amortization separately.

## Decision conditions

- **Positive**: candidate recall meets the frozen bound and fully charged
  `C/R <= 0.90` on the required development and holdout sizes.
- **Negative for this protocol**: recall is inadequate or filtering gives no
  gain beyond uniform/random-feature A/A controls.
- **Obstructed**: hash storage, false positives or exact fallback dominates.
- **Inconclusive**: planted collisions are missed by the harness itself or the
  feature map is not equivalent across arms.

## Boundary

Coordinate proximity is not group proximity.  Without measured recall and exact
verification, LSH is not a decomposition oracle.  Any positive result remains
in the generic-decomposition track.
