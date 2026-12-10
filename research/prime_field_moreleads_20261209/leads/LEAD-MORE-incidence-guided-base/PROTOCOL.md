# LEAD-MORE-incidence-guided-base

## Lead record

- **Family**: algebraic index calculus / finite-field incidence geometry.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Collinearity-rich factor bases for cheap independent relations.
- **Repository distinction**: prior structured-base leads do not directly test
  the tradeoff between many collinear triples and relation-matrix rank.

## Mechanism and hypothesis

A line through two affine points of a short Weierstrass curve determines the
third intersection and hence a three-point group relation.  A base with many
collinear triples could therefore supply relations with little or no polynomial
solving.  Finite-field incidence results motivate counting such structure, but
their hypotheses do not imply that a small random curve base has it.

The possible benefit is cheaper relation generation.  The possible failure is
that collinear relations are linearly dependent, cover too few residual sums,
or require an expensive search for a special base.

## Frozen experiment

1. Start with the `p = 8191` native smoke fixture, then use the common growing
   panel.  Construct candidate bases from intersections of a frozen small line
   family with each curve; construct random same-size bases as controls.
2. Census every candidate line's curve intersections and record all distinct
   collinear triples.  Recompute each third point and verify the group relation.
3. Build the relation matrix and compute exact rank over several small primes.
   Measure independent relations per group addition and per field operation.
4. Use both bases in the same downstream one-target decomposition pipeline.
   Charge base search, line enumeration, duplicate removal, rank work and all
   misses.  Verify any recovered scalar independently.
5. Positive control: a line family planted to contain a known collinear triple.
   Null: the same number of random lines and random base points.

## Decision conditions

- **Positive**: the structured base yields at least 10% more independent
  relations per group addition and total candidate/baseline cost is at most
  0.90 on the required development and holdout sizes.
- **Negative for this protocol**: extra collinearities are duplicate or
  rank-defective, or no cost gain appears beyond A/A.
- **Obstructed**: relations are valid but finding the base or removing its
  dependencies costs more than ordinary relation generation.
- **Inconclusive**: the planted triple is missed or exact rank cannot be
  computed within the declared resource limit.

## What this cannot establish

Free-looking collinear relations are not automatically independent or useful
for descent.  A relation-count increase without rank and full-cost reduction
is not positive closure.
