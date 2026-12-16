# LEAD-MORE-blocking-set-base

## Lead record

- **Family**: factor-base design / finite geometry.
- **Disposition**: `proposed_unrun`; very high risk; `[pcc:unverified]`.
- **Title**: Blocking-set-inspired coverage guarantees for three-point relations.
- **Repository distinction**: structured-base and cover leads are present;
  this lead tests an explicit line-coverage guarantee and its known size
  obstruction on actual elliptic-curve points.

## Mechanism and hypothesis

A projective blocking set meets every line.  On a cubic curve, each such line
also determines a three-point relation.  If a small subset of curve points had
a useful blocking or partial-blocking property, it could guarantee relation
coverage without random search.

The likely obstruction is size: nontrivial prime-plane blocking sets are large,
and a full guarantee may be incompatible with a small index-calculus base.
The experiment therefore measures partial coverage and rank rather than
assuming that a finite-geometry theorem applies.

## Frozen experiment

1. On small curves, construct candidate bases from known line/arc/blocking
   patterns and random same-size controls.  Record whether every candidate point
   actually lies on the target curve.
2. Census all lines determined by the frozen ambient point set.  Measure lines
   meeting the base, intersection multiplicity, resulting checked three-point
   relations, residual coverage and exact relation rank.
3. Compare against the finite-geometry lower-bound regime applicable to the
   candidate.  Distinguish full blocking, partial blocking and merely increased
   collinearity.
4. Charge candidate construction, complete line census, duplicate relations,
   rank and any downstream decomposition.  Test whether a local construction
   avoids the full census.
5. Positive control: a small projective plane with a known blocking set.  Null:
   random points of identical cardinality.

## Decision conditions

- **Positive**: a coverage proof applies at the tested size, enough
  independent relations result, and fully charged candidate/baseline cost is
  at most 0.90 on the frozen panel and holdouts.
- **Negative for this protocol**: useful coverage requires near-`p` points or
  the resulting relations are too dependent to help.
- **Obstructed**: the applicable finite-geometry lower bound or base
  construction exceeds the index-calculus base budget.
- **Inconclusive**: the known blocking-set control fails or the line census is
  incomplete.

## What this cannot establish

Meeting many lines is not the same as producing independent relations or
covering target residuals.  A finite-geometry guarantee at toy size does not
override the asymptotic base-size obstruction.
