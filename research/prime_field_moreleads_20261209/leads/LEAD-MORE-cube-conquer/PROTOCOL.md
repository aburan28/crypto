# LEAD-MORE-cube-conquer

## Lead record

- **Family**: SAT solver / lookahead partitioning.
- **Disposition**: `proposed_unrun`; medium-high risk; `[pcc:unverified]`.
- **Title**: Digit-aware cube-and-conquer for prime-field decomposition systems.
- **Repository distinction**: existing SAT leads do not isolate lookahead cube
  generation and complete cube costs as a matched solver arm.

## Mechanism and hypothesis

Lookahead on carry and high-impact digit variables may partition a hard Semaev
CNF into easier cubes.  CDCL then handles each cube independently.  The lead is
that digit-aware cubing reduces total work rather than merely moving it into
partitioning.

The comparison is single-process first.  Parallel wall-time gains are a
separate experiment and cannot hide the sum of work over all cubes.

## Frozen experiment

1. Freeze one CNF per present/absent decomposition query and a variable map
   identifying digit, carry and auxiliary variables.
2. Generate cubes with a fixed lookahead rule and cutoff.  Record the complete
   cube tree, preprocessing and learned-clause policy.
3. Conquer every cube with the same CDCL binary and settings as the baseline.
   Do not stop after a favorable subset; a satisfying cube terminates only when
   its witness has been exactly checked.
4. Count lookahead evaluations, cube count, per-cube conflicts/propagations,
   duplicated clauses, total CPU operations and peak memory.  Compare with
   uncubed CDCL and random-variable cubing.
5. Positive control: a planted formula whose known bottleneck variable is
   selected by lookahead.  A/A control: CDCL against itself.

## Decision conditions

- **Positive**: candidate/baseline total counted solver work is at most 0.90
  on the frozen panel and holdouts; any wall claim additionally passes the
  repository's isolated paired timing rules.
- **Negative for this protocol**: cubing plus every cube solve fails to reduce cost
  on CDCL beyond A/A, or digit-aware and random cubing are indistinguishable.
- **Obstructed**: cube count, clause duplication or memory exceeds the fixed
  cap before a complete answer.
- **Inconclusive**: the lookahead positive control fails or not all cubes are
  accounted.

## What this cannot establish

A parallel makespan cost reduction without reduced total work is engineering at
most, and is not an asymptotic decomposition cost reduction.
