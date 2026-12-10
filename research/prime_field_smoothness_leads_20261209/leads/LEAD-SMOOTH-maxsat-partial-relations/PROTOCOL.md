# LEAD-SMOOTH-maxsat-partial-relations

## Lead record

- **Family**: partial relation harvesting / MaxSAT repair.
- **Disposition**: `designed, not run`; high risk; `[pcc:unverified]`.
- **Title**: Soft-constraint near-solutions as repairable decomposition candidates.

## Mechanism

An all-or-nothing SAT query discards near-solutions.  A weighted partial MaxSAT
formulation can retain assignments satisfying most digit/carry constraints and
then repair the remaining violated constraints with exact solving.

The hypothesis is that repair of near-solutions costs less than fresh CDCL on
the full system.  Partial assignments are candidates only; none counts as a
relation until every original equation and curve check passes.

## Frozen experiment

1. Freeze a hard/soft clause split before outcomes, ensuring every original
   constraint remains enforced by the repair stage.  Use present and absent
   decomposition systems.
2. Run weighted partial MaxSAT with frozen weights and seeds.  Record the
   violated-core distribution and hand each near-solution to the same exact
   repair solver.
3. Compare against fresh CDCL, random same-budget partial assignments and local
   search.  Charge MaxSAT solving, every failed repair, fallback and final exact
   verification.
4. Measure exact relations found per total operation, repair success rate and
   independent relation rank.  Absent queries must still receive a complete
   refutation.
5. Controls: a planted near-solution at known Hamming distance and a planted
   unsatisfiable repair core.

## Decision conditions

- **Positive**: repaired witnesses are exact and fully charged `C/R <= 0.90` on
  the required development and holdout sizes, including failed repairs.
- **Negative for this protocol**: near-solutions do not repair more cheaply than
  fresh SAT, or their relation rank is inadequate.
- **Obstructed**: repair search, false partials or complete fallback dominates.
- **Inconclusive**: the planted near-solution is not found or the hard/soft split
  changes the original solution set.

## Boundary

A high clause-satisfaction rate is not a relation yield.  Only exact repaired
witnesses and full-cost reduction count.
