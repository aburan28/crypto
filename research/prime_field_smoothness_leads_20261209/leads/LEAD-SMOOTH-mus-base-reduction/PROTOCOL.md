# LEAD-SMOOTH-mus-base-reduction

## Lead record

- **Family**: SAT diagnosis / query reduction.
- **Disposition**: `designed, not run`; high risk; `[pcc:unverified]`.
- **Title**: Minimal unsatisfiable subsets for safe decomposition-query reduction.

## Mechanism

An absent decomposition can contain a much smaller minimal unsatisfiable subset
of constraints.  Extracting that core might identify a reduced system that is
cheaper to solve on later, logically identical queries.

Target changes usually change the formula, so reuse is forbidden unless the
reduced constraints are checked for equivalence for the new target.  MUS extraction,
proof checking and any re-expansion are charged.

## Frozen experiment

1. Generate absent decomposition CNFs and establish absence exactly.  Extract
   minimal or bounded unsatisfiable cores with a native SAT tool.
2. Check minimality by the required satisfiability tests or an independent proof
   checker.  Record core size, extraction work and proof cost.
3. Reuse a core only on targets where the frozen variable/constraint map shows
   logical equivalence.  Compare against full-base CDCL and against arbitrary
   same-size core subsets.
4. Measure total work over the declared repeated-query workload, including MUS
   extraction, equivalence checks, misses and full fallback.
5. Controls: a planted small MUS, a satisfiable target that must not be rejected,
   and a modified target where reuse is invalid.

## Decision conditions

- **Positive**: reduced queries are logically equivalent, the satisfiable control
  is preserved, and fully charged `C/R <= 0.90` on the declared workload.
- **Negative for this protocol**: valid MUS reuse gives no gain beyond A/A or
  arbitrary same-size subsets perform identically.
- **Obstructed**: MUS extraction, minimality checks or proof validation dominates
  repeated CDCL.
- **Inconclusive**: the planted MUS is not found or an invalid reuse is accepted.

## Boundary

A small unsatisfiable core explains absence but does not create a relation or a
smooth point.  This lead is a solver/query component only.
