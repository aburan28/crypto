# LEAD-SMOOTH-carry-interval-propagation

## Lead record

- **Family**: solver preprocessing / certified abstract interpretation.
- **Disposition**: `designed, not run`; medium-high risk; `[pcc:unverified]`.
- **Title**: Certified carry and digit intervals before SAT/F4 decomposition.

## Mechanism

Digit-presented Semaev systems contain integer range and carry constraints.
Abstract interpretation over intervals, octagons or small polyhedra could shrink
variable domains before the exact solver starts.

The abstraction must be sound: every removed assignment must be impossible in
the concrete system.  A weak or unsound interval domain either gives no gain or
incorrectly removes relations, so both are explicit controls.

## Frozen experiment

1. Freeze the concrete digit/carry semantics and an abstract domain.  Implement
   native propagation to a fixpoint with a fixed iteration/memory cap.
2. Compare propagated domains with exhaustive concrete domains on small systems.
   Every concrete solution must remain inside every computed abstract interval.
3. Run SAT/F4 on the original and propagated systems with identical targets.
   Compare exact solution sets, conflicts, matrix dimensions and total work.
4. Charge abstract-domain construction, propagation, encoding changes, exact
   fallback and verification.  Include carry-heavy and carry-free controls.
5. Positive control: a planted redundant digit range that propagation must
   remove.  Negative control: a boundary solution that must survive.

## Decision conditions

- **Positive**: no concrete solution is lost, the planted redundancy is removed,
  and fully charged `C/R <= 0.90` on the required development and holdout sizes.
- **Negative for this protocol**: intervals are too weak to reduce the exact
  solver, or the gain is within A/A.
- **Obstructed**: fixpoint propagation, encoding growth or exact fallback
  dominates the incumbent.
- **Inconclusive**: the boundary solution is removed or the planted redundancy
  survives.

## Boundary

This is solver preprocessing, not a new smoothness definition.  Sound pruning
can reduce cost only when its own propagation and verification are included.
