# LEAD-SMOOTH-groebner-walk

## Lead record

- **Family**: algebraic solver / Gröbner-fan conversion.
- **Disposition**: `designed, not run`; medium-high risk; `[pcc:unverified]`.
- **Title**: Standard and generic Gröbner walks for Semaev order conversion.

## Mechanism

A Gröbner walk converts a basis by crossing cones in the Gröbner fan, replacing
one dense order conversion with smaller initial-ideal conversions.  The lead is
that Semaev systems may have a short, well-conditioned path from DRL to lex.

The initial DRL basis is shared but charged in any end-to-end comparison.  Every
cone crossing, coefficient growth and root-recovery step is counted.

## Frozen experiment

1. Freeze identical present/absent Semaev systems and one DRL basis per system.
   Record zero-dimensionality and the declared root domain.
2. Run standard and generic walks with frozen weight paths.  Compare with dense
   FGLM, sparse FGLM when applicable, and direct lex/F4.
3. Record cone count, initial-ideal dimensions, field operations, memory and
   coefficient sizes.  Compare exact lex roots and check all original equations.
4. Charge DRL computation, path selection, every crossing, root recovery and
   verification.  Preserve failed paths and memory refusals.
5. Controls: a known short-path ideal, a known long-path ideal, and an A/A FGLM
   conversion.

## Decision conditions

- **Positive**: roots match exactly and fully charged `C/R <= 0.90` on the
  required development and holdout sizes.
- **Negative for this protocol**: neither walk costs less than FGLM/direct lex beyond A/A,
  or the short-path control does not predict actual behavior.
- **Obstructed**: cone explosion, coefficient growth or memory prevents a
  complete conversion.
- **Inconclusive**: the known short-path control fails or roots are lost.

## Boundary

Order conversion is a solver-stage component.  A walk result does not change
relation density or establish an end-to-end ECDLP cost reduction without the full
pipeline comparison.
