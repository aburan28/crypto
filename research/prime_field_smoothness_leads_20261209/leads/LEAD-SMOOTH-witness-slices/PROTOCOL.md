# LEAD-SMOOTH-witness-slices

## Lead record

- **Family**: algebraic geometry / reusable witness components.
- **Disposition**: `designed, not run`; very high risk; `[pcc:unverified]`.
- **Title**: Exact finite-field witness slices for target-conditioned Semaev systems.

## Mechanism

Witness sets represent solution components by intersections with generic linear
spaces.  An exact finite-field analogue could slice a target-independent Semaev
component once, then transport or specialize the slice to answer target
membership without a full solve.

Complex numerical path tracking is not itself applicable.  The experiment must
use exact finite-field algebra and account for component degree, singularities,
non-generic targets and witness recovery.

## Frozen experiment

1. Freeze a target-parametrized Semaev system and its factor-base constraints.
   Identify actual components on small exhaustive fixtures before choosing a
   slice.
2. Construct exact linear slices under frozen seeds.  Record component degrees,
   witness points, multiplicities and any missed components.
3. For each coordinate-only target, attempt exact membership/recovery using the
   stored slices.  Compare with a full F4 solve on the same target.
4. Charge slice construction, component tracking, specialization, failed target
   paths, root recovery and verification.  Report cold one-target cost and any
   multi-target amortization separately.
5. Controls: a planted known component with known witness set, a non-generic
   target slice, and a random target null.

## Decision conditions

- **Positive**: slices recover every target root without missed components and
  fully charged `C/R <= 0.90` on the required development and holdout sizes.
- **Negative for this protocol**: slices miss components or provide no cheaper
  exact membership than full solving.
- **Obstructed**: component degree, singular tracking or recovery dominates.
- **Inconclusive**: the planted witness-set control fails or the exact component
  decomposition is incomplete.

## Boundary

A witness slice is a reusable representation only if it recovers actual target
relations.  Component counts or numerical path analogies without that recovery
are not positive results.
