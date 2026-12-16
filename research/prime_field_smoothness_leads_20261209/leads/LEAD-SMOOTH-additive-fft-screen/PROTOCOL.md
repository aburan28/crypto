# LEAD-SMOOTH-additive-fft-screen

## Lead record

- **Family**: relation screening / structured multipoint evaluation.
- **Disposition**: `designed, not run`; medium-high risk; `[pcc:unverified]`.
- **Title**: Additive-FFT evaluation of Semaev and selector predicates.

## Mechanism

Relation collection repeatedly evaluates the same polynomial predicate on many
candidate coordinates.  Additive FFT algorithms evaluate a polynomial on a
structured additive domain with fewer operations than independent evaluation.

The lead requires an actual applicable domain.  Prime fields do not
automatically supply the binary subspaces used by classical additive FFTs, so
basis/extension construction and any conversion are charged.

## Frozen experiment

1. Freeze one target-conditioned Semaev or selector polynomial and a candidate
   evaluation domain.  Record its additive structure and field representation.
2. Evaluate using a native additive-FFT implementation and direct Horner
   evaluation on identical points.  Compare every output exactly.
3. Measure basis/domain construction, extension-field conversions, transform
   operations, memory and subsequent exact relation verification.
4. Test prime-field additive chains and any required extension separately; do not
   transfer a binary-field complexity statement without an applicable map.
5. Controls: a small structured domain with exhaustive direct evaluation and a
   random unstructured domain where no gain is expected.

## Decision conditions

- **Positive**: all values agree and fully charged `C/R <= 0.90` on the required
  development and holdout sizes, including domain construction.
- **Negative for this protocol**: no applicable structured domain exists in the
  stated field model, or the transform gives no gain beyond A/A.
- **Obstructed**: extension, basis conversion or memory exceeds direct
  evaluation.
- **Inconclusive**: the exhaustive structured-domain control disagrees.

## Boundary

This is an evaluation-stage engineering candidate.  Lower-cost predicate evaluation
does not itself change relation probability or establish a new smoothness
representation.
