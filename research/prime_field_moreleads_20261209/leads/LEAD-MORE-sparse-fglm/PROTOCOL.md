# LEAD-MORE-sparse-fglm

## Lead record

- **Family**: algebraic solver / zero-dimensional order conversion.
- **Disposition**: `proposed_unrun`; medium-high risk; `[pcc:unverified]`.
- **Title**: Sparse FGLM and Wiedemann conversion for Semaev quotient algebras.
- **Repository distinction**: F4/F5 and linear-algebra engines are studied;
  this lead isolates sparse multiplication-matrix conversion after a frozen
  DRL basis.

## Mechanism and hypothesis

For a zero-dimensional ideal of quotient dimension `D`, dense FGLM conversion
can cost `O(n D^3)` field operations.  Sparse FGLM methods exploit sparse
multiplication matrices and linear recurrence techniques.  The lead is that
Semaev quotient multiplication matrices may have enough persistent sparsity to
reduce the conversion bottleneck.

The shared DRL basis is not free: its cost appears in both arms and in any
end-to-end total.

## Frozen experiment

1. Generate present and absent decomposition systems on the common fixtures.
   Refuse systems that are not zero-dimensional or lack the declared root
   domain; record rather than silently repair such inputs.
2. Compute one frozen DRL basis per system.  Build quotient basis and
   multiplication matrices, recording exact dimensions and nonzero counts.
3. Run dense FGLM and the sparse/Wiedemann variant with identical field and
   root-recovery rules.  Include direct lex/F4 as a second reference where
   available.
4. Compare lex roots and all original-equation checks.  Count basis computation,
   matrix construction, recurrence recovery, root finding and verification.
5. Positive control: a zero-dimensional system with planted sparse multiplication
   matrices.  Null: a support-matched dense multiplication matrix.

## Decision conditions

- **Positive**: roots match exactly and total candidate/baseline cost is at
  most 0.90, including DRL work and verification, on the frozen scaling and
  holdout panels.
- **Negative for this protocol**: multiplication matrices are effectively
  dense or sparse conversion gives no gain beyond A/A.
- **Obstructed**: zero-dimensionality/shape compatibility fails, or `D` makes
  quotient construction infeasible before the comparison.
- **Inconclusive**: the sparse positive control does not win or either arm
  loses roots.

## What this cannot establish

A lower-cost order conversion is a solver-stage cost reduction only.  It does not
lower relation yield requirements or establish an end-to-end ECDLP gain.
