# LEAD-SMOOTH-zeta-subset-tables

## Lead record

- **Family**: generic decomposition / subset transforms.
- **Disposition**: `designed, not run`; high risk; `[pcc:unverified]`.
- **Title**: Zeta/Möbius transforms for subset-conditioned relation tables.

## Mechanism

Subset convolution uses ranked zeta transforms and Möbius inversion to compute
subset-conditioned convolutions in `O(n^2 2^n)` ring operations rather than
naive `O(3^n)` enumeration.  A relation table whose queries are genuinely
subset-convolution queries could inherit that cost reduction.

The group-sum table must first be expressed in the required subset semantics.
A different group operation cannot simply be substituted into the subset
convolution theorem.

## Frozen experiment

1. Freeze a small factor-base subset lattice and define the exact table query,
   including signs, canonical order and target conditioning.
2. Compute the table by direct enumeration and by ranked zeta/Möbius transforms.
   Compare every entry and recover the underlying point witnesses.
3. Measure transform operations, ring-element sizes, memory, witness recovery
   and exact curve verification.  Charge construction of the subset lattice.
4. Compare against the incumbent meet-in-the-middle or pair-table oracle on the
   same residual queries, including misses.
5. Controls: a known subset-convolution identity and a deliberately mismatched
   group-sum query that must be rejected as outside the theorem.

## Decision conditions

- **Positive**: the table semantics match exactly, witnesses recover, and fully
  charged `C/R <= 0.90` on the required development and holdout sizes.
- **Negative for this protocol**: the desired group-sum query is not a subset
  convolution or the transform gives no gain beyond A/A.
- **Obstructed**: subset-lattice memory, ring growth or witness recovery
  dominates direct enumeration.
- **Inconclusive**: the known transform identity fails or the mismatched control
  is incorrectly accepted.

## Boundary

This is generic decomposition unless a separate algebraic relation source is
provided.  A transform cost reduction does not by itself change the generic-group
boundary.
