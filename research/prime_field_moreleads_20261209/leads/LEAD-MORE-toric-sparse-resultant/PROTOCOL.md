# LEAD-MORE-toric-sparse-resultant

## Lead record

- **Family**: algebraic solver / sparse elimination.
- **Disposition**: `proposed_unrun`; high risk; `[pcc:unverified]`.
- **Title**: Newton-polytope-aware elimination for specialized Semaev systems.
- **Repository distinction**: dense Macaulay, F4/F5 and general resultant work
  are present; this protocol specifically tests toric support-driven matrices
  and their specialization assumptions.

## Mechanism and hypothesis

Semaev polynomials have structured monomial support.  Sparse resultant and
toric Sylvester constructions can produce elimination matrices tailored to
that support rather than to total degree alone.  If the specialized
factor-base system satisfies the required toric assumptions, the matrix could
be smaller than the dense Macaulay/F4 system.

The hypothesis is falsifiable at the matrix level before any ECDLP claim:
either the actual supports yield a smaller exact solver or they do not.

## Frozen experiment

1. For `m = 2,3` smoke systems and then the common curve panel, freeze the
   Semaev generator, factor-base membership/range equations and target
   specialization.  Record every monomial exponent vector.
2. Compute Newton polytopes and mixed-volume/support diagnostics with a tested
   native tool.  Construct the applicable Canny–Emiris or toric Sylvester
   matrix; record saturation, essential-family and nondegeneracy checks.
3. Solve the same system with dense Macaulay/F4 and with the toric matrix.
   Compare row/column counts, nonzeroes, ranks, field operations and memory.
4. Recover all roots in the declared domain and compare the two solution sets
   exactly.  Verify each root against the original curve equations.
5. Controls include a generic sparse system for which the construction is
   valid, a deliberately degenerate specialization, and an A/A dense run.

## Decision conditions

- **Positive**: toric assumptions hold, solution sets match, matrices are
  smaller, and fully charged candidate/baseline field-operation cost is at
  most 0.90 on three consecutive sizes and holdouts.
- **Negative for this protocol**: support structure gives no smaller matrix,
  or required genericity/saturation assumptions fail on the actual systems.
- **Obstructed**: a valid toric solver exists but polytope construction,
  resultant evaluation or root recovery dominates dense elimination.
- **Inconclusive**: the generic positive control fails or solution-set
  comparison is incomplete.

## What this cannot establish

Smaller generic sparse matrices do not establish lower asymptotic ECDLP cost.
The factor-base constraints and specialized coefficients, not just the generic
Semaev support, determine the result.
