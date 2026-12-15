# LEAD-SMOOTH-drat-frat-refutation

## Lead record

- **Family**: certified SAT absence / proof engineering.
- **Disposition**: `designed, not run`; medium risk; `[pcc:unverified]`.
- **Title**: DRAT/FRAT certificates for absent elliptic-curve decompositions.

## Mechanism

An absent decomposition query should carry an independently checkable
unsatisfiability proof rather than relying on a solver's exit status.  DRAT and
FRAT/LRAT provide such proof formats.  Proof trimming or dependency graphs may
also identify constraints that matter for later queries.

The hypothesis is that certified absence can replace repeated uncertified
solving or unsafe pruning.  Proof production and checking are both charged.

## Frozen experiment

1. Generate present and absent decomposition CNFs with a native exact encoder.
   Establish absence on the smallest fixtures by exhaustive enumeration.
2. Run a proof-producing CDCL solver, emit DRAT and FRAT where supported, and
   check with an independent checker/elaborator.  Record proof bytes, clauses,
   memory and all production/checking operations.
3. Compare against uncertified CDCL and against the Nullstellensatz-refutation
   protocol when the same absent query is available.  Do not compare unrelated
   proof semantics as if they were identical.
4. Test whether trimmed dependency information can be reused only when the
   target-conditioned formula is logically unchanged.
5. Controls: a planted unsat formula, a satisfiable formula with a witness, and
   a deliberately corrupted proof that must be rejected.

## Decision conditions

- **Positive**: every absence is independently certified, corrupted proofs are
  rejected, and total production+checking `C/R <= 0.90` on the declared repeated
  query workload.
- **Negative for this protocol**: proof overhead never pays for itself across
  the frozen workload, while correctness remains intact.
- **Obstructed**: proof size, memory or elaboration exceeds the fixed cap.
- **Inconclusive**: the checker accepts the corrupted proof or absence cannot be
  established on a smoke control.

## Boundary

This is correctness and potentially engineering work, not a new relation source.
A certified absent query does not increase relation density or establish an
ECDLP cost reduction by itself.
