# No explicit scalar-compatible global elliptic-surface lift

- **Status:** `open`
- **Kind:** proof gap; implementation gap
- **Affected work:** [five-lane protocol, lane 5b](../research/prime_field_new_leads_execution_20261210/PROTOCOL.md); [additional-lead assessment](../research/prime_field_new_leads_20261210/REPORT.md)
- **Next action owner:** prime-field new-leads execution task T-135
- **Last updated:** 2026-12-10

## Problem

We cannot run the requested height/lattice recovery experiment for arbitrary public
`P,Q` on a prime-field curve because no explicit uniform surface and global-section
construction with a checked specialization and modulo-`r` scalar compatibility
argument has been supplied. A height pairing between marked sections is not by
itself evidence of a discrete-log recovery method.

The original acceptance criterion is an explicit polynomial-bounded public lift
that determines the target modulo `r`, followed by exact tiny known-answer
recovery. That criterion remains unchanged and unmet.

## Evidence and uncertainty

- **Observed:** the constant product surface has degenerate canonical height and
  cannot encode the target scalar. The present lane supplies no second explicit
  family whose specialization is scalar-compatible. No height benchmark was run.
- **Algebraic record:** the section criterion in
  [`research/smoothness_fp_20261205/NOTE.md`](../research/smoothness_fp_20261205/NOTE.md)
  Lemma B shows that, on a surface with known Mordell--Weil generators, finding a
  bounded-height section through a prescribed fibre point is equivalent, up to
  polynomial-time linear algebra, to bounded-coefficient decomposition over the
  specialized generators. Lemma C records that the lattice alone does not carry
  the specialization kernel. These statements apply to the stated rigid-lift
  setting; they are not a universal nonexistence theorem for every surface.
- **Suspected explanation:** unknown. A nonconstant coordinate-built family could
  exist, but an arbitrary integer relation between its global sections would
  still need a separate proof that it determines the requested modular scalar.
- **Missing capability:** explicit surface/section formulas, specialization map,
  height and lattice bounds, candidate-lift bound, and a native scalar-recovery
  checker. No access or resource restriction is the cause of this gap.
- **What this evidence does not establish:** it does not rule out every global
  elliptic-surface family and does not turn a failed construction search into a
  mathematical impossibility result.

## What would unblock it

- [ ] Give one explicit surface and global sections specializing to public `P,Q`,
  with formulas, specialization map, height/lattice dimensions and a bounded
  candidate-lift count.
- [ ] Check modulo-`r` scalar compatibility on tiny
  exact controls, including a constant-product negative control and a wrong
  specialization control, with every recovered `[k]P=Q` checked independently.

These conditions are necessary for the protocol's construction gate and are
sufficient to admit the small recovery experiment. They would not by themselves
establish a cost advantage; construction, inversion, lattice work, candidate
enumeration and verification would still need full accounting.

## Next discriminating step

- **Action or proof obligation:** construct one nonconstant scalar-compatible
  family, or record the precise failed specialization identity for a proposed
  family before considering another.
- **Inputs and controls:** public toy curves only; exhaustive tiny known-answer
  targets; constant-product and wrong-specialization controls.
- **Execution limits and stop condition:** no height benchmark before the
  construction gate; use the five-lane protocol's existing scope and budget if an
  experiment is subsequently admitted.
- **Outcomes and next actions:** a compatible family proceeds to exact recovery;
  scalar incompatibility kills that family; missing formulas leave this problem
  open without a numerical conclusion.
- **Recheck trigger:** a new explicit uniform lift or a new specialization
  lemma.

## Resolution and history

2026-12-10: recorded during the five-lane execution. Unresolved. Completing this
record does not establish a research result. `[pcc:unverified]`
