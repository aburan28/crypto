# LEAD-MORE-holonomic-telescoping

## Lead record

- **Family**: symbolic summation / target-parametrized relation generation.
- **Disposition**: `proposed_unrun`; very high risk; `[pcc:unverified]`.
- **Title**: Certified holonomic recurrences for target-indexed Semaev relation counts.
- **Repository distinction**: elliptic nets and Lattes dynamics are present;
  this lead instead demands an explicit telescoper/certificate for a declared
  target-indexed finite sum.

## Mechanism and hypothesis

For fixed curve, base and arity, let `N(t)` count base tuples satisfying the
summation polynomial specialized to target coordinate `t`.  If this finite sum
has a low-order recurrence with polynomial coefficients, creative telescoping
could update relation information across targets without re-enumeration.

A recurrence for counts alone is not enough.  Positive closure requires a
certificate and a way to recover actual relation witnesses.  A fitted recurrence
without those objects is only a statistical observation.

## Frozen experiment

1. On small exact fixtures, enumerate `N(t)` for a frozen ordered set of target
   coordinates and `m = 2,3`.  Store every witness so count and relation
   recovery can be audited.
2. Search bounded-order/bounded-degree recurrences using exact linear algebra.
   Freeze the order/degree budget before seeing holdout targets.
3. Where a candidate exists, compute an explicit telescoper and certificate in
   the declared operator algebra; verify the telescoping identity symbolically
   or by complete exact arithmetic at the finite-domain level.
4. Evaluate the recurrence on fresh target indices and compare counts and
   witnesses with complete re-enumeration.  Charge recurrence discovery,
   certification, witness reconstruction and verification.
5. Positive control: a planted hypergeometric finite sum with a known
   telescoper.  Null: a permuted target sequence that should destroy spurious
   low-order fits.

## Decision conditions

- **Positive**: a certified recurrence generalizes to holdout targets, actual
  witnesses are recovered, and total candidate/baseline cost is at most 0.90
  on the declared multi-target component workload.
- **Negative for this protocol**: no certified recurrence exists within the
  frozen budget, or the recurrence predicts counts without usable witnesses.
- **Obstructed**: certification or witness recovery costs more than complete
  re-enumeration.
- **Inconclusive**: the known telescoper control fails or the finite-sum
  semantics are not preserved by the operator construction.

## What this cannot establish

A multi-target recurrence would be a specialized component result, not a cold
one-target win.  Holonomic structure in a planted sum says nothing about
Semaev systems unless the actual target-indexed sum passes the gate.
