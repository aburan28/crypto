# Closure protocol for the decomposition-envelope representation

**Status**: designed, not run; `[pcc:unverified]`.

## Question

Can the exact decomposition envelope be computed or factored more cheaply than
the matched enumeration/Semaev reference, while preserving every required
relation witness?

## Frozen inputs

1. Use public synthetic short Weierstrass curves at `p = 13, 31, 127` for
   exhaustive controls, then the known Mersenne primes `2^13-1`, `2^17-1`,
   `2^19-1` and `2^31-1` for growing-size comparisons.
2. Record curve, subgroup, generator, factor base, arity, sign/order convention,
   exceptional points and target coordinates.  Targets enter without their
   known fixture scalars.
3. Freeze all curve/base/target/label/projection streams before outcomes using
   `SHA256("decomposition-envelope-20261209/<stream>/v1")`.  Use fresh holdout
   seeds after any tuning.
4. Freeze the algebraic label and test witness separation on every control.  If
   labels collide, use a separating projection or record the missing inverse;
   never count a collision as a unique witness.

## Arms

- **A — exhaustive envelope**: enumerate `W_m(V,Q)`, compute each label, form the
  envelope, and factor it.  This is the correctness and cost reference.
- **B — resultant envelope**: compute the same envelope by exact elimination from
  the Semaev/factor-base system, without using the enumerated witness set.
- **C — dual-restricted envelope**: add the frozen dual-tangent selector and
  compute the restricted envelope.  Measure its missed-relation set explicitly.
- **D — squarefree existence envelope**: compute only the squarefree existence
  object when witness recovery is not required.  Do not compare this arm as if
  it recovered witnesses.

## Correctness gates

1. Empty relation set gives envelope `1`; a planted present relation gives a
   root that recovers that relation.
2. Every root maps to an exact curve relation; every required relation appears
   with its declared multiplicity.
3. Duplicate labels, repeated points, negation, identity and vertical/exceptional
   charts are tested explicitly.
4. The translation control confirms that a nonzero translation-invariant base is
   impossible on a prime-order proper subset; no free target reuse is claimed.
5. Every completed DLP follow-up checks `[k]G=Q` independently.

## Measurements

Record envelope degree, coefficient sizes, roots, multiplicities, missed
relations, independent relation rank, field/group/native operations, memory and
wall time.  Charge base setup, label construction, elimination, factorization,
misses, witness recovery and final verification.  Use the `w = 0, 0.1, 1` GAE
band for unpriced native work.  Cold one-target cost is primary; any reusable
setup or multi-target amortization is reported separately.

## Closure conditions

- **Positive**: a direct arm recovers every required relation, all controls pass,
  and fully charged candidate/reference cost is at most `0.90` on at least three
  consecutive development sizes and fresh holdouts.  Arm D may close positive
  only for the explicitly weaker existence-only component.
- **Negative for this protocol**: the resultant arm reproduces the incumbent at
  no lower cost, or no direct arm costs less than enumeration beyond A/A.  This does not
  establish that no other envelope algorithm exists.
- **Obstructed**: envelope degree, coefficient growth, memory, factorization or
  witness recovery exceeds the incumbent before a complete comparison.
- **Inconclusive**: the planted present/absent controls fail, labels do not
  separate witnesses, or the exact systems cannot be compared.

## Interpretation

A valid envelope identity is enabling mathematics, not a speed result.  If arm B
is only the incumbent resultant solver, record that equivalence and do not call
the representation an algorithmic cost reduction.  A positive component outcome
requires a fresh full-pipeline protocol before any matched-rho comparison.
