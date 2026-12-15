# H122 cubic trace-torsor Frobenius-simplex registration

Study ID: `H122-CUBIC-TRACE-TORSOR-FROBENIUS-SIMPLEX-001`

Status: registered before selecting a panel, implementing cubic-field
arithmetic, or computing any candidate observable against a scalar label.
This is a bounded coordinate-section experiment, not an index-calculus
relation sampler or an ECDLP algorithm. [pcc:unverified]

## Proposed mechanism

Let `E/F_p` be a short Weierstrass curve, let `F` denote `p`-power
Frobenius on `E(F_(p^3))`, and let `Q` be a nonzero point in an odd
prime-order rational subgroup.  H122 studies the degree-three trace torsor

```text
X_Q = {P in E(F_(p^3)) : P + F(P) + F^2(P) = Q}.
```

The primary section will be the least coefficient tuple among the points of
`X_Q` with exact Frobenius-orbit length three, in one field presentation
frozen before outcomes.  It accepts `Q` only through its public coordinates.
For `P=s(Q)`, form the affine Frobenius triangle and its determinant

```text
D(P) = det [[1, x(P),      y(P)],
            [1, x(F(P)),   y(F(P))],
            [1, x(F^2(P)), y(F^2(P))]].
```

A cyclic row permutation fixes the determinant, so `D(P)` is in `F_p`.
Negating all three points negates it.  On a `p=3 mod 4` panel, its quadratic
character therefore gives an oriented bit.  The frozen experiment will ask
whether that bit, up to one global polarity, is exact or associated with
scalar parity.  A nonexact result will be retained without fitting a new
section, character, ordering, or decoder.

Translation by the rational third `R=[3^-1 mod r]Q` identifies `X_Q` with
the trace-zero kernel.  Consequently the abstract torsor contains no target
information beyond its translate; only the non-geometric coordinate section
can introduce target dependence.  This group-theoretic fact is a control and
formal obligation, not a novelty claim.

## Sources checked and overlap boundary

The shared research-KB MCP namespace was not loaded, and
`scripts/research-kb status` reported `no executable found` on 2026-12-13.
The fallback review used current default-branch GitHub code search, the
owner-private 341-record research ledger, repository history, and the
following complete primary sources:

- Gorla--Massierer, [*Point compression for the trace zero subgroup over a
  small degree extension field*](https://arxiv.org/abs/1403.0126).  It gives
  symmetric Frobenius-orbit coordinates and efficient compression and
  decompression for cubic trace-zero points.  Frobenius conjugates are
  deliberately identified by that representation.
- Gorla--Massierer, [*Index calculus in the trace zero
  variety*](https://arxiv.org/abs/1405.1059).  It treats the two-dimensional
  cubic trace-zero variety, explicit equations, and an index-calculus
  algorithm.  H122 does not use a factor base, relations, or that solver.
- The current repository's
  [`generalized_jacobian_degree_three_census_20261209`](../generalized_jacobian_degree_three_census_20261209/RESULTS.md)
  counts every Frobenius support type in a degree-three divisor fiber and
  proves a negation-pair constraint for a selected torsion section.  That is
  a divisor/rigidification construction, not the single-point trace-torsor
  section proposed here.
- The already frozen but unexecuted Lane 5a of
  [`prime_field_new_leads_execution_20261210`](../prime_field_new_leads_execution_20261210/PROTOCOL.md)
  asks whether a selected generalized-Jacobian section improves split support
  and relation rank.  H122 will not claim that section or question as new and
  will not produce relations.
- H117--H120 use quadratic trace fibers, relative holonomy, smooth subgroup
  indices, and linear recurrence spectra.  H122 uses a cubic orbit determinant
  and will not reuse any of their fitted targets or candidate sequences.

Trace-zero varieties, cubic compression, the trace-torsor translation, the
determinant's cyclic symmetry, and quadratic characters are established
mathematics.  The scoped new experiment is the frozen odd-prime cubic
coordinate section, its oriented determinant bit, coordinate/model controls,
complete operation ledger, independent replay, mutation refusals, and formal
claim boundary.  The search receipt is not a priority or absence proof.
[pcc:unverified]

## Pre-outcome requirements

1. A structural selector chooses a fresh `p=3 mod 4`, prime-order toy panel
   without constructing `F_(p^3)` or a candidate bit.
2. The exact field polynomial, coefficient order, section, total exceptional
   handling, labels, nulls, seeds, controls, costs, and decision rule are
   committed before a scalar-labelled run.
3. A native Rust producer and separately structured verifier reconstruct every
   target from coordinates.  At least four semantic corruptions must be
   rejected.
4. Lean formalizes the trace-fiber translation and the determinant's cyclic
   and negation laws without `sorry`, axioms, or `native_decide`.
5. Every target is public toy data.  No production key or third-party target
   is in scope.

An exact toy bit would only justify a separately frozen growing-size and
recursive-recovery study.  Association alone cannot establish scalar
recovery or a complexity bound. [pcc:unverified]
