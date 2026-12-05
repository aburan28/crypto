# Protocol: global linear-orbit contraction of target-specialized S5

Date: 2026-12-04. Branch:
`codex/pplus-s5-global-contraction-20261204`. Draft PR: #6732.
Standing: prospective deterministic local experiment; every result is
`[pcc:unverified]`.

## Question

Can the complete target-specialized fifth summation polynomial be contracted
*before* a two-selector Dickson doubling emits four child circuits?  The first
narrow candidate is a linear whole-orbit transfer in norm-one torus
coordinates.  This is structurally different from coefficient lifting,
block projection, explicit pair state, and gatewise four-dimensional packing.

Write `x(z)=z+z^-1` and let

```text
f(u,v,w)=S5(a, x(u), x(v), x(w), r).
```

At a two-selector cyclic split, the four complete child polynomials are

```text
f00=f(u,v,w),       f10=f(alpha*u,v,w),
f01=f(u,beta*v,w),  f11=f(alpha*u,beta*v,w),
```

where `alpha` and `beta` are nonidentity coset multipliers.  The candidate
asks whether these four *whole S5 polynomials* have coefficient-span rank at
most three over the relevant coefficient field, and whether that contraction
is closed under the cyclic resultant.

## Exact diagnostic

The native candidate independently constructs the actual S5 polynomial over
`p=2^31-1`, specializes the public target and fixed public Dickson root,
performs the Laurent substitutions, and computes:

1. the exact sparse Laurent support and all coefficients;
2. all three ordinary coefficient flattening ranks;
3. the rank of the four translated coefficient vectors for frozen
   nonidentity torus phases; and
4. a four-column minor whose determinant certifies rank four, or a complete
   rank-at-most-three decomposition.

The verifier uses a separately written S5 construction and elimination
routine.  It checks every claimed minor coefficient, determinant, rank, and a
one-field-element corruption canary.  Finite rank data alone cannot establish
an all-depth algorithm.

## Strict outcomes

- `GLOBAL_LINEAR_ORBIT_CANDIDATE` requires rank at most three at every checked
  specialization **and** a symbolic all-depth recurrence with fixed state and
  ordinary-field work doubling factors below four.  It must additionally give
  an exact empty-inclusive zero decision, direct leaf-witness recovery, and a
  checkable complete miss.
- `GLOBAL_LINEAR_ORBIT_BASE4_STOP` requires a symbolic nonzero four-by-four
  coefficient minor for the actual S5 orbit.  It closes only linear encodings
  that retain enough of these four complete child polynomials to apply the
  cyclic-resultant transfer and descend to a child.  It is not a lower bound
  for nonlinear identities or arbitrary arithmetic circuits.
- `INDETERMINATE` applies if construction independence, symbolic scope, exact
  query semantics, or the ordinary-field ledger is incomplete.

No finite fitted ratio can produce a pass.  A low polynomial tensor rank is
not itself a zero-query algorithm.  `m=7` stays downstream unless every pass
obligation is proved and replayed.

## Prohibited mechanisms and custody

There is no S3 query/oracle, randomized seed, pair enumeration, root grid,
cross-target cache, or object-storage checkpoint.  Public Git commits and PR
#6732 are the source/resume custody channel.  All data are public, so the proof
model is deterministic replay rather than zero knowledge.

## Prior boundary and sources

Repository sources read before design:

- `pplus_s5_special_resultant_20261202`: scalar recurrence state grows by four;
- `pplus_s5_block_krylov_20261202`: the tested operator saturates unordered-pair state;
- `pplus_s5_invariant_norm_20261203`: explicit swap-invariant state remains quadratic;
- `pplus_s5_dickson_transfer_20261203`: separated lifting and gatewise packing stop at four; and
- `problems/prime31-exact-pair-spectrum-query.md`: exact subquadratic query remains open.

The shared research KB and Conductor are unavailable in this runtime.  The
PKM and Amadori--Pintore--Sala papers leave the relevant system-solving cost
uninstantiated; Semaev supplies the exact summation-polynomial criterion, not
this contraction; fast special-resultant work is charged in represented
quotient/output degree.  No novelty or literature-exhaustiveness claim is made.
