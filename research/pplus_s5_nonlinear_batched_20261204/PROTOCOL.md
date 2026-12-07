# Protocol: nonlinear batched S5 orbit norm

Date: 2026-12-04. Branch:
`codex/pplus-s5-nonlinear-batched-resultant-20261204`. Draft PR: #6808.
Standing: prospective deterministic local experiment; every result remains
`[pcc:unverified]`.

## Question and boundary

Can the four complete children of a two-coordinate Dickson doubling be
contracted nonlinearly before the previous rank-four linear interface?  In
torus coordinates the actual two-coordinate preimage action is

```text
(u,v,w) -> (+/-u,+/-v,w).
```

For the actual target-specialized Laurent polynomial

```text
f(u,v,w)=S5(a,u+u^-1,v+v^-1,w+w^-1,r),
```

form the orbit norm

```text
N(f)=prod_(epsilon,delta in {+1,-1}) f(epsilon*u,delta*v,w).
```

It is even in `u,v` and descends to a polynomial in `U=u^2,V=v^2,w`.
The experiment compares the strongest obvious paired-orbit construction
`P=f*flip_u(f); N=P*flip_v(P)` with the nonlinear parity/Graeffe circuit

```text
f=A(U,v,w)+u B(U,v,w)
N_u(f)=A^2-U B^2
N(f)=N_v(N_u(f)).
```

This is an actual complete-S5 contraction, not a factor-base replacement,
linear packing, pair enumeration, or S3 query.

## Frozen exact costs

The public fixture is `p=2^31-1`, curve `y^2=x^3-3x+21`, fixed Dickson root
`a=0`, and target `x(G)=1391443431`.  Its Laurent tensor has full dimensions
`17 x 17 x 17`.

For dense schoolbook convolution after descending the first even coordinate,
the paired-orbit baseline uses exactly

```text
M_paired = 17^6 + (17*33*33)^2
         = 366868738
```

base-field products.  The two parity norms use

```text
M_fused = (9*17*17)^2 + (8*17*17)^2
        + (17*17*33)^2 + (17*16*33)^2
        = 183633490.
```

Thus the preregistered exact component-work ratio against this stronger
baseline is `M_paired/M_fused = 1.997831321...`.  A sequential four-factor
construction would use 778,705,587 products and is recorded only as a weaker
control.  The producer must compute identical
coefficient tensors and report process timing separately as a diagnostic.

The all-depth algorithm gate is stricter.  If an input tensor has Laurent
widths `(L_u,L_v,L_w)`, the materialized descended norm has widths

```text
(2*L_u-1, 2*L_v-1, 4*L_w-3).
```

Its state ratio tends 16, not a fixed value below four.  At width 17 the
output has 70,785 scalars: 14.4077 times one input or 3.6019 times four input
lanes.  A pass therefore requires an additional implicit representation that
also supplies exact query semantics; the fused materialization alone cannot
pass.

## Exactness, witness, and miss obligations

The candidate reconstructs actual S5 by numeric interpolation, computes both
paths, and requires coefficient equality.  An independent verifier rebuilds
S5 with a different determinant algorithm, recomputes the fused tensor, and
checks deterministic evaluation identities and a corrupted transcript.

For a complete query algorithm, a nonzero final orbit norm would certify the
four-child miss.  A zero requires a recoverable child selector.  The tested
materialization stores no exact selector beyond its polynomial output, so it
does not meet zero/witness/miss admission even if its component multiplication
is faster.

## Outcomes

- `NONLINEAR_BATCH_PASS`: exact query semantics and symbolic state/work
  doubling factors bounded by one fixed `rho<4`, plus a reproducible component
  advantage.
- `NONLINEAR_ORBIT_STATE16_STOP_WITH_COMPONENT_ADVANTAGE`: the exact fused
  tensor matches and uses fewer products (and may run faster), but the derived
  materialized-state recurrence tends to factor 16 or child recovery is
  incomplete.
- `INDETERMINATE`: any construction, replay, equality, or cost obligation
  remains open.

No finite timing fit can produce `NONLINEAR_BATCH_PASS`; `m=7` remains gated.

## Custody and exclusions

Implementation and verifier are separate native Rust binaries.  Git and draft
PR #6808 are the only source/resume custody channel.  There is no random seed,
S3 query/oracle, pair tensor, root grid, object-storage checkpoint, or
cross-target cache.  Public replay is not zero knowledge.

The shared research KB and Conductor are unavailable in this runtime.  The
preceding PKM, Amadori--Pintore--Sala, Semaev, special-resultant, block-Krylov,
and global-linear-orbit assessments remain the literature boundary; no
novelty-exhaustiveness claim is made.
