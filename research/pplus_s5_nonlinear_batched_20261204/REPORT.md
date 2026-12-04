# Nonlinear batched S5 orbit norm

Date: 2026-12-04. Tracking PR #6808; source PR #6815; continuation PR #6818.
Standing: `[pcc:unverified]`.

## Result status

The frozen Rust source and independent verifier compile, and the core algebraic
identity plus exact integer count boundary are checked in Lean. The scientific
producer has **not run**: `scripts/checkpoint.sh gate` requires an S3 resume
checkpoint, while the user froze this lane with no object-storage checkpoint
and S3 is unavailable. No candidate transcript, local timing, or execution
verdict exists yet.

## Construction

For the public Prime31 fixture, let

```text
f(u,v,w)=S5(0,u+u^-1,v+v^-1,w+w^-1,1391443431).
```

The actual two-coordinate Dickson preimages act as
`(u,v,w) -> (+/-u,+/-v,w)`. Splitting by character parity contracts a sign pair
as `A^2-U B^2`, so two nested parity norms form the complete four-child product.
See `PROOF.md` and `nonlinear-orbit-circuit.svg`.

![Nonlinear orbit circuit, dense component comparison, and admission stops](nonlinear-orbit-circuit.svg)

## Frozen component boundary

| arm | interval | base-field products | ratio vs fused | correctness status |
| --- | --- | ---: | ---: | --- |
| paired complete-orbit baseline | two dense convolutions with immediate even descent | 366,868,738 | 1.997831321 | source frozen; execution pending |
| parity/Graeffe circuit | four parity-square convolutions | 183,633,490 | 1.000000000 | source frozen; execution pending |

Cost chain:

```text
C(paired) = full u-flip convolution + descended v-flip convolution
          = 366868738 field products
          -> replace the same four-child product by two parity norms
C(fused)  = four parity-square convolutions
          = 183633490 field products.
```

The replacement preserves the intended coefficient tensor only when the native
candidate and independent verifier agree; that execution obligation is pending.
The exact count reduction is a component arithmetic boundary, not an ECDLP,
complete-query, or wall-clock result. `[pcc:unverified]`

## Admission result

Materializing the result changes widths by
`(L_u,L_v,L_w) -> (2L_u-1,2L_v-1,4L_w-3)`, whose asymptotic state factor is 16.
The product also lacks a zero-child selector. Therefore this representation does
not satisfy the all-depth state/work factor below four, exact witness recovery,
or `m=7` admission requirements. `[pcc:unverified]`

## Reproduction plan

Once the repository checkpoint gate can be satisfied without violating the
frozen no-S3 boundary:

```text
cargo run --release --manifest-path native/Cargo.toml \
  --bin nonlinear-orbit-candidate > evidence-local/CANDIDATE.txt
cargo run --release --manifest-path native/Cargo.toml \
  --bin nonlinear-orbit-verify -- evidence-local/CANDIDATE.txt \
  > evidence-local/VERIFIER.txt
```

The verifier independently reconstructs S5 with a permutation determinant,
recomputes the fused tensor, checks three direct evaluation controls, and binds
the exclusion and stop fields. A separately corrupted transcript must exit
nonzero. Public replay is not a zero-knowledge proof.

## Next discriminating lead

The dense arithmetic win and state loss point to one narrow successor: retain a
factored parity/resultant circuit and answer exact zero plus child selection
without expanding its coefficient tensor. Such a representation must account
for worst-case evaluation work at every Dickson depth; deferring the four leaves
into an uncharged recursive evaluator would only relabel the factor four.
