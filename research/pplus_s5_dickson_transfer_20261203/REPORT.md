# Implicit S5 transfer: two direct circuit classes stop at base four

Date: 2026-12-04. PR: #6721. Standing: `[pcc:unverified]`.

## Overall result

Two genuinely non-enumerative constructions were derived and stopped by exact
all-`n` recurrences before `m=7`:

1. a separated implicit subresultant circuit whose coefficient operations are
   lifted into the outer Dickson quotient; and
2. a fused gatewise transfer which packs the four mixed Dickson children into
   one split or extension-algebra value.

The first has `W(2n)=4W(n)` even with an unrealistically favorable linear
quotient-operation cost. The second has a theorem-level lower bound of four
base products and four base scalars per arbitrary packed value. Neither meets
the required fixed doubling factor below four for both state and work.
`m=7` remains unadmitted. `[pcc:unverified]`

![Flow of the two scoped base-four obstructions](transfer-obstruction.svg)

## Preflight result

The first genuinely non-enumerative architecture is closed before a costly S5
implementation. It keeps the innermost cyclic resultant as a Dickson-depth
straight-line program and applies a univariate subresultant/half-GCD program at
the middle level. It then lifts every coefficient operation into the outer
degree-`n` Dickson quotient. The program never emits pair coordinates or a
root grid.

Even under the deliberately favorable control in which one outer-quotient
operation costs exactly `n` ordinary-field operations, one complete degree-`n`
coefficient pass costs

```text
W(n) = n * n,
W(2n) = 4 W(n).
```

The strict gate requires one fixed factor below four. This architecture returns
`IMPLICIT_PRS_BASE4_STOP`; `algorithm_pass=0` and `m7_admitted=0`.
`[pcc:unverified]`

This is a source-derived cost identity for the specified separated lift, not a
timing measurement, an arithmetic-circuit lower bound, or a result about every
fused resultant algorithm. A real polynomial multiplier costs more than the
linear control, so changing only that multiplier cannot make this architecture
pass. `[pcc:unverified]`

## Fused four-child packing result

The natural fusion is to evaluate the same child circuit once in a
four-dimensional algebra whose components or conjugates represent the four
mixed child parameter pairs. This covers direct four-lane evaluation,
evaluation/interpolation, `F^4`, and quadratic/biquadratic extension packing.

For any four-dimensional unital algebra `A`, suppose multiplication uses `r`
base-field scalar products. Fixing the left input to `1` expresses the identity
map on `A` as a sum of `r` rank-one maps. Since that identity has rank four,
`r>=4`. An injective linear state representation also needs at least four
base-field scalars. Consequently a gatewise transfer satisfies

```text
M_(t+1) >= 4 M_t,
S_(t+1) >= 4 S_t.
```

Norm formation and witness descent add work and cannot weaken the miss-side
bound. The exact proof and circuit-class definition are in
`PACKING_OBSTRUCTION.md`. This is an all-field argument, not an extrapolation
from the finite transcript. `[pcc:unverified]`

## Exactness boundary

For split, monic `D_n`, the nested scalar resultants in `PROTOCOL.md` are zero
exactly when the target-specialized S5 slice has a constrained leaf triple.
Subresultant cofactors provide the algebraic path for witness descent, and a
nonzero final scalar resultant is a complete miss certificate. These are exact
algebraic semantics, not an executed S5 witness/miss implementation in this
preflight. The full zero/planted-witness/miss controls therefore remain open
for a circuit that clears the recurrence gate. `[pcc:unverified]`

Streaming a constant number of quotient elements has sub-four state, but
retaining the degree-`n` cofactor row for direct witness descent has
`n^2+O(n)` scalar state and its ratio tends to four. Either way, work already
fails the required strict inequality.

## Local replay

The native Rust programs emitted two 17-row transcripts. Separate verifiers
recomputed the coefficient-lift closed forms and, for the packing result, the
left-unit matrix rank over `F_7`, `F_31`, and Prime31. Five release unit tests
passed. Changing `optimistic_lift_work` from `256` to `255` and changing the
declared unit rank from four to three were both rejected. This is deterministic
public replay, not a zero-knowledge proof or signed verification.

- Candidate transcript: `evidence-local/preflight.txt`
- Verifier receipt: `evidence-local/verify.txt`
- Corruption receipt: `evidence-local/corruption.txt`
- Packing transcript: `evidence-local/packing-obstruction.txt`
- Packing verifier: `evidence-local/packing-verify.txt`
- Packing corruption receipt: `evidence-local/packing-corruption.txt`

## Literature consequence

PKM's low-degree composition removes high-degree input equations but leaves the
system-solving term open. Amadori--Pintore--Sala do not execute `m=7`, and their
comparison assumes comparable solver costs. The special-resultant algorithms
price arithmetic in the represented quotient/output degree. The preflight
shows the precise place where applying those tools one variable at a time
reintroduces the quadratic side length. `[pcc:unverified]`

## Remaining boundary

A future candidate must do more than fuse the middle and outer transfers by
packing their four child evaluations. It must discover a global identity that
rewrites or contracts the complete target-specialized S5 circuit before the
four-child interface. No such identity is supplied here, and the result is not
a lower bound for arbitrary arithmetic circuits. The concrete cyclic-resultant
and transfer classes frozen in this protocol are closed at base four; another
factor-base name, larger block, scalar projection, or extension packing does
not reopen them. `[pcc:unverified]`
