# Implicit S5 transfer: the separated coefficient lift stops at base four

Date: 2026-12-03. Draft PR: #6721. Standing: `[pcc:unverified]`.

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

The native Rust candidate emitted 17 exact rows, `n=1` through `65536`. A
separately written verifier recomputed the closed forms and every adjacent
recurrence, then accepted. Changing `optimistic_lift_work` from `256` to `255`
at `n=16` was rejected. Three release unit tests passed. This is deterministic
public replay, not a zero-knowledge proof or signed verification.

- Candidate transcript: `evidence-local/preflight.txt`
- Verifier receipt: `evidence-local/verify.txt`
- Corruption receipt: `evidence-local/corruption.txt`

## Literature consequence

PKM's low-degree composition removes high-degree input equations but leaves the
system-solving term open. Amadori--Pintore--Sala do not execute `m=7`, and their
comparison assumes comparable solver costs. The special-resultant algorithms
price arithmetic in the represented quotient/output degree. The preflight
shows the precise place where applying those tools one variable at a time
reintroduces the quadratic side length. `[pcc:unverified]`

## Next lead

The next admissible design must fuse the middle and outer transfers. It may not
perform a degree-`n` coefficient pass whose coefficients are independently
lifted into a degree-`n` quotient. The narrow target is a direct scalar
two-dimensional cyclic resultant with a transposed evaluation/remainder tree
whose retained boundary and total ordinary-field work both have derived
doubling factor below four, while preserving subresultant information needed
for witness descent. If its boundary becomes a length-`n^2` vector, this same
stop applies without another target run. `[pcc:unverified]`
