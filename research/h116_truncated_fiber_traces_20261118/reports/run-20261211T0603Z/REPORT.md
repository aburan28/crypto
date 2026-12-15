---
title: "H116 rational-subgroup Frobenius return-cohomology OOS result"
date: "2026-12-11"
geometry: margin=0.58in
fontsize: 9pt
---

Status: qualified mechanism-level result; claims remain `[pcc:unverified]`.

# Requested scope and execution

Protocol `H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007` froze a
coordinate-only test of the canonical Frobenius return class on every nonzero
rational target of four different-`j`, odd-prime-order OOS curves, at levels
`2^1` through `2^8`. The exact population was 1,394 targets and 11,152
target/level cells. The control exhaustively scanned 328 nonsingular curves
over `p in {5,7,11,13}`, including every rational point at levels `2^1`
through `2^4`.

The corrected producer source was pushed before its qualified run. Two
executions produced byte-identical result SHA-256
`396f9e651c865f815c89989af0a688885b5c84d354c077289f58a39766ece6bb`.

![Candidate and even-order control](return-cohomology-result.png){width=82%}

# Observed result

Every one of the 11,152 candidate cells has exactly one rational division
point and zero canonical return class. The only two maps from the singleton
output alphabet to scalar parity each match 5,576/11,152; neither is exact.

The discriminating control contains both outcomes: 9,326 zero-class and 6,514
nonzero-class cells among 15,840 cells. The retained zero-class probe is
`p=5,A=0,B=1,Q=O,s=1` with two rational preimages. The retained nonzero-class
probe is the same curve with `Q=(2,2),s=1` and zero rational preimages. The
class-23 and class-27 affine fixtures each have zero fixed points.

# Formal and independent validation

The integrated Lean theorem `rationalSubgroup_returnCocycle_isCoboundary`
proves that an explicit certificate `m*u=1+k*r`, together with `[r]Q=0`,
constructs `R=[u]Q` with `[m]R=Q`; if Frobenius fixes `Q`, it fixes `R`, and
every division lift's return displacement is the `(Frob-I)` coboundary of its
difference from `R`. [pcc:unverified] The focused pinned-Mathlib build completed 1,290 jobs.
The new declarations use only standard kernel axioms and no `sorryAx`, custom
axiom or `native_decide`.

The separately structured Rust verifier rebuilt all curves, used
repeated-addition division tables, recomputed all coordinate digests and the
complete even-order histogram, and passed both result files with 4,396,352
repeated-addition steps. It rejected the three frozen mutations with exit 1:

| Mutation | Verifier rejection |
|---|---|
| one inverse changed to `u+1` | `row inverse mismatch` |
| one unique-preimage count changed to zero | `curve-level counts mismatch` |
| one control class flipped with count retained | `control probe class mismatch` |

# Exact cost ledger

Known-scalar construction of the frozen input coordinates is separated from
the coordinate-only evaluator. Across 11,152 cells:

| Component | Field adds | Field muls | Field invs | Point adds | Scalar bits |
|---|---:|---:|---:|---:|---:|
| input construction | 655,680 | 1,993,688 | 109,280 | 120,432 | 85,056 |
| coordinate evaluator | 1,727,776 | 5,310,390 | 286,104 | 330,712 | 257,706 |
| division-map check | 301,104 | 962,856 | 50,184 | 61,512 | 61,512 |
| even-order control | 195,696 | 407,648 | 30,980 | 55,440 | 55,440 |

Setup additionally used 5,966 field additions, 643,639 multiplications, 39
inversions, 47 point additions and 632,932 enumerated pairs. The total producer
ledger is retained in the result JSON. No wall-time or speed comparison was
admitted.

# Corrected-source receipt

The first source-frozen output was also byte-identical and independently
replayed, but it was retained as contract-unqualified because target generation
was charged inside the evaluator bucket and producer-side coordinate parsing
was missing. Erratum `H116-RETURN-COHOMOLOGY-SOURCE-ERRATUM-001` changed only
that partition and added exact serialization round trips. Every scientific
field, all 32 coordinate digests and the total operation ledger remained
identical after correction. The unqualified result hash is
`34fbd64ceff6eebfc4152bb604e15f5c3e68b216a1f5dabf819723637844c296`.

# Evidence boundary and next lead

This establishes the direct canonical return-cohomology obstruction under the
stated rational, finite, odd-order and coprime-division hypotheses. It does not
say that every non-rational return-phase invariant is trivial. The distinct
next experiment is relative holonomy on a non-rational Frobenius orbit or a
simultaneous extension-field orbit invariant, where selecting the rational
`[2^-s]Q` point does not annihilate the relative class.

The evidence supplies no scalar recovery, generic ECDLP algorithm,
subexponential runtime or speed improvement. Exact artifacts and receipts are
under `evidence/h116-return-cohomology-oos-20261211/`. [pcc:unverified]
