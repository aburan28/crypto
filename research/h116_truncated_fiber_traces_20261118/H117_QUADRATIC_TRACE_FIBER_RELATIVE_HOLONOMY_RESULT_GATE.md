# H117 quadratic trace-fiber relative-holonomy result gate

Protocol: `H117-QUADRATIC-TRACE-FIBER-RELATIVE-HOLONOMY-OOS-001`

Status: **`CALIBRATED_NONEXACT` local producer evidence**. This gate records
the frozen candidate and controls without fitting a replacement.
[pcc:unverified]

## Pre-result chain

| Gate | Commit |
| --- | --- |
| Registration | `81e231b8c5` |
| Protocol, inputs and seeds | `72f43922c0` |
| Source gate | `fe442866f2` |
| Result-contract erratum | `8c1e2d763d` |

The first post-source-gate output is retained unqualified. Before inspecting
or importing it as a result, the audit found that scaled selected coordinates
and a distinct statistics-cost bucket were absent from the serialized
contract. Commit `8c1e2d763d` corrected only those omissions and was pushed
before the two corrected producer runs. The candidate, coordinates, labels,
controls, shuffles and acceptance rule were unchanged. [pcc:unverified]

Final source digests are:

```text
1686b2f614a0941dd23ea710e5261b9f80b3841a57a6db8b400b1b628eba8e70  h117_quadratic_trace_holonomy.rs
2935b9c233fa039d9818c6c7e6893bc0959a2514fe095d35546f162b15086c45  h117_quadratic_trace_holonomy_verify.rs
a1c5afa6ec5eba881fde097061fa3aeb36e1eddc4c3160ef120c01ab604277e3  lean/H117RelativeHolonomy.lean
```

The Lean digest is post-result: two general obstruction theorems were added
after the measured negation symmetry was seen. They do not enter the producer
or verifier and their hypotheses remain explicit. [pcc:unverified]

## Frozen outcomes

| Arm | Matches / targets | Calibration |
| --- | ---: | ---: |
| Coefficient-major selector | 697 / 1,394 | 4,096 / 4,096 shuffled statistics at least observed; plus-one `p=1` |
| Lambda-two rescaled selector | 697 / 1,394 | same frozen shuffle family |
| Label-blind cyclic placebo | 697 / 1,394 | same frozen shuffle family |
| Rational section | 697 / 1,394 | descriptive control |
| Planted scorer | 1,394 / 1,394 | required positive control |

The selected point was non-rational on 1,384/1,394 targets. The selected point
was equivariant under `Q -> -Q` on every target pair, so the relative holonomy
negated while its x-coordinate character stayed fixed. Since paired scalars
have opposite parity in the odd-order groups, this accounts for exactly one
correct prediction per pair. [pcc:unverified]

All 1,394 complete holonomy spectra matched their curve-level digest. The
anti-fixed subgroup orders were `227,227,467,629`. The rescaled point agreed
with the transformed primary point on 246/1,394 targets, while the final bits
agreed on 972/1,394. No replacement was selected from these observations.
[pcc:unverified]

## Custody and replay

Two corrected local producer runs yielded byte-identical result, ledger and
seed-receipt files. Two independently structured verifier processes rebuilt
all targets and used 843,902 repeated-addition steps each. Selected-point,
candidate-bit and spectrum-digest mutations were rejected. [pcc:unverified]

```text
6f29215946e543483339c52a8227b77416f6cf584d58ed1552002fb9c94ddfa6  result.json
9308f321c9339de304639715b7cb6132cd113416e0d5fd004ce93e25ed64624f  ledger.tsv.xz
ca8f7a45e5b0cca9cc4295e6bcfc58fc5ee782740ecb6d5545e6059eaa196e7c  seed-streams.tsv.xz
9f9c79cad3817fecab631dca32ac876d96f06f44b4ada66cd5c0ee08c0aec6ba  decoded ledger.tsv
1f2169f3da7279580cd117d9cdc64ef6f96a4b5d1393b007dfaca196db4c5b9b  decoded seed-streams.tsv
```

The package is
[`evidence/h117-quadratic-trace-holonomy-local-20261211/`](evidence/h117-quadratic-trace-holonomy-local-20261211/).
`RUN.txt` records the commands and environment; `SHA256SUMS` covers each
retained evidence file. This is not an independent hosted execution.
[pcc:unverified]

## Formal and report gates

The pinned `lake build H117RelativeHolonomy` completed 3,165 jobs. The exact
audit covered six named H117 theorems with zero failing declarations and zero
uses of `sorryAx` or `native_decide`. The theorems cover the trace-fiber to
anti-fixed equivalence, `h=-2(P-R)`, holonomy negation, and the conditional
odd-orbit binary-decoder obstruction. [pcc:unverified]

The one-page PDF was rendered at 150 DPI and visually inspected after its
final build; no clipping or overlap was observed. [pcc:unverified]

```text
152feab75702e218f9b972fe758e3d6f36198400cf95c3b483dc721648d237cb  reports/run-20261211T0719Z/REPORT.md
da4cf3bdaa453091cacf4cb2f8cda74fdcd98bc846cbfe36a003ee2a2d7146b1  reports/run-20261211T0719Z/REPORT.pdf
7217b5301d49e479e5b466b6bfa617b8cd5e74843c94f876137031eb9b1658b7  reports/run-20261211T0719Z/h117-relative-holonomy-result.svg
53d05b0df3e4ab37052340a12c55698af01d306550be71b5107442b8a06a75d0  reports/run-20261211T0719Z/h117-relative-holonomy-result.png
```

## Claim boundary

This result closes only the frozen negation-invariant x-character on the four
measured OOS curves. It does not close signed relative holonomy, a
non-equivariant selector, or another extension-field construction. It does
not establish scalar recovery, a generic ECDLP algorithm, subexponential
runtime or a speed improvement. The next experiment must preregister a
sign-retaining or non-equivariant construction before reading its labels.
[pcc:unverified]
