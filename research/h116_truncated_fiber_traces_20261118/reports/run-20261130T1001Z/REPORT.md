---
title: "H116 twist anti-fixed affine-class screen"
date: "2026-11-30"
geometry: margin=0.72in
fontsize: 10pt
---

Status: replay-qualified calibrated nonexact result; all claims remain
`[pcc:unverified]`.

# Result

The frozen class-`28/32` quadratic-twist discriminator did not yield an exact
scalar predicate on the unchanged five-curve panel. Among 1,520 scalar targets
and 11,984 admitted marked models, the best of 16 ordered rules covered 41
targets, matched 25 and had family-wise empirical `p=0.792042958262` under
4,096 within-curve shuffles. No rule was total exact or covered exact.

![Frozen twist screen, result, and successor](twist-anti-fixed-result.png)

The signature-only control matched 22/41 with `p=0.981449841347`. All 252
class-`28/32` realizations and all 41 selected-feature observations occurred
on the `p=241` curve, so the result supplies neither cross-curve coverage nor
an out-of-sample validation.

# Reproducibility and controls

The workflow executed three byte-identical producers and two independently
executed verifier passes. The verifier reconstructed every marked coefficient
and all 11,984 ledger rows, constructed an unrelated irreducible quadratic
field, found the twist square root, and checked the inverse twist map and
Frobenius sign on every rational twist four-torsion point.

Direct group enumeration agreed with character-sum point counts and
fourth-division-polynomial torsion counts on both the ordinary curve and its
canonical twist. The run records 60,264 explicit sign checks. The independent
verifier rejected a ledger mutation changing one candidate twist `E[4]`
count.

The replay artifact [pcc:unverified] is GitHub artifact `15365239497`, with archive digest

```text
10396d0e8d0024cf47ab5c3e46cf19557f04c959e2611d8c11c012102c48af3e
```

The tracked payload is
[`evidence/h116-twist-anti-fixed-46385827818/`](../../evidence/h116-twist-anti-fixed-46385827818/).
It preserves both hosted manifests and one deterministic XZ-compressed copy
of a lossless binary ledger encoding. The checked codec reconstructs the
original TSV with SHA-256 `9d2beaf1...5062361`. Independent replay is not
signed PCC verification.

# Exact contingency

For selected feature 5, the frozen uncomplemented orientation gives:

| class | even scalar | odd scalar |
| ---: | ---: | ---: |
| 28 | 12 | 9 |
| 32 | 7 | 13 |

The `25/41` association is the scored in-sample statistic. The family-wise
shuffle reselects the best rule in every replicate, so the p-value accounts
for the 16-rule search.

# New label-free successor

The preregistered next collision is classes `23/27`. They share trace 2,
determinant 1, translation vector `[0,1]` and the same parent-decorated cycle
signature. Their ordinary fixed subgroups differ:

```text
class 23  M=[[1,0],[2,1]]  |ker(M-I)| = 8
class 27  M=[[1,2],[2,1]]  |ker(M-I)| = 4.
```

The compatible class 30 has trace zero and is excluded by the existing trace
gate. The next protocol must freeze this signature, the exact `8/4` field
realization, a signature-only control and the same family-wise calibration
before reading scalar outcomes.

# Claim boundary

This is finite small-curve evidence. It does not establish scalar recovery,
a generic ECDLP algorithm, an asymptotic bound, subexponential runtime or a
speed improvement. [pcc:unverified]
