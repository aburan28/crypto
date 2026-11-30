---
title: "H116 affine-class finite-field screen"
date: "2026-11-30"
geometry: margin=0.75in
fontsize: 10pt
---

Status: replay-qualified calibrated nonexact result; all claims remain
`[pcc:unverified]`.

# Result

The frozen class-`16/25` finite-field discriminator did not yield an exact
scalar predicate on the unchanged five-curve panel. Among 1,520 scalar
targets and 11,984 admitted marked models, the best of 16 ordered rules covered
27 targets, matched 19 and had family-wise empirical `p=0.234561874542` under
4,096 within-curve shuffles. No rule was total exact or covered exact.

![Frozen screen, result, and successor](affine-class-result.png)

The signature-only control matched 12/19 with `p=0.824993897974`. All 198
class-`16/25` realizations and all 27 selected-feature observations occurred on
the `p=241` curve, so the result supplies neither cross-curve coverage nor an
out-of-sample validation.

# Reproducibility and controls

The workflow executed three byte-identical producers and two independently
written verifier passes. The verifier reconstructed every marked coefficient
and all 11,984 ledger rows, used explicit `F_(p^2)` arithmetic rather than the
producer's quotient-ring splitting test, and recomputed point counts and
rational four-torsion. Direct group enumeration agreed with independent
character-sum and fourth-division-polynomial controls.

The verified artifact [pcc:unverified] is GitHub artifact `15355639878`, with archive digest

```text
a8e9a5600cfe5f63578c6c7a171959086008d1110c779b9f849f7639cb63c191
```

The tracked payload is
[`evidence/h116-affine-class-46370817790/`](../../evidence/h116-affine-class-46370817790/).
It preserves the original artifact manifest and one deterministic
XZ-compressed copy of the two byte-identical ledgers; decompression has the
original ledger SHA-256 `bc39a981...494414`.
Independent replay is not a signed PCC verification.

# Exact contingency

For selected feature 4, the frozen complement orientation gives:

| class | even scalar | odd scalar |
| ---: | ---: | ---: |
| 16 | 4 | 9 |
| 25 | 10 | 4 |

The `19/27` association is the scored in-sample statistic. The family-wise
shuffle reselects the best rule in every replicate, so the reported p-value
already accounts for the 16-rule search.

# New label-free successor

The preregistered next collision is classes `28/32`. They share trace 2,
determinant 1, ordinary fixed-subgroup size 4 and the same parent-decorated
cycle signature. Their anti-fixed subgroups differ:

```text
class 28  |ker(M+I)| = 8
class 32  |ker(M+I)| = 16.
```

Rational four-torsion on a quadratic twist realizes this anti-fixed count,
because twist Frobenius is `-M`. Protocol 005 freezes the canonical least
nonsquare, the explicit twist equation, the `8/16` classifier, a
signature-only control and the same family-wise shuffles before field or
scalar outcomes are read.

Quadratic twists and affine/arboreal Galois representations are existing
mathematics; Protocol 005 does not claim otherwise. A scoped 2026-11-30 search
of arXiv and the IACR ePrint archive found the standard ingredients but did not
locate this exact `28/32` anti-fixed-count scalar test. That negative search is
not proof of novelty. The protocol records the searched sources and its precise
claim boundary.

# Claim boundary

This is finite small-curve evidence. It does not establish scalar recovery,
a generic ECDLP algorithm, an asymptotic bound, subexponential runtime or a
speed improvement. [pcc:unverified]
