---
title: "H116 Protocol 006: reciprocal fixed-subgroup class 23/27 screen"
date: "2026-11-30"
geometry: margin=0.72in
fontsize: 10pt
header-includes:
  - \usepackage{booktabs}
  - \usepackage{graphicx}
---

Status: frozen before field-level class scoring or scalar-label inspection.
[pcc:unverified]

# Experiment

Protocol 006 advances to the untouched compatible affine collision `23/27`
selected by Protocols 003--005. Both classes share linear trace 2, determinant
1, translation vector `[0,1]`, and the quotient-decorated signature
`full=4x4|parents=q2[4x2];q2[4x2]`. Their reciprocal finite-module counts are:

| class | representative `M` | `|ker(M-I)|` | `|ker(M+I)|` |
|---:|:---|---:|---:|
| 23 | `[[1,0],[2,1]]` | 8 | 4 |
| 27 | `[[1,2],[2,1]]` | 4 | 8 |

The field classifier requires the paired rational four-torsion counts
`(|E(F_p)[4]|,|E^d(F_p)[4]|)` to be `(8,4)` or `(4,8)` on the marked curve and
its canonical quadratic twist. Any other pair abstains or fails closed. The
twist count is a consistency check, not a second fitted rule. [pcc:unverified]

![Frozen execution and control graph](fixed-subgroup-protocol.png){ width=100% }

# Controls and calibration

The unchanged five-curve cohort contains 1,520 scalar-labelled targets and at
most eight ordered marked fibers per target. Each feature supplies a candidate
bit or abstains; both polarities give 16 frozen rules.

The signature control erases the class distinction on identical coverage. A
new cyclic placebo keeps every abstention and the exact class-bit marginal but
rotates covered bits within each curve and feature by a nonzero, prederived
offset. It therefore breaks target alignment without using scalar labels.
[pcc:unverified]

All three arms use the same 4,096 within-curve parity shuffles. Every replicate
reselects its best rule across the arm's 16-rule family. The report will retain
all cells, exact and covered-exact counts, exceedances, and
`(1+exceedances)/4097`.

# Reproducibility contract

The protocol SHA-256 is
`7eccc73e0234294ff247105fe4bd8cac4c67453345c65b0bfe58252803ddf399`.
The seed-manifest SHA-256 is
`38bdcd785643a5fc247513de30d2c31533489d5910ef83f4865fc756d8392c65`.
The manifest fixes a public 256-bit master seed, SHA-256 domain-separated child
streams, source-defined SplitMix64, Fisher--Yates order, and a complete seed
receipt.

The source stage must implement a producer and separately written verifier,
ordinary/twist point and division-polynomial cross-checks, finite-field twist
sign checks, three mutation rejections, three byte-identical producer tuples,
and two verifier passes split across primary and replay jobs. A replay tests
transport repeatability and is not an independent seed panel.

# Sources and claim boundary

The research-KB wrapper was unavailable. The fallback review used the local
Protocols 003--005 and the primary Jones--Rouse and Cerchia--Rouse arboreal
representation papers, together with Galbraith--Lin--Scott and Costello--Smith
for twist arithmetic. The combination tested here was not located by four
scoped web queries; that is a search receipt, not a novelty proof.
[pcc:unverified]

The experiment is a fixed-level torsion screen on small public toy curves.
Exact construction and operation counts will be retained. The protocol does
not assert generic construction, scalar recovery, an asymptotic bound, or a
speed comparison. [pcc:unverified]
