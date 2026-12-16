---
title: "H119 smooth holonomy-index transfer"
date: "2026-12-11"
geometry: margin=0.72in
fontsize: 10pt
---

Protocol `H119-SMOOTH-HOLONOMY-INDEX-TRANSFER-OOS-001` tested complete
discrete-log indices of quadratic trace-fiber holonomy on four fresh public
toy prime-field curves. The canonical smooth anti-fixed orders were
`637,675,715,693`. A public calibration pair fixed each decoder phase; 2,508
other targets were evaluated from coordinates alone. [pcc:unverified]

## Result

| Frozen arm | Matches | Paired-null calibration |
| --- | ---: | ---: |
| Index LSB | 1,294 / 2,508 | `p=1082/4097` |
| Centered index | 1,250 / 2,508 | `p=3849/4097` |
| Exact affine transfer | 2 / 2,508 | point checked |
| H117 x control | 1,254 / 2,508 | exact half |
| Planted control | 2,508 / 2,508 | exact |

The two primary bits did not pass the frozen Holm family rule. All selector,
index, bit, basis and spectrum checks passed. Two producer triples were
byte-identical; two independent verifiers reconstructed 2,516 nonzero targets
with 2,167,607 repeated additions each. Four semantic corruptions were rejected
at the intended checks. [pcc:unverified]

![Complete-index mechanism, frozen candidates and outcome](h119-smooth-index-result.png)

## Exact obstruction and interpretation

Negating a target negates the holonomy, so the complete index changes from
`a` to `m-a`. For odd `m`, both LSB and centered-half bits complement. This
valid pair law does not determine which target-pair member has even scalar.

The affine proposal is more constrained. If `a(d)=alpha*d+beta mod m` is exact
on the cyclic scalar domain of period `r`, periodicity requires
`r*alpha=0 mod m`. For coprime `r,m`, the slope is zero. The pinned Lean module
formalizes this obstruction and both bit complement laws in three audited
theorems. [pcc:unverified]

## Evidence and scope

Source was frozen at `0a186c4086`; two population-only custody fixes changed
no producer or scientific formula. Result SHA-256 is
`266a0bf4c7753d03f19b95419ec4d46e149fdd4d78ee22cbd1ddc669f70f7242`.
Raw evidence, operation buckets and refusals are under
`../../evidence/h119-smooth-holonomy-index-transfer-local-20261211/`.

This bounded result neither recovers a generic scalar nor establishes a
subexponential algorithm. The distinct next test should measure whether the
full index sequence has a low-complexity multi-target cocycle or finite
difference that survives a frozen train/validation split. [pcc:unverified]
