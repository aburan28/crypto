# H119 smooth holonomy-index transfer experiment

Protocol `H119-SMOOTH-HOLONOMY-INDEX-TRANSFER-OOS-001` ran unchanged on four
fresh public toy curves and every nonzero coordinate target. The public
calibration pair fixed each decoder's phase; the other 2,508 targets were
scored. Complete-index LSB matched 1,294/2,508 targets with paired-null
plus-one `p=1082/4097`. The centered-index bit matched 1,250/2,508 with
`p=3849/4097`; the preregistered Holm family rule did not pass.
[pcc:unverified]

## Frozen outcomes

| Arm | Matches / targets | Calibration or role |
| --- | ---: | --- |
| Complete-index LSB | 1,294 / 2,508 | 1,081 / 4,096 null exceedances; `p=1082/4097` |
| Centered complete index | 1,250 / 2,508 | 3,848 / 4,096 null exceedances; `p=3849/4097` |
| Exact affine transfer | 2 / 2,508 | point-checked scalar recovery |
| H118 signed coefficient | 1,318 / 2,508 | better displayed global polarity; closed control |
| H117 x-character | 1,254 / 2,508 | exact-half control |
| Pair rotations | 1,286 / 2,508 LSB; 1,258 / 2,508 centered | label-blind controls |
| Rational section | 1,254 / 2,508 | constant-index control |
| Planted scorer | 2,508 / 2,508 | positive control |

The complete ledger contains 2,516 nonzero targets. All selector, full-index,
LSB, centered, H118-signed, H117-x and basis-covariance pair laws passed with
zero exceptions. Every complete spectrum matched its curve digest. The
anti-fixed orders were `637,675,715,693`; all canonical index tables were
charged in the setup bucket. [pcc:unverified]

## Affine transfer obstruction

The frozen affine model used only coordinate evaluations at `G` and `2G` to
set `alpha,beta`. Three curves had invertible `alpha`; one did not. Across the
held-out targets the point-checked decoder recovered two scalars. The Lean
declaration
`H119SmoothHolonomy.coprime_affine_period_forces_zero_slope` proves the exact
cyclic obstruction: periodicity gives `m | r*alpha`, and coprime `r,m` force
`alpha=0 mod m`. The companion theorem proves both frozen complete-index bits
complement under negation. The exact audit covered three theorems with zero
failures and zero trusted/native decisions. [pcc:unverified]

## Reproducibility

- Source freeze: commit `0a186c4086`; population-custody corrections
  `9edd62371e` and `072ab19378` changed only verifier/mutator row guards.
- Result SHA-256:
  `266a0bf4c7753d03f19b95419ec4d46e149fdd4d78ee22cbd1ddc669f70f7242`.
- Two byte-identical producers and two independent verifier passes.
- 2,167,607 repeated-addition reconstruction steps per verifier.
- Next-selected-tuple, adjacent-index, negated-generator and affine-witness
  corruptions rejected at their intended semantic checks.

The evidence package is
[`evidence/h119-smooth-holonomy-index-transfer-local-20261211/`](evidence/h119-smooth-holonomy-index-transfer-local-20261211/),
and the source-linked report is
[`reports/run-20261211T0940Z/REPORT.md`](reports/run-20261211T0940Z/REPORT.md).

The full smooth holonomy index is a strictly richer coordinate observable than
H118's character, but these frozen transfers do not supply a target-aligned
phase or scalar map. A distinct successor should leave per-target bits and
test a multi-target cocycle/second-difference law on a new panel, with training
and validation split frozen before labels. [pcc:unverified]
