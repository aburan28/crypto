# H118 oriented signed relative-holonomy OOS experiment

Protocol `H118-ORIENTED-SIGNED-RELATIVE-HOLONOMY-OOS-001`, with its
pre-source selector erratum, ran unchanged on four fresh public toy curves and
all 1,242 nonzero coordinate targets. The oriented y-coefficient character
scored 622/1,242 under the better global polarity; every one of 4,096
pair-preserving null replicates met or exceeded its squared-excess statistic,
giving plus-one empirical `p=1`. [pcc:unverified]

## Frozen outcomes

| Arm | Matches / targets | Calibration or role |
| --- | ---: | --- |
| Oriented coefficient character | 622 / 1,242 | 4,096 / 4,096 null exceedances; `p=1` |
| Closed x-character | 621 / 1,242 | exact-half control |
| Cyclic pair placebo | 640 / 1,242 | label-blind paired control |
| Rational section | 621 / 1,242 | zero-holonomy control |
| Planted scorer | 1,242 / 1,242 | positive control |

Every primary selection was non-rational. On all 621 target pairs the selector
negated, the signed bit complemented, and the x-character stayed fixed. The
alternate-basis correction recovered every primary bit. All 1,242 complete
holonomy spectra matched their target-independent curve digest.
[pcc:unverified]

## Pair structure

Let the odd subgroup order be `r`. The scalar labels of `d` and `r-d` have
opposite parity. The measured sign law also makes the two candidate bits
opposite, so correctness agrees across the pair. This removes H117's forced
one-correct/one-incorrect obstruction but leaves one unresolved orientation
choice per pair. Since there are 621 pairs, the best-polarity match count is
even and cannot be below 622; H118 attained that minimum. The null swaps the
two signs independently inside every pair and therefore tests exactly this
remaining alignment. [pcc:unverified]

The Lean declaration
`H118OrientedHolonomy.negAntiInvariant_binaryDecoder_pair_correct_iff`
formalizes the conditional odd-orbit pair statement. Its exact audit reports
one theorem, zero failures and zero trusted/native decisions.

## Reproducibility

- Source freeze: commit `87e7fb49c7`, pushed before outcomes.
- Result SHA-256: `5f362e93c0bcd926ad65ca5bdbb71bc01c2a3926123201a0589508df4db0192d`.
- Two byte-identical producers and two independent verifier passes.
- 425,538 repeated-addition reconstruction steps per verifier.
- Next-selected-tuple, oriented-bit and complete-spectrum-digest corruptions
  rejected at the intended semantic checks.

The evidence package is
[`evidence/h118-oriented-signed-holonomy-local-20261211/`](evidence/h118-oriented-signed-holonomy-local-20261211/),
and the source-linked report is
[`reports/run-20261211T0817Z/REPORT.md`](reports/run-20261211T0817Z/REPORT.md).

This measured result concerns only the frozen small-curve construction. It
does not recover a scalar or establish a generic or subexponential ECDLP
algorithm. The distinct next lead is a coordinate-derived global orientation
or a relative phase across targets, preregistered on a new panel.
[pcc:unverified]
