# H116 quadratic-twist anti-fixed affine-class experiment

Protocol: `H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005`

Qualified GitHub run: [46385827818](https://github.com/isogeny-labs/crypto/actions/runs/46385827818)

Disposition: **calibrated nonexact**. The exact class-`28/32`
discriminator occurred on 41 of 1,520 targets, all on the `p=241` curve.
Its best frozen orientation matched 25 of those 41 targets and did not
survive the family-wise within-curve shuffle calibration. No rule was total
exact or covered exact. [pcc:unverified]

## Exact result

The producer admitted 11,984 marked source/dual models. It constructed the
canonical least-nonsquare quadratic twist of every model and checked point
counts, ordinary and twist rational `E[4]`, and the inverse-twist Frobenius
sign. The frozen scorer returned

```text
selected ordered feature             5
selected polarity                    0
coverage                            41 / 1,520
matches                             25 / 41
statistic                        81 / 41
family-wise shuffle exceedances  3,244 / 4,096
family-wise empirical p       0.792042958262
total exact rules                     0
covered-exact rules                   0
```

The signature-only control selected feature 4, polarity 1, covered the same
41 targets, matched 22 and had family-wise empirical
`p=0.981449841347`. The run verdict is therefore
`CALIBRATED_NONEXACT`, not a partial decoder.

All 252 candidate-class realizations occurred on the `p=241` curve:

```text
class 28 realizations   142
class 32 realizations   110
```

For selected feature 5 the exact contingency table was

| class | even scalar | odd scalar |
| ---: | ---: | ---: |
| 28 | 12 | 9 |
| 32 | 7 | 13 |

Class 28 is candidate bit zero and class 32 is candidate bit one, so the
uncomplemented frozen orientation gives `12+13=25` matches. This table is
descriptive of the same scored sample, not an out-of-sample validation.

## Twist controls and reconstruction

For every admitted model, the producer and separately implemented verifier
required all of the following:

1. direct point enumeration equals the character-sum count on the ordinary
   curve and its canonical twist;
2. repeated group addition equals the fourth-division-polynomial rational
   `E[4]` count on both curves;
3. `#E(F_p) + #E^d(F_p) = 2p+2`, opposite traces, and equal rational
   `E[2]` counts;
4. the inverse twist image of every rational twist four-torsion point lies on
   the ordinary curve over a separately constructed `F_(p^2)` and has
   Frobenius sign `-1`; and
5. all 11,984 marked coefficients and all class gates reconstruct from the
   unchanged cohort.

The result records 11,984 signature checks, 11,984 ordinary `E[4]` checks,
11,984 twist `E[4]` checks, and 60,264 explicit twist-sign checks. The
class-`16/25` predecessor counts remained 102/96 and the class-`17/22`
determinant control remained 654/58. A ledger mutation changing a candidate
twist `E[4]` count was rejected by the independent verifier.

The qualified workflow executed two byte-identical producers followed by one
independently written verifier. A separate replay job executed a third
byte-identical producer and a second verifier. It also reproduced the complete
parent-child lift-tree and rational-two-torsion controls exactly.

## Custody

The primary GitHub artifact has ID `15365673954`, name [pcc:unverified]
`h116-twist-anti-fixed-evidence-46385827818-1`, and digest
`sha256:d03b4cb5b6e1a958a5caa4e8f7878e446479b4a881f824ae76b789d024d7be6f`.
The replay-qualified artifact has ID `15365239497`, name [pcc:unverified]
`h116-twist-anti-fixed-verified-46385827818-1`, and digest
`sha256:10396d0e8d0024cf47ab5c3e46cf19557f04c959e2611d8c11c012102c48af3e`.
Both downloaded archive hashes and both internal manifests pass.

The producer and replay ledgers were byte-identical, so the tracked payload
stores one deterministic lossless binary-XZ encoding under
[`evidence/h116-twist-anti-fixed-46385827818/`](evidence/h116-twist-anti-fixed-46385827818/).
The two `ORIGINAL_*_SHA256SUMS` files preserve the hosted manifests;
`SHA256SUMS` covers the tracked package. The checked
[`h116_ledger_columnar.py`](h116_ledger_columnar.py) codec reconstructs the
original TSV byte for byte. The scientific result and ledger hashes are

```text
b84339c3e3602aa5030e2f06fc45077aac42b3f2d34b73098b2aa6f709eaca15  result.json
255f19dbc27a12b2709bf1b6b003d05e015d1c7ba3e3653ebd9c2af3fee5df19  models.bin.xz
c5bb6abd3503e0a16d34a8827d4c9ac883fc7ba1dc9d4ce88a7a52c8a146f20d  xz -dc models.bin.xz
9d2beaf10acda872c64122b1a3cd50e6c6c93e0b21927ccd06bc8a18b5062361  codec-unpacked models.tsv
```

The workflow revision was
`7729ec75d6682b39fc9086715d6b13acd666a0ba`. Independent replay is not a
signed PCC verification. [pcc:unverified]

## Interpretation and next experiment

The canonical twist successfully realizes the anti-fixed subgroup and
separates the frozen affine classes, but the resulting bit is sparse and
nonexact as a scalar predicate on this panel. Following the preregistered
decision rule, no completion is fit to these 41 labels.

The next untouched compatible collision is `23/27`. Its frozen affine
representatives are

```text
class 23: M=[[1,0],[2,1]], c=[0,1], |ker(M-I)|=8
class 27: M=[[1,2],[2,1]], c=[0,1], |ker(M-I)|=4
```

Both have trace 2 and determinant 1 modulo four and share
`full=4x4|parents=q2[4x2];q2[4x2]`; the compatible third class 30 has trace
zero and is removed by the existing trace gate. A successor must freeze the
new signature and its exact control before reading field labels. The displayed
module census is a candidate-selection fact, not evidence of scalar recovery.
[pcc:unverified]

## Claim boundary

This is a small finite-field, fixed-level torsion experiment. It establishes
neither a scalar decoder nor ECDLP recovery, generic construction,
asymptotic runtime, subexponential behavior or a speedup. [pcc:unverified]
