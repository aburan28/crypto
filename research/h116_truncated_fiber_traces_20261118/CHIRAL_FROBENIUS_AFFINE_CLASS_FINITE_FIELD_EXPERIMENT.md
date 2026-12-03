# H116 affine-class finite-field experiment

Protocol: `H116-CHIRAL-FROBENIUS-AFFINE-CLASS-FINITE-FIELD-004`

Qualified GitHub run: [46370817790](https://github.com/isogeny-labs/crypto/actions/runs/46370817790)

Disposition: **calibrated nonexact**. The exact class-`16/25` discriminator
occurred on only 27 of 1,520 targets, all on the `p=241` curve. Its best
frozen orientation matched 19 of those 27 targets and did not survive the
family-wise within-curve shuffle calibration. No rule was total exact or
covered exact. [pcc:unverified]

## Exact result

The producer admitted 11,984 marked source/dual models and independently
checked their point counts, complete `[4]^-1(T)` signatures and rational
four-torsion counts. The frozen scorer returned

```text
selected ordered feature             4
selected polarity                    1
coverage                            27 / 1,520
matches                             19 / 27
statistic                       121 / 27
family-wise shuffle exceedances    960 / 4,096
family-wise empirical p       0.234561874542
total exact rules                     0
covered-exact rules                   0
```

The signature-only control selected feature 0, polarity 1, covered 19
targets, matched 12 and had family-wise empirical `p=0.824993897974`.
The run verdict is therefore `CALIBRATED_NONEXACT`, not a partial decoder.

All 198 candidate-class realizations occurred on the `p=241` curve:

```text
class 16 realizations   102
class 25 realizations    96
```

For selected feature 4 the exact contingency table was

| class | even scalar | odd scalar |
| ---: | ---: | ---: |
| 16 | 4 | 9 |
| 25 | 10 | 4 |

This is 19/27 under the frozen complement orientation. It is descriptive of
the same scored sample, not an out-of-sample validation.

## Controls and reconstruction

The complete ledger contains one row for each of 11,984 admitted
`(curve, scalar, ordered feature)` coordinates. It records the reconstructed
marked coefficients, trace, point count, rational `E[2]`, rational `E[4]`,
halves, quarters, child counts, quadratic splitting bit and both frozen class
IDs. The independent verifier reconstructed every coordinate and coefficient
without accepting omitted, duplicate, extra or substituted rows.

The producer used quotient-ring Frobenius and polynomial gcds for the
quadratic splitting gate. The verifier separately enumerated an explicit
`F_(p^2)` model. Direct group enumeration and the fourth division polynomial
agreed on every rational `E[4]` count; square-root-table and character-sum
point counts also agreed. The `17/22` determinant control produced 654 and 58
realizations respectively and retained its frozen mod-four separation.

The qualified workflow executed two byte-identical producers followed by one
independently written verifier. A separate replay job executed a third
byte-identical producer and a second verifier. It also reproduced the complete
parent-child lift-tree and rational-two-torsion predecessor artifacts exactly.

## Custody

The final verified GitHub artifact has ID `15355639878`, name [pcc:unverified]
`h116-affine-class-verified-46370817790-1`, and digest
`sha256:a8e9a5600cfe5f63578c6c7a171959086008d1110c779b9f849f7639cb63c191`.
Its downloaded internal manifest passes. The producer and replay ledgers were
byte-identical, so the tracked payload stores one deterministic XZ-compressed
copy under
[`evidence/h116-affine-class-46370817790/`](evidence/h116-affine-class-46370817790/).
`ORIGINAL_SHA256SUMS` preserves the artifact manifest; `SHA256SUMS` covers the
tracked package. The scientific result and ledger hashes are

```text
57b59c581775b9086b5d04b42a24d46e381acfc48121fd4942a4dbeea9d65a0d  result.json
9b21c02a1c98662e26b84f8d43216abb347e5a4b4e1dbfc61c42dbecf8514860  models.tsv.xz
bc39a9812eb7e0433d436f0609315e72d598b4e6381756541a3240b059494414  xz -dc models.tsv.xz
```

The workflow revision was
`93938578e50aa06f2c35ec8dd51b7795da68525c`. Independent replay is not a
signed PCC verification. [pcc:unverified]

## Interpretation and next experiment

The class distinction was real and independently reconstructed, but it was
too sparse and nonexact to supply the requested scalar predicate. Following
the preregistered decision rule, no completion was fit to these 27 labels.
The next untouched same-trace, same-determinant collision is `28/32`.

A label-free reconstruction of the complete affine census gives

```text
class 28: M=[[1,2],[2,1]], c=[1,1], |ker(M-I)|=4, |ker(M+I)|=8
class 32: M=[[3,0],[0,3]], c=[0,1], |ker(M-I)|=4, |ker(M+I)|=16
```

Both classes have trace 2 and determinant 1 modulo four and share the frozen
`full=2x8|parents=q2[2x4];q2[2x4]` signature. For a quadratic twist, the
four-torsion Frobenius action is `-M`, so rational twist four-torsion counts
`ker(M+I)`. Protocol
`H116-CHIRAL-FROBENIUS-TWIST-ANTI-FIXED-005` freezes this new `8/16`
anti-fixed classifier before its finite-field or scalar outcomes are read.

The concrete class-28/class-32 anti-fixed cardinalities and conditional
selector kernel-built in `H116ReturnPhase`. The scoped repository proof gate
reported `PASS 261 thm 0 trusted`; the new endpoints use only `propext`,
`Classical.choice` and `Quot.sound`. This finite proof does not establish the
native twist/Frobenius bridge. [pcc:unverified]

## Claim boundary

This is a small finite-field, fixed-level torsion experiment. It establishes
neither a scalar decoder nor ECDLP recovery, generic construction, asymptotic
runtime, subexponential behavior or a speedup. [pcc:unverified]
