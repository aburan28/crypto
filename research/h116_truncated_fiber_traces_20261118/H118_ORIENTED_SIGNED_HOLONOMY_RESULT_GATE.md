# H118 oriented signed-holonomy result gate

Protocol: `H118-ORIENTED-SIGNED-RELATIVE-HOLONOMY-OOS-001`

Status: **`CALIBRATED_NONEXACT` local producer evidence**. This gate records
the frozen candidate and controls without fitting a replacement.
[pcc:unverified]

## Pre-result chain

| Gate | Commit |
| --- | --- |
| Registration | `74e0ffcf27` |
| Protocol, panel and seeds | `8ed98b20db` |
| Pre-source selector erratum | `ae4e60217c` |
| Source gate | `87e7fb49c7` |

The erratum removed the unique rational point from the primary selector after
detecting, before implementation, that zero holonomy could not satisfy the
already frozen pair-complement law. It changed no field, curve, tuple order,
oriented character, null, control, seed or acceptance rule.
[pcc:unverified]

Final scientific source digests equal the source gate:

```text
569d3afaefbc9ca5c414cf3d9c0cedd422b20aecb145d88113e3b42bcb55a1f0  h118_oriented_signed_holonomy.rs
217fd861a3c620b332acdbaf3b4a650360cc2fe0ef7ce82d08ae3dcedc9c3755  h118_oriented_signed_holonomy_verify.rs
7ff46784c7da325f4bf49899432aea9797e153ef0444ff1c89829e9c3809a552  lean/H118OrientedHolonomy.lean
```

The post-result native mutation builder has digest
`d2744e03494f096b41a23a2b522344ac7da96ee0dca49b942c525bcc4095896f`.
It creates corruption fixtures and does not enter candidate production,
scoring or verification.

## Frozen outcomes

| Arm | Matches / targets | Calibration |
| --- | ---: | ---: |
| Oriented coefficient character | 622 / 1,242 | 4,096 / 4,096 pair-null statistics at least observed; plus-one `p=1` |
| Closed x-character | 621 / 1,242 | exact-half control |
| Label-blind pair rotation | 640 / 1,242 | paired placebo |
| Rational section | 621 / 1,242 | zero-holonomy control |
| Planted scorer | 1,242 / 1,242 | required positive control |

All 1,242 primary selections were non-rational. The ledger has zero exceptions
to selector negation, signed-bit complementarity, x-character pair invariance
and corrected alternate-basis agreement. All complete holonomy spectra match
their curve-level digest. The anti-fixed subgroup orders are
`249,287,323,455`. [pcc:unverified]

There are 621 target pairs. An anti-invariant binary bit makes both members of
each pair correct or both incorrect, so its best-polarity match count is even
and at least 622. The observed score is this minimum. The frozen pair null
tests the remaining global orientation alignment and yields empirical `p=1`.
[pcc:unverified]

## Custody and replay

Two local producers yielded byte-identical result, ledger and seed-receipt
files. Two independently structured verifier processes rebuilt all targets
and used 425,538 repeated-addition steps each. Next-selected-tuple,
candidate-bit and coefficient-histogram-digest mutations were rejected at
their intended semantic checks. [pcc:unverified]

```text
5f362e93c0bcd926ad65ca5bdbb71bc01c2a3926123201a0589508df4db0192d  result.json
b05351a0bcc48c8388a32062501ef9c9e40d6a2cd4b61d49d5e11d551ea7cdc1  ledger.tsv.xz
2a9e4412e586b42a7d199b44a41dc5faf5eb636f782a9bf438c72dfd6a114c15  seed-streams.tsv.xz
4f441902aad1380308da036d4fd7bd91a729d162d22c4a93fab19ae08c61ee61  decoded ledger.tsv
6076d56177b61cc4a8e1b35a210f599b34d453d3a8277ad3f288bee5e3fae40d  decoded seed-streams.tsv
```

The package is
[`evidence/h118-oriented-signed-holonomy-local-20261211/`](evidence/h118-oriented-signed-holonomy-local-20261211/).
`RUN.txt` records commands and environment; `SHA256SUMS` covers every retained
evidence file. This is not an independent hosted execution.
[pcc:unverified]

## Formal and report gates

The pinned `lake build H118OrientedHolonomy` completed 3,165 jobs. The exact
audit covered one theorem with zero failing declarations and zero uses of
`native_decide`. It proves the conditional odd-orbit equivalence of correctness
across a negation pair for any anti-invariant binary observable; the concrete
selector, character and orientation remain explicit premises.
[pcc:unverified]

The two-page PDF was rendered at 130 DPI and visually inspected after its
final build; no clipping or overlap was observed. [pcc:unverified]

```text
3524292a5541de6377d5fad11405cfad36cb87bfc4d2f93de0c64b532e0a4773  reports/run-20261211T0817Z/REPORT.md
03a54a21bc0a823e8fb5518e7ad4fd1bf9f345eb595e78b2aa72eddf06fd7b34  reports/run-20261211T0817Z/REPORT.pdf
42463e5b02bc6edbaeaba2f61dea60077eaebc30c2754c1a7d465d2adbdcee00  reports/run-20261211T0817Z/h118-oriented-signed-holonomy-result.svg
1e6f2e4895b83a9a8ecd2c62b72535485681969a27a573cf299dded2231c43c5  reports/run-20261211T0817Z/h118-oriented-signed-holonomy-result.png
```

## Claim boundary and next lead

This result closes only the frozen representation-dependent oriented
coefficient on the four measured small curves. It removes H117's forced
exact-half obstruction but supplies no coordinate-derived global phase. It
does not establish scalar recovery, a generic ECDLP algorithm,
subexponential runtime or a speed improvement. The distinct next experiment
must preregister a coordinate-derived orientation reference or multi-target
relative phase on a new panel before reading labels. [pcc:unverified]
