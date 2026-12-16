# H119 smooth holonomy-index transfer result gate

Protocol: `H119-SMOOTH-HOLONOMY-INDEX-TRANSFER-OOS-001`

Status: **`CALIBRATED_NONEXACT` local producer evidence**. This gate reports
the frozen candidates and controls without fitting a replacement.
[pcc:unverified]

## Pre-result chain

| Gate | Commit |
| --- | --- |
| Registration | `6660ca5742` |
| Protocol/source selector | `fb7b79e226` |
| Locked panel and independent checker | `79b4fcdea3` |
| Scientific source gate | `0a186c4086` |
| Verifier population custody | `9edd62371e` |
| Mutator population custody | `072ab19378` |

The two custody corrections changed only hard-coded row/line-count guards from
stale arithmetic to the frozen panel total. The producer, panel, candidates,
seeds, scoring and output bytes never changed. The first unread producer
triples and refused verifier/mutator attempts are retained. [pcc:unverified]

## Outcomes and controls

| Arm | Matches / 2,508 | Calibration |
| --- | ---: | --- |
| Index LSB | 1,294 | `1081/4096` paired-null exceedances; `p=1082/4097` |
| Centered index | 1,250 | `3848/4096` paired-null exceedances; `p=3849/4097` |
| Exact affine index | 2 | point-checked scalar recovery |
| H118 signed | 1,318 under better displayed polarity | closed control |
| H117 x | 1,254 | exact half |
| Pair placebos | 1,286 / 1,258 | LSB / centered |
| Rational / planted | 1,254 / 2,508 | negative / positive controls |

The Holm family decision is false. All seven semantic mismatch counts are
zero across the 2,516-row ledger: selector negation, index negation, both
candidate complement laws, signed complement, x invariance and basis
reconstruction. [pcc:unverified]

## Custody and replay

Two qualified local producers yielded byte-identical result, ledger and seed
receipt. Two independent verifier processes reconstructed every target in
reverse curve order and used 2,167,607 repeated additions each. Four mutations
were rejected at exact checks: selected tuple, complete index, canonical
anti-generator and affine recovery witness. [pcc:unverified]

```text
266a0bf4c7753d03f19b95419ec4d46e149fdd4d78ee22cbd1ddc669f70f7242  result.json
2d16d8916dfe8c5affec7f72e944142f26e9861943419b8c8e3459299089b92d  ledger.tsv.xz
747af54595b8a81d870e62100a943ae1965fc721a0b4906a9b2e0fc1aaf96301  seed-streams.tsv.xz
0ecde35e900923ab4b0418063fe6ad91c4e6c1e86ed1aff5f9932630d5464f2e  decoded ledger.tsv
da3930aa8c93593a3b3ee2945abe1d1f36e7d697f66466543722ac234762a43d  decoded seed-streams.tsv
```

The package is
[`evidence/h119-smooth-holonomy-index-transfer-local-20261211/`](evidence/h119-smooth-holonomy-index-transfer-local-20261211/).
`RUN.txt` records commands and the two population-guard refusals;
`SHA256SUMS` binds every retained file. This is not an independent hosted
execution. [pcc:unverified]

## Formal and claim boundary

The pinned Lean build completed 3,166 jobs. The exact audit covered three
theorems with zero failures and no `native_decide`: two index-bit complement
identities and the coprime periodic-affine obstruction. [pcc:unverified]

This closes only the frozen complete-index LSB, centered-index and affine
transfer on four measured small smooth-twist curves. It does not establish
generic-prime scalar recovery, subexponential runtime or a speed improvement.
The next experiment must preregister a multi-target cocycle or finite-difference
law on a fresh panel before reading labels. [pcc:unverified]

The one-page PDF was rendered at 130 DPI and visually inspected after its final
build; the table, mechanism visual, hashes and scope text are legible without
clipping or overlap. [pcc:unverified]

```text
7f02a3f85e8cd38f0e7b19614da79fa7b4e17d26c4b739cbe4024a35d7c75789  reports/run-20261211T0940Z/REPORT.md
2727006f2ca5c1df6127979e5452c3fed6fad1df3e6f20499dffd028ba3ad741  reports/run-20261211T0940Z/REPORT.pdf
925cb55359d46f1cba6b32215dda0a21203942cca6aca8af668d92ab5cfbd346  reports/run-20261211T0940Z/h119-smooth-index-result.svg
1fad9bf4f6a24f7d1d6cc6f71af73970a9484a3461db7fca97fbfa4470b0362a  reports/run-20261211T0940Z/h119-smooth-index-result.png
```
