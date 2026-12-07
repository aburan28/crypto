# H116 reciprocal fixed-subgroup class-23/27 experiment

Protocol: `H116-CHIRAL-FROBENIUS-FIXED-SUBGROUP-23-27-006`

Qualified run: GitHub Actions `46407409078`, attempt 1

Merged-main revision: `9a5226040db714e0a8c9d4a54b856252c1579f12`

Outcome: **`CALIBRATED_NONEXACT`**

Evidence status: `[pcc:unverified]`

## Frozen result

The reciprocal ordinary/twist rational-four-torsion discriminator for affine
classes `23/27` did not produce an exact scalar predicate on the unchanged
five-curve cohort.  The frozen candidate selected feature 5, polarity 0.  It
covered 63 of 1,520 targets and matched 39 of those 63.  In 4,096
within-curve family-wise shuffles, 1,582 statistics met or exceeded the
observed statistic, giving empirical `p=0.386380278252`.

There were zero total-exact rules and zero covered-exact rules.  All 63
selected-feature observations occurred on the `p=241` curve.  The result is
therefore not a scalar decoder, a completion rule, an out-of-sample result, or
an ECDLP algorithm.

## Both frozen controls

The two controls are reported exactly as preregistered; no replacement was
fit after reading the candidate.

| arm | feature, polarity | coverage | matches | exceedances / 4,096 | family-wise p |
|---|---|---:|---:|---:|---:|
| reciprocal fixed-subgroup candidate | 5, 0 | 63 | 39 | 1,582 | 0.386380278252 |
| signature-only control | 4, 0 | 49 | 26 | 4,093 | 0.999267756895 |
| covered-bit cyclic placebo | 0, 0 | 66 | 42 | 871 | 0.212838662436 |

The candidate association is neither exact nor distinguished from its frozen
family-wise null.  The placebo has the smallest empirical p-value of the three
reported arms, but it is still a preregistered negative control, not a new
candidate, and it is not promoted or refit.

The complete feature tables for all three arms remain in `result.json`.

## Geometry and exact checks

The run retained the unchanged 1,520-target, five-curve cohort and reproduced
the Protocol 005 geometry result byte for byte.  It scored all 11,984 admitted
marked models and derived 20,520 seed-stream receipt rows.  The class census
was 242 class-23 models, 242 class-27 models, and 1,200 trace-gated class-30
controls.

Every one of the following passed:

- 11,984 ordinary `E[4]` checks and 11,984 twist `E[4]` checks;
- 60,264 explicit Frobenius-sign checks inherited from the fresh geometry;
- two byte-identical geometry producer/ledger executions in the run job and a
  third byte-identical execution in the replay job;
- two byte-identical scorer/result/seed-receipt executions in the run job and
  a third byte-identical execution in the replay job;
- one independent geometry and scoring verification in the run job and a
  second independent execution in the replay job; and
- three negative mutations: ordinary `E[4]`, twist `E[4]`, and placebo seed
  offset.  Each verifier invocation exited 1 with the expected rejection.

No scientific timing comparison was admitted.

## Artifact custody

The three GitHub archives were downloaded through the GitHub connector after
the direct Azure route was blocked by the execution proxy.  Their exact bytes
match the upload digests recorded by Actions:

```text
build     artifact 15373990572  ef9d1ba3d4de0075560e11e4101005f3582305bb9c9600b8edc3bdf80cdb7dee
evidence  artifact 15373001749  b64d11717738d4a4948cb63054e70f30f32861124aa289dcccb06dec9479e780
verified  artifact 15373046978  2caa7a3ae25eba8c4dd1ffad3d22565cfe908e59935df2189b7930ca1e93b5e0
```

Every internal `SHA256SUMS` manifest passes.  The primary and replay result,
geometry ledger, marked-model ledger and seed receipt compare byte for byte.
The tracked evidence package is
`evidence/h116-fixed-subgroup-23-27-46407409078/`.  It retains all three
original manifests, the exact result/geometry/run/verification/replay JSON,
three mutation receipts, process receipts, a deterministic lossless
binary-XZ marked-model ledger and an exact seed-stream regeneration receipt.

The checked columnar codec reconstructs `models.tsv` with SHA-256
`9d2beaf10acda872c64122b1a3cd50e6c6c93e0b21927ccd06bc8a18b5062361`.
The retained scorer regenerates `seed-streams.tsv` with SHA-256
`bc051fe6cb5375608155ae9a999ea1a049452139b1d7b391aebd47fa71621c0a`.
The scored result SHA-256 is
`ad1896caf881661083f8f96e5826295afd9d517a98e0e74c408e355ef348c4ba`.

## Interpretation boundary

This result closes only the frozen class-`23/27` small-curve rule as
nonexact.  It does not establish that fixed-subgroup information is useless
on other families, and it does not establish scalar recovery, a generic
prime-field ECDLP algorithm, asymptotic runtime, subexponential complexity or
a speed improvement.  Independent replay is not signed PCC verification.
[pcc:unverified]
