# H123 GitHub custody result — run 49117356295

Status: qualified scientific output retained; independent cost-accounting
verification refused. [pcc:unverified]

## Run identity and custody

- Workflow run: <https://github.com/isogeny-labs/crypto/actions/runs/49117356295>
- Event / attempt: `workflow_dispatch` / `1`
- Workflow revision: `fdcab34a48b2c203149277344bcbf556baac7e79`
- Immutable scientific source:
  `5df9f72e0e68a9ba2154d585c4ef7fa09b1e7d15`
- Bridge run: <https://github.com/isogeny-labs/crypto/actions/runs/49117342187>
- Admission artifact: `16678085089`, ZIP SHA-256
  `62739fdfc373b5789f5571c9d7d4daccbd25b709fd3d32403436de994bad66de`
- Build artifact: `16677039482`, ZIP SHA-256
  `bae1e70aab6d5dafaa6975e94e0d17897576098ef75a3cebd873e09ebde29edd`
- Evidence artifact: `16677272550`, 3,947,068 bytes, ZIP SHA-256
  `3f1cee616dc2d6b2dcc78c79995ef50073b52e699dc362f678f30fd82742fe65`

The admission job accepted this as the earliest indexed dispatch at attempt 1.
The build job passed the exact source and custody hashes, compiled the three
static programs under Rust 1.100/MUSL, and passed all frozen self-tests. The
run used no AWS credential and made zero scientific retries.

Every downloaded custody layer was independently checked: the bridge internal
manifest, all 18 exact-build entries, and all 20 scientific payload entries.
The retained static verifier was also replayed locally against producer
`run-1`; it returned exit 1 with byte-identical empty stdout and byte-identical
refusal stderr.

## Frozen result

Both producer executions are byte-identical across `result.json`,
`ledger.tsv`, `calibration.tsv`, `seed-streams.tsv`, and `costs.tsv`. The
result has 566 target rows, 283 complement pairs, the exact frozen panel and
seed hashes, and verdict `CALIBRATED_NONEXACT`. [pcc:unverified]

| Arm | Coverage | Matches | Polarity | Null ≥ observed | Plus-one p |
| --- | ---: | ---: | ---: | ---: | ---: |
| primary_h1 | 558 | 284 | 0 | 3313 | 3314/4097 |
| secondary_h3 | 564 | 308 | 0 | 491 | 492/4097 |
| even_h2 | 554 | 277 | 0 | 4096 | 4097/4097 |
| x_direction_h1 | 552 | 276 | 0 | 4096 | 4097/4097 |
| scaled_h1 | 558 | 294 | 1 | 1620 | 1621/4097 |
| pair_rotation | 558 | 314 | 0 | 137 | 138/4097 |
| rational_zero | 566 | 283 | 0 | 4096 | 4097/4097 |
| planted | 566 | 566 | 0 | 0 | 1/4097 |

No statistic was replaced or refit. The primary arm is neither exact nor
distinguished from its frozen pair-preserving null. The planted control is
exact and its frozen calibration is `1/4097`. [pcc:unverified]

## Independent-verifier refusal

The independent verifier reconstructed the points, jets, labels, arms and
calibration, accepted the ledger, calibration and seed streams, then stopped
before the result-file comparison with:

```text
H123 verifier refusal: costs.tsv semantic mismatch
```

The exact source discrepancy is accounting-only: producer `point_add`
evaluates and charges `y1+y2` on every affine addition before testing the
vertical case, while verifier `point_plus` evaluates and charges it only
inside the `x1==x2` branch. Therefore `setup.fp_add` differs even though the
independently reconstructed points, jets, labels, calibrations, and result
bytes agree. The verifier did not proceed to mutation tests, so mutation
execution count is zero and this run is not fully independently verified.
[pcc:unverified]

Do not rerun workflow `49117356295`. A successor, if pursued, must freeze a
new verifier-cost convention and use a new protocol/run identity; it may not
replace or overwrite this result.

## Retained files

- `result.json`: byte-identical frozen producer result.
- `calibration.tsv`: all candidate and control statistics.
- `costs.tsv`: producer cost ledger, retained but refused by the verifier.
- `transport.json`: terminal zero-retry transport receipt.
- `SHA256SUMS`: hashes of the compact evidence retained here.
- `artifact-manifest.json`: run, job, artifact and execution-count boundary.
- `admission.json`, `bridge.json`, `build-info.json`: exact custody receipts.
- `upstream-evidence-SHA256SUMS`, `build-SHA256SUMS`: artifact manifests.
- `figure.svg` / `figure.png`: frozen arm calibration visual.
- `RESULT_REPORT.pdf`: source-linked report with the same result boundary.
