---
title: "H123 target-tethered Hasse/Gauss–Manin jets"
subtitle: "Frozen GitHub custody result — run 49117356295"
date: "2026-12-13"
---

# Result boundary

The sole admitted GitHub custody dispatch completed two byte-identical frozen
producer executions over six public toy prime-field curves (566 nonzero
targets, 283 negation pairs). It retained verdict `CALIBRATED_NONEXACT`.
The frozen primary H1 arm has plus-one empirical p-value `3314/4097`; the
planted control has `1/4097`. No statistic was replaced or refit.
[pcc:unverified]

![Frozen empirical calibration by arm](figure.png)

# Frozen arms

| Arm | Coverage | Matches | Polarity | Null >= observed | Plus-one p |
|:--|--:|--:|--:|--:|--:|
| primary_h1 | 558 | 284 | 0 | 3313 | 3314/4097 |
| secondary_h3 | 564 | 308 | 0 | 491 | 492/4097 |
| even_h2 | 554 | 277 | 0 | 4096 | 4097/4097 |
| x_direction_h1 | 552 | 276 | 0 | 4096 | 4097/4097 |
| scaled_h1 | 558 | 294 | 1 | 1620 | 1621/4097 |
| pair_rotation | 558 | 314 | 0 | 137 | 138/4097 |
| rational_zero | 566 | 283 | 0 | 4096 | 4097/4097 |
| planted | 566 | 566 | 0 | 0 | 1/4097 |

# Custody

- Scientific source revision:
  `5df9f72e0e68a9ba2154d585c4ef7fa09b1e7d15`
- Workflow revision:
  `fdcab34a48b2c203149277344bcbf556baac7e79`
- Bridge run `49117342187`, attempt 1, observed zero downstream dispatches
  before emitting exactly run `49117356295`.
- Scientific run `49117356295`, attempt 1, was admitted as the earliest and
  only indexed dispatch.
- Evidence artifact `16677272550`: ZIP SHA-256
  `3f1cee616dc2d6b2dcc78c79995ef50073b52e699dc362f678f30fd82742fe65`.
- All 20 scientific payload entries pass the artifact's internal manifest;
  both producer directories are byte-identical across result, ledger,
  calibration, seed streams, and costs.
- The retained static verifier was replayed locally against producer `run-1`;
  its exit 1, empty stdout and refusal stderr are byte-identical to custody.
- No AWS credentials were present, no scientific retry occurred, and the
  terminal receipt finalized.

# Verification boundary

The independent verifier recomputed the ledger, calibration, and seed
streams, then refused:

> H123 verifier refusal: costs.tsv semantic mismatch

The exact frozen sources differ in accounting order. Producer `point_add`
computes and charges `y1+y2` before testing `x1==x2`; verifier `point_plus`
uses short-circuit evaluation and computes that sum only when `x1==x2`.
Consequently the verifier's setup `fp_add` count differs even though the two
producer executions agree byte-for-byte. The refusal happened before the
verifier compared `result.json`, before verifier pass 2, and before any of the
seven mutation executions. Therefore the retained result is not represented
as fully independently verified. [pcc:unverified]

Run `49117356295` must not be rerun. A successor may freeze a corrected cost
convention under a new protocol/run identity, but may not overwrite or replace
this observation.

# Sources

1. GitHub Actions run 49117356295:
   <https://github.com/isogeny-labs/crypto/actions/runs/49117356295>
2. Dispatch bridge run 49117342187:
   <https://github.com/isogeny-labs/crypto/actions/runs/49117342187>
3. Frozen protocol: `research/h123_hasse_gauss_manin_20261213/PROTOCOL.md`.
4. Frozen registration:
   `research/h123_hasse_gauss_manin_20261213/REGISTRATION.md`.
5. Compact machine-readable custody record: `artifact-manifest.json`.
6. Exact arm values: `calibration.tsv`; exact producer cost table:
   `costs.tsv`; terminal transport receipt: `transport.json`.
