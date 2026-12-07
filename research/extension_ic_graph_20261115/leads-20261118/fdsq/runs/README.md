# fdsq run: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `2e0ddc1151` (merged in #6518), before any data. No amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm A: the invtab run's `invtab_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1`, hash-checked against `../../invtab/runs/build.out`. Arm B: `fdsq_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1`; hashes in `build.out`.

## Gates (`controls.kv`)

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass |
| PC1 (arm A's relations/front/descent equal the invtab results) | pass |
| PC0 (patched binary without `FDSQ` equals arm A on targets 0–1) | pass |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary, counted bitop/v1)** | **0.962** | 0.962–0.962 |
| R_front (all phases except descent) | 0.971 | 0.971–0.972 |
| E2E_with_l1c1_descent | 0.978 | 0.977–0.978 |
| R_relations_vs_frozen_pipeline (B over run 1's original relations) | 0.598 | 0.595–0.600 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_O + C_base) | 0.510 | 0.488–0.535 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 0.963 | 0.958–0.967 |

**Verdict (primary): REDUCES** (upper bound 0.962 < 1.0, not below 0.8).

The preregistered prediction from t0000 alone was about 0.962; the measured 0.962 agrees. The verdict comes from the rule.

Mean counted bitops per target: relations 2.084e12 (original) → 1.295e12 (invtab) → 1.246e12 (fdsq); front 2.526e12 → 1.738e12 → 1.688e12.

Unlike invtab, this saving shows up in CPU time about as strongly as in the count (3.7% against 3.8%). It removes field additions, which are real work natively, rather than trading a priced product for a cheaper priced read.

## What it changes end to end (post hoc composition, not preregistered)

This composes each target's arm B front with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index).

| | L1+C1 | + relroots | + frobsplit | + invtab | + fdsq |
|---|---:|---:|---:|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 | 2.422e12 | 2.238e12 | **2.188e12** |
| Relations share | 69% | 63% | 61% | 58% | 57% |
| Linear algebra share | 15% | 17% | 18% | 20% | 20% |
| Descent share | 16% | 19% | 21% | 22% | 23% |
| Distance to rho at w = 0, registered (ratio of sums) | 0.0195 | 0.0166 | 0.0156 | 0.0144 | **0.0141** (per-target median 0.0139, range 0.0107–0.0250) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 | 0.0247 | 0.0229 | 0.0224 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is distance remaining, not a ranking.

## Deviations and gaps

1. None from the protocol. The run was not interrupted.
2. Raw outputs are LOCAL in the runner's ephemeral scratch. Their SHA-256 list is in `RAW.sha256.part00..02` (split at 60000 bytes; `cat` them in order, and the result hashes to `RAW.sha256.sha256`). S3 custody and the `bench.record/v1` record are blocked on the expired AWS keys, as for the earlier runs.
3. The CPU ratio is indicative only: the host is shared.
4. This README is written by the orchestrator, not the runner. It is not an input to any verdict.

## Files

`analysis.json`, `results.tsv` (columns: index, then relations/front/descent bitops, wall ns, CPU s for A and then B, then public SHA-256), `controls.kv`, `build.out`, `sources.check`, `raw1.sha256.sha256` (run 1's input list, checked by `run.sh`), `RAW.sha256.part00..02`, `RAW.sha256.sha256`.
