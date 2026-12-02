# lasmall run: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `d866bcea18` (merged in #6556), before any data. No amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm A: the fdsq run's `fdsq_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1`, hash-checked against `../../fdsq/runs/build.out`. Arm B: `lasmall_prepare` with `LASMALL=1` added; hashes in `build.out`.

## Gates

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass (`controls.kv`) |
| STEPS (all 128 targets: every Lanczos attempt, step and kernel equal outside the operation counts; relations cost equal) | pass (run.sh stops on the first failing target; the run completed all 128) |
| PC1 (arm A's relations/front/descent equal the fdsq results) | pass (`controls.kv`) |
| PC0 (patched binary without `LASMALL` equals arm A on targets 0–1) | pass (`controls.kv`) |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_linear_algebra (primary, counted bitop/v1)** | **0.235** | 0.233–0.237 |
| R_relations | 1.000 | 1.000–1.000 |
| R_front (all phases except descent) | 0.800 | 0.797–0.804 |
| E2E_with_l1c1_descent | 0.846 | 0.842–0.850 |
| R_relations_vs_frozen_pipeline | 0.598 | 0.595–0.600 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_O + C_base) | 0.432 | 0.412–0.452 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 0.975 | 0.967–0.982 |

**Verdict (primary): MATERIAL-REDUCTION** (upper bound 0.237 < 0.8).

The preregistered prediction from t0000 and t0001 was about 0.24 for R_linear_algebra and about 0.78 for R_front; the measured 0.235 and 0.800 agree. The verdict comes from the rule.

Mean counted bitops per target: linear algebra 4.41e11 → 1.04e11; front 1.688e12 → 1.351e12.

The CPU ratio barely moves, as the protocol expected: natively the rank check is about 60 ms of a 30 s prepare. The counted saving is real arithmetic removed (58-bit products replaced by one to three modular additions), but its native share is small.

## What it changes end to end (post hoc composition, not preregistered)

This composes each target's arm B front with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index).

| | L1+C1 | + relroots | + frobsplit | + invtab | + fdsq | + lasmall |
|---|---:|---:|---:|---:|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 | 2.422e12 | 2.238e12 | 2.188e12 | **1.851e12** |
| Relations share | 69% | 63% | 61% | 58% | 57% | 67% |
| Linear algebra share | 15% | 17% | 18% | 20% | 20% | 6% |
| Descent share | 16% | 19% | 21% | 22% | 23% | 27% |
| Distance to rho at w = 0, registered (ratio of sums) | 0.0195 | 0.0166 | 0.0156 | 0.0144 | 0.0141 | **0.0120** (per-target median 0.0117, range 0.0084–0.0230) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 | 0.0247 | 0.0229 | 0.0224 | 0.0189 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is distance remaining, not a ranking.

## Deviations and gaps

1. None from the protocol. The run was not interrupted.
2. `controls.kv` records IDENTITY, PC1 and PC0; the STEPS gate is enforced per target inside `run.sh` (a failure stops the run with `KILL-STEPS`) and has no line of its own. The completed run is its evidence.
3. Raw outputs are LOCAL in the runner's ephemeral scratch. Their SHA-256 list (the run's own `out/` and `log/` files) is in `RAW.sha256.part00..02` (split at 60000 bytes; `cat` them in order, and the result hashes to `RAW.sha256.sha256`). S3 custody and the `bench.record/v1` record are blocked on the expired AWS keys, as for the earlier runs.
4. The CPU ratio is indicative only: the host is shared.
5. This README is written by the orchestrator, not the runner. It is not an input to any verdict.
