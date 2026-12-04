# fqkara run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `730ca2d1fc`. There is no amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Run 1's input list, as the runner assembled it, hashes to the same value as the quadtab and divlead runs' (`raw1.sha256.sha256`).
- Arm A: `quadtab_prepare`, hash-checked against `../../quadtab/runs/build.out`. Arm B: `fqkara_prepare`. Hashes are in `build.out`.
- Hardware: local non-isolated container, one fqkara process at a time. The host was shared with the ladder run, the rankskip run and dev profiling. No paid compute.

## Gates

| Gate | Result |
|---|---|
| IDENTITY: all 128 targets; every output byte-identical; summary equal outside phases, rank checks and wall | pass |
| RANK: all 128 targets; rank checks equal in full outside the `wall_ns` keys | pass |
| PC1: A equals run 1's summary, and the quadtab run's arm B relations/front/descent | pass |
| PC0: the patched binary without `FQKARA` equals A on targets 0–1, costs included | pass |

## Endpoints, exactly as `analyze.py` printed them

128 targets, ratio of sums, paired cluster bootstrap, seed 20261209.

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary)** | **0.9801** | 0.9799–0.9803 |
| R_front | 0.9816 | 0.9815–0.9818 |
| R_descent_prepare | 0.9991 | 0.9991–0.9991 |
| R_prepare_total | 0.9910 | 0.9904–0.9915 |
| R_linear_algebra | 1.000 | 1.000–1.000 |
| E2E_with_l1c1_descent | 0.9871 | 0.9867–0.9874 |
| R_relations_vs_frozen_pipeline | 0.514 | 0.513–0.516 |
| E2E_vs_original_baseline | 0.391 | 0.373–0.409 |
| CPU_prepare_indicative | 1.023 | 1.014–1.032 |

**Verdict (primary): REDUCES.** The upper bound, 0.9803, is below 1 but not below 0.8. The preregistered prediction was R_relations about 0.979, R_front about 0.981 and R_descent_prepare about 0.999. The measured values are 0.980, 0.982 and 0.999. The verdict comes from the rule.

Mean counted bitops per target:
- relations: 1.093e12 → 1.072e12;
- front: 1.198e12 → 1.176e12.

The CPU ratio is above 1. bitop/v1 charges an F_p product more than an addition, and Karatsuba trades products for additions. On this host the native time did not fall; with a shared host this reading is indicative only. The saving is in the counted cost model, which also prices the Karatsuba-model rho reference.

## What it changes end to end (post hoc composition, not preregistered)

Each target's front is composed with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index). The descent is not credited with any saving.

| | quadtab (arm A) | + fqkara (arm B) |
|---|---:|---:|
| End to end (mean bitops, lower bound) | 1.699e12 | **1.677e12** |
| Distance to rho at w = 0, registered | 0.01097 | **0.01083** |
| Distance to rho at w = 0, Karatsuba model | 0.01736 | **0.01713** |

The Karatsuba-model rho reference prices rho with the same tower arithmetic that arm B now uses, so the last row compares like with like on the field arithmetic. Both sides are lower bounds, and §5a forbids ranking while the null-count gaps stay open. This is the distance remaining.

## Deviations and gaps

1. None from the protocol.
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list (`out/` and `log/`, not the copied run-1 list) is `RAW.sha256.part00..02`. `cat` them in order and the result hashes to `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody and no `bench.record/v1`.
3. The CPU ratio is indicative only, because the host was shared.
4. This README is written by the orchestrator, not the runner.
