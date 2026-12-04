# qsplit run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered. Nothing here is a validated row or a ranking against rho.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `3b053b1381`. There is no amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK.
- Run 1's input list, as the runner assembled it, hashes to the same value as the fqkara, quadtab and divlead runs' (`raw1.sha256.sha256`).
- Arm A: `fqkara_prepare`, hash-checked against `../../fqkara/runs/build.out`. Arm B: `qsplit_prepare` (`6ab0479879`). Hashes are in `build.out`.
- Hardware: local non-isolated container, one qsplit process at a time. From about 19:20 to 21:05 UTC, a parallel dev workflow (round 10b, leads 1-4) shared the host and ran its builds and dev runs under its own lock. That affects wall and CPU readings only, not counted bitops. No paid compute.

## Gates

| Gate | Result |
|---|---|
| IDENTITY: all 128 targets; every output byte-identical; summary equal outside phases, rank checks and wall | pass |
| RANK: all 128 targets; rank checks equal in full outside the `wall_ns` keys | pass |
| PC1: A equals run 1's summary, and the fqkara run's arm B relations/front/descent | pass |
| PC0: the patched binary without `QSPLIT` and `DEGSKIP` equals A on targets 0–1, costs included | pass |

## Endpoints, exactly as `analyze.py` printed them

128 targets, ratio of sums, paired cluster bootstrap, seed 20261211.

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary)** | **0.9400** | 0.9397–0.9402 |
| R_front | 0.9453 | 0.9452–0.9454 |
| R_descent_prepare | 1.0000 | 1.0000–1.0000 |
| R_prepare_total | 0.9748 | 0.9731–0.9764 |
| R_linear_algebra | 1.0000 | 1.0000–1.0000 |
| E2E_with_l1c1_descent | 0.9616 | 0.9605–0.9627 |
| R_relations_vs_frozen_pipeline | 0.4833 | 0.4818–0.4848 |
| E2E_vs_original_baseline | 0.3761 | 0.3587–0.3941 |
| CPU_prepare_indicative | 0.9653 | 0.9570–0.9736 |

**Verdict (primary): REDUCES.** The upper bound, 0.9402, is below 1 but not below 0.8. The preregistered prediction was R_relations about 0.940, R_front about 0.945 and R_descent_prepare about 1.000. The measured values are 0.940, 0.945 and 1.000. The verdict comes from the rule.

Mean counted bitops per target:
- relations: 1.072e12 → 1.007e12;
- front: 1.176e12 → 1.112e12.

The CPU ratio, 0.965 (0.957–0.974), points the same way as the counted saving, but it is indicative only: the host was shared with dev work during part of the run.

## What it changes end to end (post hoc composition, not preregistered)

Each target's front is composed with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index). The descent is not credited with any saving.

| | fqkara (arm A) | + qsplit (arm B) |
|---|---:|---:|
| End to end (mean bitops, lower bound) | 1.677e12 | **1.612e12** |
| Distance to rho at w = 0, registered | 0.01083 | **0.01041** |
| Distance to rho at w = 0, Karatsuba model | 0.01713 | **0.01648** |

Cost shares of the arm B end-to-end mean: relations 62%, L1+C1 descent 31%, linear algebra 6%. Both sides of the distance are lower bounds, and §5a forbids ranking while the null-count gaps stay open. This is the distance remaining.

## Deviations and gaps

1. None to the protocol. The run started at 18:43 UTC and ended at about 21:15 UTC.
2. Raw outputs are LOCAL in ephemeral scratch. Their SHA-256 list (`out/` and `log/`, not the copied run-1 list) is `RAW.sha256.part00..02`. `cat` them in order and the result hashes to `RAW.sha256.sha256`. AWS is not available to this lane, so there is no S3 custody and no `bench.record/v1`.
3. The CPU ratio is indicative only, because the host was shared.
4. This README is written by the orchestrator, not the runner.
- Visual report: [report/REPORT.pdf](report/REPORT.pdf) (source `report/REPORT.md`, figures from `report/make_figures.py`).
