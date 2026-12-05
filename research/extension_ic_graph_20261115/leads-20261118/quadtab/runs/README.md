# quadtab run: result

Every number here is a producer result, [pcc:unverified]. No pcc claim is registered, and none of these numbers is a validated row.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `006e362fda` (merged in #6682), before any data. No amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm A: the divlead run's `divlead_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1`, hash-checked against `../../divlead/runs/build.out`. Arm B: `quadtab_prepare` with `QUADTAB=1` added; hashes in `build.out`. Neither `patch_divlead.py` nor `patch_quadtab.py` prints a line of its own in `build.out`. The patched `jv_sieve.rs` hash there (`3fe9ae90…`) differs from divlead's (`97e51b8a…`).

## Gates

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass (`controls.kv`) |
| RANK (all 128 targets: rank checks equal in full outside the `wall_ns` keys, operation counts included) | pass (`controls.kv`) |
| PC1 (arm A equals run 1's summary and the divlead run's relations/front/descent) | pass (`controls.kv`) |
| PC0 (patched binary without `QUADTAB` equals arm A on targets 0–1, costs included) | pass (`controls.kv`) |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary, counted bitop/v1)** | **0.928** | 0.926–0.929 |
| R_linear_algebra | 1.000 | 1.000–1.000 |
| R_front (all phases except descent) | 0.934 | 0.932–0.935 |
| E2E_with_l1c1_descent | 0.952 | 0.951–0.954 |
| R_relations_vs_frozen_pipeline | 0.525 | 0.523–0.526 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_O + C_base) | 0.396 | 0.378–0.415 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 0.925 | 0.919–0.931 |

**Verdict (primary): REDUCES** (upper bound 0.929 < 1.0, not below 0.8).

From t0000 and t0001 the preregistered prediction was about 0.935 for R_relations and about 0.941 for R_front. The measured values, 0.928 and 0.934, are a little lower. The verdict comes from the rule.

Mean counted bitops per target:
- relations: 1.179e12 → 1.093e12;
- front: 1.284e12 → 1.198e12.

These include the one-time table build in every target's arm B, about 1.7e10 bitops on t0000 [pcc:unverified].

The indicative CPU ratio, 0.925, also moves. The host is shared, so this is not a measured change in run time.

## What it changes end to end (post hoc composition, not preregistered)

This composes each target's arm B front with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index).

| | L1+C1 | + relroots | + frobsplit | + invtab | + fdsq | + lasmall | + divlead | + quadtab |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 | 2.422e12 | 2.238e12 | 2.188e12 | 1.851e12 | 1.784e12 | **1.699e12** |
| Relations share | 69% | 63% | 61% | 58% | 57% | 67% | 66% | 64% |
| Linear algebra share | 15% | 17% | 18% | 20% | 20% | 6% | 6% | 6% |
| Descent share | 16% | 19% | 21% | 22% | 23% | 27% | 28% | 29% |
| Distance to rho at w = 0, registered (ratio of sums) | 0.0195 | 0.0166 | 0.0156 | 0.0144 | 0.0141 | 0.0120 | 0.0115 | **0.0110** (per-target median 0.0107, range 0.0077–0.0218) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 | 0.0247 | 0.0229 | 0.0224 | 0.0189 | 0.0182 | 0.0174 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is the distance remaining, not a ranking.

## Deviations and gaps

1. None from the protocol. The run was not interrupted. The orchestrator's watcher process hit its time limit at 2 hours and was re-armed; the runner itself was untouched.
2. Raw outputs are LOCAL in the runner's ephemeral scratch. Their SHA-256 list covers the run's own `out/` and `log/` files and leaves out the copied run-1 input list. It is in `RAW.sha256.part00..02`, split at 60000 bytes: `cat` the parts in order and the result hashes to `RAW.sha256.sha256`. `raw1.sha256.sha256` is the hash of run 1's input list as the runner assembled it, and it matches the divlead run's.
3. AWS is not available to this lane. The raw outputs have no S3 custody, and no `bench.record/v1` record can be written for this run.
4. The CPU ratio is indicative only, because the host is shared.
5. This README is written by the orchestrator, not the runner. It is not an input to any verdict.
