# divlead run: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `b236ef7bc1` (merged in #6627), before any data. No amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm A: the lasmall run's `lasmall_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1`, hash-checked against `../../lasmall/runs/build.out`. Arm B: `divlead_prepare` with `DIVLEAD=1` added; hashes in `build.out`. `patch_divlead.py` prints no line of its own in `build.out`; the patched `jv_sieve.rs` hash there differs from lasmall's.

## Gates

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass (`controls.kv`) |
| RANK (all 128 targets: rank checks equal in full outside the `wall_ns` keys, operation counts included) | pass (`controls.kv`) |
| PC1 (arm A equals run 1's summary and the lasmall run's relations/front/descent) | pass (`controls.kv`) |
| PC0 (patched binary without `DIVLEAD` equals arm A on targets 0–1, costs included) | pass (`controls.kv`) |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary, counted bitop/v1)** | **0.946** | 0.946–0.946 |
| R_linear_algebra | 1.000 | 1.000–1.000 |
| R_front (all phases except descent) | 0.950 | 0.950–0.950 |
| E2E_with_l1c1_descent | 0.964 | 0.963–0.965 |
| R_relations_vs_frozen_pipeline | 0.566 | 0.563–0.568 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_O + C_base) | 0.416 | 0.397–0.436 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 1.007 | 1.000–1.014 |

**Verdict (primary): REDUCES** (upper bound 0.946 < 1.0, not below 0.8).

The preregistered prediction from t0000 and t0001 was about 0.946 for R_relations and about 0.950 for R_front; the measured 0.946 and 0.950 agree. The verdict comes from the rule.

Mean counted bitops per target: relations 1.246e12 → 1.179e12; front 1.351e12 → 1.284e12.

The CPU ratio does not move (1.007, interval touching 1.0). The skipped product is one 58-bit modular product per division step, a few percent of the counted relations cost, and the native prepare is dominated by other work; the host is shared, so this column cannot resolve a change of that size.

## What it changes end to end (post hoc composition, not preregistered)

This composes each target's arm B front with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index).

| | L1+C1 | + relroots | + frobsplit | + invtab | + fdsq | + lasmall | + divlead |
|---|---:|---:|---:|---:|---:|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 | 2.422e12 | 2.238e12 | 2.188e12 | 1.851e12 | **1.784e12** |
| Relations share | 69% | 63% | 61% | 58% | 57% | 67% | 66% |
| Linear algebra share | 15% | 17% | 18% | 20% | 20% | 6% | 6% |
| Descent share | 16% | 19% | 21% | 22% | 23% | 27% | 28% |
| Distance to rho at w = 0, registered (ratio of sums) | 0.0195 | 0.0166 | 0.0156 | 0.0144 | 0.0141 | 0.0120 | **0.0115** (per-target median 0.0113, range 0.0081–0.0225) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 | 0.0247 | 0.0229 | 0.0224 | 0.0189 | 0.0182 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is distance remaining, not a ranking.

## Deviations and gaps

1. None from the protocol. The run was not interrupted.
2. Raw outputs are LOCAL in the runner's ephemeral scratch. Their SHA-256 list (the run's own `out/` and `log/` files, excluding the copied run-1 input list) is in `RAW.sha256.part00..02` (split at 60000 bytes; `cat` them in order, and the result hashes to `RAW.sha256.sha256`). `raw1.sha256.sha256` is the hash of run 1's input list as the runner assembled it; it matches the lasmall run's.
3. AWS is not available to this lane: there is no S3 custody of the raw outputs and no `bench.record/v1` record can be written for this run.
4. The CPU ratio is indicative only: the host is shared.
5. This README is written by the orchestrator, not the runner. It is not an input to any verdict.
