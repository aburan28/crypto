# relroots run: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md`. Freeze commits `e8421099e8` and `a99b97951f` (wording only), both before data.
- Amendment 1 (`../AMENDMENT_1.md`, commit `8e7e3aa29b`, merged in #6423) was committed before this rerun produced data. It makes PC1 ignore nested `wall_ns` timing fields. The first launch had stopped on PC1 at t0000 for that reason, and its outputs are discarded.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm B binary and patched sources: hashes in `build.out`.

## Gates (`controls.kv`)

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass |
| PC1 (arm A summary equals run 1's committed summary for every target) | pass |
| PC0 (patched binary without `RELROOTS` equals arm A on targets 0–1) | pass |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary, counted bitop/v1)** | **0.779** | 0.776–0.782 |
| R_front (all phases except descent) | 0.818 | 0.816–0.820 |
| E2E_with_l1c1_descent | 0.848 | 0.845–0.851 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_A + C_base) | 0.599 | 0.572–0.627 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 0.725 | 0.720–0.730 |

**Verdict (primary): MATERIAL-REDUCTION** (upper bound 0.782 < 0.8).

The preregistered prediction from t0000 alone was about 0.77. The measured 0.779 agrees, and the verdict comes from the rule.

Mean counted bitops per target: relations 2.084e12 → 1.624e12, front 2.526e12 → 2.066e12.

## What it changes end to end (post hoc composition, not preregistered)

This composes the run's front ends with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index; the arm A front equals the composed front on every target).

| | L1+C1 (e2e-l1c1) | L1+C1 + relroots |
|---|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 |
| Relations share | 69% | 63% |
| Linear algebra share | 15% | 17% |
| Descent share | 16% | 19% |
| Distance to rho at w = 0, registered (ratio of means) | 0.0195 | **0.0166** (per-target median 0.0164, range 0.0125–0.0278) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is distance remaining, not a ranking.

## Deviations and gaps

1. The first launch stopped on PC1 (see above). It was handled by Amendment 1 before the rerun, with a fresh scratch directory.
2. Raw outputs (321 MB) are LOCAL in the runner's ephemeral scratch. Their SHA-256 list is in `RAW.sha256.part00..01`. S3 custody and the `bench.record/v1` record are blocked on the expired AWS keys, as for l1c1-cost run 1.
3. The CPU ratio is indicative only: the host is shared.
4. This README is written by the orchestrator, not the runner. It is not an input to any verdict.

## Files

`analysis.json`, `results.tsv` (columns: index, then relations/front/descent bitops, wall ns, CPU s for A and then B, then public SHA-256), `controls.kv`, `build.out`, `sources.check`, `raw1.sha256.sha256` (hash of the run-1 input hash list that was checked), `RAW.sha256.part00..01`.
