# invtab run: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md`, freeze commit `230990dfb5` (merged in #6488), before any data. No amendment.
- `sources.check`: every file in `../SOURCES.sha256` checked OK before the run.
- Hardware: one process at a time, local non-isolated container. No paid compute.
- Arm A: the frobsplit run's `frobsplit_prepare` with `RELROOTS=1 FROBSPLIT=1`, hash-checked against `../../frobsplit/runs/build.out`. Arm B: `invtab_prepare` with `RELROOTS=1 FROBSPLIT=1 INVTAB=1`; hashes in `build.out`.

## Gates (`controls.kv`)

| Gate | Result |
|---|---|
| IDENTITY (all 128 targets: every output byte-identical; summary equal outside phases, rank checks and wall) | pass |
| PC1 (arm A's relations/front/descent equal the frobsplit results) | pass |
| PC0 (patched binary without `INVTAB` equals arm A on targets 0–1) | pass |

## Endpoints, exactly as `analyze.py` printed them (128 targets, ratio of sums, paired cluster bootstrap)

| Ratio (B / A) | Point | 95% |
|---|---:|---|
| **R_relations (primary, counted bitop/v1)** | **0.876** | 0.876–0.876 |
| R_front (all phases except descent) | 0.904 | 0.904–0.905 |
| E2E_with_l1c1_descent | 0.924 | 0.923–0.926 |
| R_relations_vs_frozen_pipeline (B over run 1's original relations) | 0.622 | 0.619–0.624 |
| E2E_vs_original_baseline (front_B + C_l1c1) / (front_O + C_base) | 0.522 | 0.498–0.546 |
| CPU_prepare_indicative (user+sys, non-isolated host) | 0.974 | 0.971–0.978 |

**Verdict (primary): REDUCES** (upper bound 0.876 < 1.0, not below 0.8).

The preregistered prediction from t0000 alone was about 0.876; the measured 0.876 agrees. The verdict comes from the rule.

Mean counted bitops per target: relations 2.084e12 (original) → 1.479e12 (frobsplit) → 1.295e12 (invtab); front 2.526e12 → 1.921e12 → 1.738e12.

The CPU saving (2.6%) is again much smaller than the counted one (12%). The table replaces about 3 F_p multiplications (3 × 1230 bitops) per base step by one 2-word read (128 bitops), so the counted gain rests on bitop/v1 pricing a table read far below a multiplication. Natively the batch inversion was already cheap. As the protocol says, the table has p entries, the same order as the sieve's existing per-line arrays, so it does not change the memory class at this size; at a much larger p it would.

## What it changes end to end (post hoc composition, not preregistered)

This composes each target's arm B front with run 1's counted L1+C1 descent (`../../e2e-l1c1/compose.per-target.json`, matched by index).

| | L1+C1 | + relroots | + frobsplit | + invtab |
|---|---:|---:|---:|---:|
| End to end (mean bitops, lower bound) | 3.026e12 | 2.566e12 | 2.422e12 | **2.238e12** |
| Relations share | 69% | 63% | 61% | 58% |
| Linear algebra share | 15% | 17% | 18% | 20% |
| Descent share | 16% | 19% | 21% | 22% |
| Distance to rho at w = 0, registered (ratio of sums) | 0.0195 | 0.0166 | 0.0156 | **0.0144** (per-target median 0.0142, range 0.0109–0.0254) |
| Distance to rho at w = 0, Karatsuba model | 0.0309 | 0.0262 | 0.0247 | 0.0229 |

Both sides are lower bounds. §5a forbids ranking against rho while the null-count gaps (`../../complete-accounting/` gaps #9–#13) stay open, and the 0.1 and 1 GAE band rows are not computed. So this is distance remaining, not a ranking.

## Deviations and gaps

1. **Attempt 1 discarded.** A container restart killed the first launch of the frozen run after 46 of 128 targets (no `stop.txt`, no analysis). None of its data was read for any endpoint. The unchanged frozen `run.sh` was relaunched from the start in a fresh directory; everything here comes from attempt 2 only.
2. Raw outputs are LOCAL in the runner's ephemeral scratch. Their SHA-256 list is in `RAW.sha256.part00..02` (split at 60000 bytes; `cat` them in order, and the result hashes to `RAW.sha256.sha256`). Correction: the first version of this README committed run 1's input list (`raw1.sha256`, whose hash is `raw1.sha256.sha256`) in 14 parts under this name; it is replaced by this run's own output list. S3 custody and the `bench.record/v1` record are blocked on the expired AWS keys, as for the earlier runs.
3. The CPU ratio is indicative only: the host is shared.
4. This README is written by the orchestrator, not the runner. It is not an input to any verdict.

## Files

`analysis.json`, `results.tsv` (columns: index, then relations/front/descent bitops, wall ns, CPU s for A and then B, then public SHA-256), `controls.kv`, `build.out`, `sources.check`, `raw1.sha256.sha256` (run 1's input list, checked by `run.sh`), `RAW.sha256.part00..02`, `RAW.sha256.sha256`.
