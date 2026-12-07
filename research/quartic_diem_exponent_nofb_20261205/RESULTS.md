# R14: exponent of `2lp-sfb-sge-nofb`, q = 4099 ... 262147, with a frozen prediction for 262147

Every figure `[pcc:unverified]`. Local development measurement on the shared 4-vCPU container, **pre-gate** (no replay certificate, validator report or measured matched rho; no isolab/EKS route).
Protocol [`PROTOCOL.md`](PROTOCOL.md), [`AMENDMENT1.md`](AMENDMENT1.md) (freeze 1b), `PREDICTION.md` (freeze 2); hashes in `frozen.sha256`, dated in `FREEZE_LOG.md` (freeze-1 files in git commit 276883eb02).
Binary `genus_ladder e51bee94...` (`binary.sha256`), HEAD `d3a68e1c225f` at copy time, `src/` clean (`source_state.txt`). Data `raw/*.jsonl.gz` (`data.sha256` holds the hashes of the DECOMPRESSED files, including the search chunks). `analysis.json`, `tables.md` from `analyze.py`; `fig_r14_exponent.svg` from `render.py`.

![fig](fig_r14_exponent.svg)

## Headline

- Over 4099 ... 262147 the nofb arm's total count (GAE at w = 1) scales as **q^1.080 [1.045, 1.113] run-level, [1.037, 1.119] curve-level**, against analytic negation-rho q^1.501. The arm/rho slope is **-0.421** (interval from the arm alone [-0.456, -0.388] run, [-0.464, -0.381] curve; the R13-A band 0.67 to 1.15 shifts a slope over this window by up to +-0.130).
- The frozen 262147 prediction held for the scored quantities: total at w = 1, la_mul and attempts all fell inside their intervals; Q2, Q3, Q4, Q5 hold. The arm is still above ideal rho at every q in GAE terms (mean arm / mean model rho at w = 1: 8.86, 5.33, 2.71, 2.06, **1.61** at 262147; with the band 1.40 to 2.40). Distance remaining, not a gate. At w = 0.1 it is 0.16 (band 0.14 to 0.24), below rho; the order changes inside the 5a band, so no ranking claim.
- Original C0 failed, amended C0 holds (below).

## Q1 and C0

Original C0 (frozen in PROTOCOL.md, includes `cantor_mul`, `cantor_inv`): **0 of 160 identical, failed** (`c0_original.json`, `c0_diff.md`). The cause is the optimisation of `plane_quartic_pic.rs` by commits c4d59e13df and 26dc1327b0 (reported by the coordinator, who checked it [pcc:unverified]; the parent's `source.sha256` did not hash that file). Picard counter new/parent 0.704, same output.
Amended C0 (AMENDMENT1.md: all fields that enter the cost and certificate; Picard counters reported separately): **160 of 160 identical**. Q1 verdict: amended C0 holds; the original definition failed and is reported as failed. The amendment was written after seeing the failure (and, a disclosed order slip, after I had edited and run `analyze.py stage1` once); no 262147 data existed.

## Frozen prediction beside the measurement at q = 262147 (nofb arm; Panel B means over 16 runs, 4 curves)

| quantity | frozen point | frozen 95% PI | measured mean | position |
|---|--:|---|--:|---|
| total w=1 | 1.828e8 | [1.363e8, 2.451e8] | 1.912e8 | inside |
| total w=0.1 | 1.828e7 | [1.365e7, 2.449e7] | 1.914e7 | inside |
| total w=0 (= Pic = group_ops) | 1.450e4 | [1.250e4, 1.682e4] | 1.752e4 | **above** (not scored: Q3 scores total w=1) |
| la_mul | 3.899e6 | [1.337e6, 1.137e7] | 4.520e6 | inside |
| la_add + la_mul | 1.096e8 | [4.481e7, 2.682e8] | 1.329e8 | inside |
| relation | 7.430e7 | [4.795e7, 1.151e8] | 5.782e7 | inside |
| attempts | 1.316 | [0.477, 3.626] | 1.50 (range 1 to 3) | inside |
| wall s (Panel A contended, Panel B alone) | 1.178 | [0.814, 1.707] | 1.339 | inside (confounded by contention) |
| FPM, secondary, instrument-dependent | 1.004e8 | [8.253e7, 1.221e8] | 9.731e7 | inside |

Group operations (w = 0) lie above their interval (the certificate and attempts count), a quantity that is under 0.01% of the w = 1 total.

## Per-q table (nofb arm, means; paired `2lp-sfb-sge` in `tables.md`)

| q | runs | curves | total w=1 | la_mul | attempts mean (min..max) | wall s |
|--:|--:|--:|--:|--:|--|--:|
| 4099 | 20 | 5 | 2.055e6 | 7.80e4 | 1.00 (1..1) | 0.02 |
| 16411 | 20 | 5 | 9.914e6 | 3.72e5 | 1.40 (1..2) | 0.08 |
| 65537 | 20 | 5 | 4.033e7 | 9.61e5 | 1.10 (1..2) | 0.29 |
| 131101 | 20 | 5 | 8.666e7 | 2.11e6 | 1.30 (1..3) | 0.64 |
| 262147 | 16 | 4 | 1.912e8 | 4.52e6 | 1.50 (1..3) | 1.34 |

Wall for 4099..131101 was measured beside 3 search threads (4 vCPU); 262147 alone, one thread.

## Exponents (slope of ln mean on ln q; 95% run-level / curve-level), nofb arm

| quantity | 4099..262147 | 4099..131101 | top octave 131101..262147 (local) |
|---|---|---|---|
| total w=1 | **1.080** [1.045, 1.113] / [1.037, 1.119] | 1.072 [1.039, 1.105] / [1.049, 1.096] | 1.142 [0.826, 1.451] / [0.765, 1.505] |
| total w=0.1 | 1.079 [1.045, 1.112] / [1.036, 1.119] | 1.072 [1.039, 1.104] / [1.049, 1.095] | 1.142 |
| total w=0 (group_ops) | 0.785 [0.715, 0.850] / [0.712, 0.846] | 0.754 [0.665, 0.842] / [0.694, 0.814] | 1.012 [0.407, 1.601] |
| la_mul | 0.943 [0.901, 0.981] / [0.893, 0.990] | 0.919 [0.873, 0.962] / [0.878, 0.960] | **1.098** [0.708, 1.482] / [0.655, 1.519] |
| la_add + la_mul | 1.174 [1.128, 1.216] / [1.117, 1.225] | 1.142 [1.098, 1.186] / [1.106, 1.181] | 1.380 [0.951, 1.792] / [0.856, 1.864] |
| relation phase | 0.961 [0.940, 0.982] / [0.940, 0.981] | 1.002 [0.977, 1.028] / [0.983, 1.020] | 0.711 [0.548, 0.868] |
| Pic (group_ops) | 0.785 | 0.754 | 1.012 |
| attempts | 0.066 [0.022, 0.107] / [0.012, 0.116] | 0.045 [0.001, 0.088] / [0.007, 0.083] | 0.207 [-0.214, 0.618] / [-0.291, 0.678] |
| wall (confounded) | 0.991 [0.948, 1.032] / [0.946, 1.031] | 0.970 [0.921, 1.018] / [0.940, 1.001] | 1.076 [0.785, 1.363] |
| FPM (secondary, instrument-dependent) | 0.856 [0.810, 0.901] / [0.809, 0.898] | 0.861 [0.807, 0.918] / [0.823, 0.899] | 0.841 [0.467, 1.195] |
| analytic rho | 1.501 | 1.501 | 1.500 |

The FPM exponent (0.86) is lower than the GAE exponent mainly because the Picard arithmetic and `la_add` are priced differently; it depends on the optimised Picard code and is not comparable to R13-A's 1.03 without that caveat. `la_add + la_mul` (1.17) is the larger linear-algebra count and rises more steeply than `la_mul`.

## Scorecard

| id | verdict | evidence |
|---|---|---|
| Q1 | amended C0 **holds** (160/160); original C0 **fails** (0/160) | AMENDMENT1.md, `c0.json`, `c0_original.json` |
| Q2 upper < 1.30 and excludes rho 1.5 | **holds** | 1.080, upper 1.113 (run) and 1.119 (curve), below 1.30 and 1.5; 5 cells, 4 at 262147 |
| Q3 means inside intervals | **holds** (total w=1, la, attempts inside; total not above) | table above |
| Q4 attempts <= PI upper | **holds** | mean 1.50, max 3, bound 3.63; curve 155 has attempts 3, 2, 1, 3 |
| Q5 la_mul top-octave exponent <= 1.5 | **holds on the point estimate** | 1.098 [0.708, 1.482] run-level; curve-level upper 1.519 is above 1.5 |

## Deviations and limits

1. Amendment 1 (C0 re-definition, `fpm`), with the disclosed order slip.
2. Panel B has 4 curves (92, 103, 113, 155). The search was stopped by me at 2026-12-06T00:47:23Z for Panel B: seeds 93 to 173 fully tested, chunks for seeds 174 to 182 killed mid-way (unknown tested range, no instance emitted). Curves found at 93 to 173: 103, 113, 155. The search was admission-only.
3. Only 4 curves and 16 runs at 262147, so its mean is noisier than the 20-run stage-1 cells (PROTOCOL.md section 7); 5 grid points, 2 of the stage-1 fit's 4 points are the lowest-q cells. The curve-level interval with 4 curves is rough.
4. Panel A wall was contended by 3 search threads; Panel B ran with nothing else (`raw/ctx_*.txt`). Wall is not scored.
5. The rho exponent is analytic (model sqrt(pi r / 4) on the instances); no rho was measured here. Band 0.67 to 1.15 is from R13-A.
6. 262147 instance data: the curve database (ecdb) could not be queried (no AWS credentials in this container) and the lead atlas is not available here (no sibling checkout).
7. `posthoc_panelA.*` and `c0_diff.*` were written after the C0 failure and are superseded by this analysis; `posthoc_panelA.py` is kept for the record.
8. Not done (out of scope): leaderboard, benchmark record, session log, ACTIVE.md, git, PDF report.

## What this does and does not establish

On a shared host, with synthetic prime-order plane quartics, the nofb arm's count follows q^1.08 from 4099 to 262147 and the 262147 cell matched a prediction frozen from the four lower cells for the total, linear algebra and attempts. This supports the claim that the arm separates from analytic negation rho's slope of 1.5, with a rho uncertainty band carried only through the 0.67 to 1.15 prior factor. It does not show that the arm costs less than rho (it costs about 1.6 times ideal rho in GAE at w = 1 at 262147), does not extend beyond 2^18, rests on 4 curves at the top cell, and is pre-gate with no validator or replay.
