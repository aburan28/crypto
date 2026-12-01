# Protocol (frozen before any session of this lane): the 2026-11-19 binary k-sum arms re-run as ecbench records

2026-12-01. Lane 3. Scope: generic random-binary curves only, ONE target charged cold, no multi-target method, no weak family (no GHS/Weil-descent,
anomalous, MOV/small-embedding-degree curve). Every number is `[pcc:unverified]`. Counted cost (L0), single thread (`RAYON_NUM_THREADS=1`), one shared host,
not an admitted measurement: no leaderboard/benchmarks row, no VALIDATION.json. No `src/` edit. This is an instrument check, not a new lever:
relabelling and accounting changes are not improvements, and nothing here is claimed as an improvement over the incumbent.

## 1. Question

`research/ic_binary_generic_incumbent_20261119` (lane B) measured the generic binary incumbent (pruned negation-folded k-sum, `ksum:m=4|5,prune=1`, base
`binary-multiplier:size=N,mult=1`) and a `free=1` candidate through `examples/icbin_ksum_free.rs`, because `ecbench` could not dispatch `ksum` on a binary curve.
The dispatch is restored in `solve_ic_binary` (`src/cryptanalysis/ecbench/methods.rs`, verified at HEAD e099668ace: `"ksum" => Box::new(KSumOracle::new(ms))`).
Does the ecbench record of the same arms, on the same curves and the same 48 targets per replicate, reproduce the example's S (GAE per sqrt r, at w = 0, 0.1, 1 per
unpriced native operation, `ecbench band` pricing) and the same distance to the matched negation-map rho?

## 2. Design (frozen; `make_specs.py`, `SPECS.sha256`)

- Curves (explicit binary, from lane B's specs): B21 `icv1-f2m21-t2591-de54d72e`, B24 `icv1-f2m24-tm3047-2d0c0e8c`, B27 `icv1-f2m27-t12543-569dca8b`.
- Targets: lane B's `target_seed` (20261119000 + 10 n + replicate), 48 public targets per replicate, 3 replicates: the targets are the identical 48 x 3 points per curve
  (checked on B27-r1, 4 targets, in a pre-protocol timing smoke, see 6). Rounds: 3 per spec (algorithm seed per (arm, target, round) from the new measurement seed
  20261201000 + 10 n + replicate, NOT lane B's: the two instruments therefore share targets but not algorithm seeds, so they are compared by pooled means, not run by run).
  432 measured runs per arm per curve. `ecbench.spec/v2`, `curve_policy` diagnostic (off-panel curves), isolation L0, `--cpus none --allow-busy`, own lock file.
- Deviation from the task text ("8 targets x 2-3 rounds"), registered now: the 5% agreement of P2 cannot be tested with 24 runs per arm. From lane B's raw data the coefficient
  of variation of one run is 0.06-0.21 for k4-p / k5-p, so the standard error of a 432-run mean is 0.3-1.0% and of a difference of two such means 0.4-1.4%, while with
  24 runs it would be 1.3-4.4% and 1.9-6.2%. The 432-run design costs about 0.1 s a run (about 25 min for all 9 specs), within the 60-minute budget.
- Arms per spec (13): `rho-neg` (reference, matched), `rho-neg-aa` (control); incumbent family `k{4,5}-p-{m1,p0,p1,p2}` (`ksum:m,prune=1`, N = N0 + delta, N0 =
  (m4, m5): B21 (10, 9), B24 (12, 9), B27 (16, 12); `k4-p-p0` and `k5-p-p0` role baseline); `k4-pf-p0`, `k5-pf-p0` (`ksum:m,prune=1,free=1`, N0 only: the oracle string
  is accepted by ecbench and `free_rows_emitted` appears in the record counters); `k5-p-p0-aa` (control: the same method as `k5-p-p0`). The `free=1` arms at N0 + delta and the
  strictest-vs-strictest T2 over 8 candidate arms of lane B are NOT re-run (wall-time budget): only the fixed-configuration T1 at N0 is re-measured.
- Cost: `cost.s` of each record (GAE / sqrt r) and, at w = 0.1 and 1, `ecbench band --weights 0,0.1,1` (unpriced native work and counted table inserts priced at w per
  operation, the default since 2026-11-08), recomputed per record by the analysis script from the same band rule. Matched reference: `rho-neg` of the same spec, band-priced.
- Verification: every record `verified`; `ecbench verify --dir <session> --replay 150 --replay-seed 20261201` on every session (counts must replay identically);
  A/A pairs exactly 1.000.
- The lane B values are read from `../ic_binary_generic_incumbent_20261119/results.json` (`curves.<n>.arms.<arm>.S`, `rho_neg_S`) only after the sessions are complete.

## 3. Predictions (falsifiable; not edited after the first session record)

Notation: `S_e(arm, w)` pooled mean over the 432 runs of this lane, `S_x(arm, w)` lane B's example value, ratio `q = S_e / S_x`.
- **P1 (hard gate).** Every run of every arm is `verified` (0 failures), and every `ecbench verify --replay` receipt is clean.
- **P2 (the registered prediction).** `|q - 1| <= 0.05` for every incumbent arm `k{4,5}-p-{m1,p0,p1,p2}` (8 arms) at every curve (3) and weight (3): 72 cells, all within 5%.
  Expected noise alone gives |q - 1| below 3% in a typical cell; the prediction is falsified if any cell exceeds 5%, and reported per cell either way.
- **P3.** The same for the two `free=1` arms at N0 (`k4-pf-p0`, `k5-pf-p0`; 18 cells), all within 5%.
- **P4 (distance to rho).** For each curve and weight, the strictest incumbent arm of this lane (minimum pooled S over the 8 incumbent arms) has `S / S(rho-neg)` in [5.1, 7.0],
  with `S(rho-neg)` from this lane's matched rho sessions (band-priced). All nine (curve, w) values lie in [5.1, 7.0]; lane B's values were 5.13-6.96.
- **P5 (rho instrument).** This lane's `rho-neg` S agrees with lane B's `rho_neg_S` (B21 1.250 / 1.359 / 2.337, B24 1.205 / 1.314 / 2.293, B27 1.028 / 1.123 / 1.977)
  within 5% in all nine (curve, w) cells (rho at N = 432 runs has a higher CV, so this is the weakest cell family; falsification would show a rho-pricing difference or noise).
- **P6.** The strictest incumbent at w = 0 is `k5-p-p0` on all three curves (lane B: yes), and it is the same arm as lane B's strictest at >= 8 of the 9 (curve, w) cells.
- **P7 (free=1, fixed configuration).** `S(k4-pf-p0) / S(k4-p-p0)` at B27 lies in [0.92, 0.96] at w = 0 (lane B: 0.939) and is 1.000 for `k5-pf-p0 / k5-p-p0` on B21 (no collision in a 9-column
  m = 5 table); on no curve is the strictest `free=1` N0 arm below the strictest incumbent by more than 2% at any w (lane B: at most 1.2%). Paired by (replicate, target, round) with a cluster bootstrap
  over (replicate, target), 4000 resamples, 95% interval.
- **P8 (A/A).** `rho-neg-aa / rho-neg = 1` and `k5-p-p0-aa / k5-p-p0 = 1` exactly (deterministic counts, same algorithm seeds per spec by arm method id) at every curve and weight.
  If the ecbench seed law gives the duplicate the same seeds this is exactly 1.0000; otherwise the check is that the ratio lies within the paired noise (reported with its interval).

Kill / reading rules. If P2 fails in some cell, the instruments are not interchangeable at that cell and lane B's cell must not be cited as ecbench-equivalent; the per-cell q and the
pooled-difference z-score `(S_e - S_x) / sqrt(se_e^2 + se_x^2)` (standard errors from per-run S in each instrument, lane B's from its raw jsonl) are reported to separate noise from a systematic offset.
Distance to rho is a distance remaining, never a pass/fail gate. Class of any improvement claim: none (instrument check; the incumbent is unchanged).

## 4. Not claimed

Wall time; a leaderboard/benchmarks row (no replay on a second host, no independent validator, no VALIDATION.json); anything beyond n = 21-27; any exponent; anything about security.

## 5. Reproduce (also in README.md)

`python3 make_specs.py`; for each spec `RAYON_NUM_THREADS=1 ./bin/ecbench run --allow-busy --lock ./.lane3.lock --spec specs/B<n>-r<rep>.json --out sessions/B<n>-r<rep> --cpus none`;
`./bin/ecbench verify --dir sessions/B<n>-r<rep> --replay 150 --replay-seed 20261201`; `./bin/ecbench band --dir sessions/B<n>-r<rep> --json band_B<n>-r<rep>.json`; `python3 analyze.py`.

## 6. Disclosures made before the first lane session

A pre-protocol timing smoke (scratchpad, not in this directory, 4 targets x 1 round on B27-r1 with 3 IC arms and rho-neg, the older specs' target seed) was run to learn the run rate (about 0.1 s)
and to confirm that the oracle string `ksum:m=5,prune=1,free=1` is accepted and that the targets equal lane B's. Its S values (k5p 4.9-7.2, k4pf 5.6-6.2 on 4 targets) were not used to set any prediction.
