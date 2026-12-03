# Lane 3: the 2026-11-19 binary k-sum arms re-run as ecbench records (2026-12-01)

Every number is `[pcc:unverified]`. Counted cost (L0), single thread, one shared local host, not an admitted measurement: no leaderboard row, no `benchmarks/` row, no `VALIDATION.json`.
Scope: generic random-binary curves (n = 21, 24, 27), one target charged cold, no multi-target method, no weak family. No `src/` edit. Frozen design: [`PROTOCOL.md`](PROTOCOL.md)
(sha256 in `PROTOCOL.sha256`, registered 2026-12-01T04:49:45Z, before any session of this lane).

## Result

**This is an instrument check; it is not an improvement and none is claimed.** The incumbent is unchanged.

1. **The ecbench record of each incumbent arm reproduces the example-measured S of the 2026-11-19 study** (P2 held): all 72 cells (8 incumbent arms x 3 curves x w = 0, 0.1, 1) lie within 5%;
   the largest deviation is 2.3% (B21 `k4-p-p0`, q = 0.977), the mean q over all 90 cells (with the two `free=1` arms) is 0.997, no cell has |z| > 2.1 and 3 cells (B24 `k5-p-p1`, one per weight) have |z| of about 2.05
   (the expected count under pure noise is about 4 of 90). The two instruments therefore agree, within sampling noise, on the **IC side**. They share the 48 x 3 public targets but not algorithm seeds
   (so the agreement is of pooled means over 432 runs per arm per curve, not run by run).
2. **They do not agree on the matched rho reference at w > 0, and so the distance to rho differs** (P4 and P5 falsified as registered). The current binary's `rho.negation` records carry a counted
   native `jump_selections` (about 1.9-2.1 per sqrt r, against about 1.0-1.1 canonicalisations per sqrt r), which the current `ecbench band` prices at w (lane B's rho records had no such counter). Re-banding
   lane B's own old rho sessions with the current binary reproduces lane B's old values exactly (B21 rho-neg 1.191 / 1.294 / 2.220), so the change is in the records, not in the band code.
   At w = 0 nothing is priced and rho agrees (q = 1.043 / 0.953 / 1.036); at w = 0.1 and 1 rho-neg is 1.10-1.21 and 1.79-2.00 times lane B's value.
3. **Free rows, fixed configuration (P7 held), the ecbench record reproduces lane B's negative-at-the-level-that-counts result:** `free=1` is exposed by ecbench (`ksum:m=K,prune=1,free=1` is accepted; `free_rows_emitted` appears in the record,
   B27 `k4-pf-p0` 57 rows, B24 10, exactly lane B's 57 at B27) and `k4-pf-p0 / k4-p-p0` is 0.939 [0.935, 0.943] (w = 0) and 0.925 [0.921, 0.931] (w = 1) at B27, 0.980 [0.977, 0.983] at B24, 1.000 at B21; `k5-pf-p0 / k5-p-p0` is exactly 1.000.
   Lane B: 0.939 [0.935, 0.944], 0.926, 0.978 (B24). The `free=1` arms at N0 + delta and lane B's strictest-vs-strictest T2 were not re-run.

### Distance to matched rho-neg, S(strictest incumbent) / S(rho-neg), same targets (never a pass/fail gate)

The strictest incumbent is the minimum pooled S over the 8 `k{4,5}-p-{m1,p0,p1,p2}` arms at each w. Three readings of the same records, because the rho reference is priced differently from lane B (point 2 above):

| curve | w | strictest | (a) as `ecbench band` prints now | (b) rho priced as lane B (canonicalisations only) | (c) (a) and the IC walk's own hash charged too | lane B (2026-11-19) |
|:--|:--|:--|--:|--:|--:|--:|
| B21 | 0 / 0.1 / 1 | k5-p-p0 | 4.86 / 4.33 / 2.97 | 4.86 / 4.98 / 5.56 | 4.86 / 4.48 / 3.51 | 5.13 / 5.25 / 5.87 |
| B24 | 0 / 0.1 / 1 | k4-p-m1, k5-p-p1, k5-p-p1 | 5.55 / 4.96 / 3.27 | 5.55 / 5.72 / 6.16 | 5.55 / 5.09 / 3.75 | 5.30 / 5.39 / 5.76 |
| B27 | 0 / 0.1 / 1 | k5-p-p0 | 5.69 / 5.03 / 3.44 | 5.69 / 5.86 / 6.65 | 5.69 / 5.21 / 4.05 | 5.96 / 6.13 / 6.96 |

(a) 2.97-5.69, (b) 4.86-6.65, (c) 3.51-5.69. Reading (a) is what the current instrument prints for a matched pair; (b) re-prices rho as lane B did and is the like-for-like comparison with lane B; (c) is a sensitivity, not a
registered reading: the IC arms' own target-walk jump hash (`walk_mix_hashes`, 2.4 per sqrt r at B27, counted behind `counted:walk_bookkeeping`) is the counterpart of rho's `jump_selections`, and `ecbench band` prices the one and not the other, so (a) lowers the
distance at w > 0 through the reference's accounting, not through any change to the IC arm. **A lower distance at w = 0.1 and 1 here is an accounting change, not an improvement**; at w = 0, where nothing is priced, the distance is 4.86-5.69 against lane B's
5.13-5.96, with the S of each IC arm within 2.3% and rho within 4.7% (sampling noise at 432 runs).
The strictest `free=1` arm at N0 is at 0.99-1.00 of the strictest incumbent (1.029 at B24, w = 1, where the strictest incumbent, k5-p-p1, is not an N0 arm); it does not move the distance.

## Predictions (frozen in PROTOCOL.md section 3; not edited)

| id | prediction | outcome |
|:--|:--|:--|
| P1 | 0 failures; every `verify --replay` clean | **held**: 9 x 1872 = 16,848 records, all `verified`; 9 receipts `ok` with 150 replayed runs each, counts identical |
| P2 | ecbench S within 5% of the example S, 8 incumbent arms x 3 curves x 3 w (72 cells) | **held**: 72 / 72; max |q - 1| = 2.32% (band-priced), 2.09% (per-run same formula as lane B) |
| P3 | the same for `k4-pf-p0`, `k5-pf-p0` (18 cells) | **held**: 18 / 18, max 2.32% |
| P4 | distance of the strictest incumbent to this lane's rho-neg in [5.1, 7.0] at all 9 (curve, w) | **falsified**: 2.97-5.69 as printed; the w = 1 values are 2.97 / 3.27 / 3.44 because rho is priced for `jump_selections`. With rho priced as lane B (b) 4.86-6.65 is also outside (B21 w = 0 4.86, w = 0.1 4.98) |
| P5 | this lane's rho-neg S within 5% of lane B's, 9 cells | **falsified as printed** (q 1.04 / 0.95 / 1.04 at w = 0, up to 1.96 / 1.79 / 2.00 at w = 1); **held** with rho priced as lane B (max deviation 4.97%) |
| P6 | strictest at w = 0 is `k5-p-p0` on all curves, and the same arm as lane B at >= 8 of 9 (curve, w) | **falsified (conjunction)**: B24 w = 0 strictest is `k4-p-m1` (S 6.37 against `k5-p-p0` 6.46, a 1.4% near-tie); same arm as lane B in 8 of 9 cells (the second clause alone holds) |
| P7 | `k4-pf-p0/k4-p-p0` at B27, w = 0 in [0.92, 0.96]; `k5-pf-p0/k5-p-p0` = 1.000 at B21; strictest `free=1` N0 arm not below the strictest incumbent by > 2% | **held**: 0.939 [0.935, 0.943]; 1.000; worst 0.990 (B24, w = 0.1) |
| P8 | A/A ratios exactly 1 | **held**: `rho-neg-aa/rho-neg` and `k5-p-p0-aa/k5-p-p0` = 1.000 at every curve and weight (paired intervals [1.000, 1.000]) |

Paired comparison against the incumbent with intervals: T1 above (free=1 over the incumbent, paired by (replicate, target, round), cluster bootstrap over (replicate, target), 4000 resamples) and, per arm, `q_same_formula_ci95` and
`z_same_formula` of ecbench against example in `results.json` (independent cluster bootstraps of the two instruments), e.g. B24 `k5-p-p0` w = 0: q 1.019 [0.991, 1.047], z = 1.34. The figure `figure.svg` shows the q of every incumbent arm with its interval.

## Deviations from the protocol and disclosures

1. Task text asked for 8 targets x 2-3 rounds; PROTOCOL.md (before data) registered 48 targets x 3 replicates x 3 rounds = 432 runs per arm per curve instead, with the reason (one-run CV 0.06-0.21 would make a 5% test of 24 runs a noise test) and the cost (about 0.1 s a run; all 9 sessions took about 6 minutes of measurement wall time, 140 MB of records).
2. `free=1` arms only at N0 (two arms); the N0 + delta `free=1` arms and lane B's strictest-vs-strictest T2 were not re-run (budget choice recorded in PROTOCOL.md).
3. A pre-protocol timing smoke (4 targets x 1 round, B27, scratchpad) was run before the protocol to learn the run rate and to confirm the `free=1` string and the targets; it set no prediction (PROTOCOL.md section 6).
4. Sessions use `--lock ./.lane3.lock --allow-busy --cpus none` because another job runs on the host (ecbench gate G0); the runs are L0 count-only, so contention cannot change a count (A/A is exactly 1). Specs use `order alternate_measured` with 3 rounds, which ecbench warns it cannot balance; counts are deterministic.
5. Pricing definitions: the band mean of an IC arm is `G - C + w (U + n_C)` with the arm's calibration; lane B's S(w) was `total_gae/sqrt r + w U`. The per-run recomputation with lane B's formula differs from the band means by up to 1.1% (`per_run_vs_band_max_rel_diff`), so q is reported both ways (`q` band-priced; `q_same_formula` with intervals); P2 holds under both.
6. The binary is the release `ecbench` at `target/release` at 04:40, copied to `bin/ecbench` (gitignored) for the whole lane; its sha256 is in `BINARY.sha256` (`3cadd212...`; lane B used `77c716dd...`). The source checkout at the time was HEAD e099668ace with unrelated uncommitted edits in `src/` (not mine), so the binary's exact source state is not claimed.
7. The curve slugs are not in `docs/curves/registry.json` (ecbench prints that note); the curves are lane B's registered-by-spec binary curves.
8. Winner's curse: the strictest arm is chosen on the same pooled data for the incumbent and `free=1`; the distance uses the minimum over 8 arms of pooled means, which is optimistic by a fraction of the arm noise (about 1%).

## Reproduce

```
cd research/ic_binary_ksum_ecbench_20261201
python3 make_specs.py                 # specs/B<n>-r<rep>.json (ecbench.spec/v2, curve_policy diagnostic); sha256 in SPECS.sha256
cp ../../target/release/ecbench bin/  # the binary of this lane is BINARY.sha256 (any later build changes `binary_sha256`, not the counts of these arms)
./run_all.sh                          # 9 sessions (about 6 min), then `verify --replay 150 --replay-seed 20261201` and `band` for each (receipts/)
python3 analyze.py                    # results.json (47 KB), figure.svg; needs ../ic_binary_generic_incumbent_20261119/{results.json,raw/}
```

Raw records (gitignored): `sessions/B<n>-r<rep>/records.jsonl` (140 MB in all), `receipts/` (band, verify, run logs). SHA-256 of every session record, session file, receipt, spec and the binary: `RAW.sha256` (74 lines).
Derived (committed): `results.json`, `figure.svg`. Sources read: lane B's `results.json` and its gitignored `raw/B<n>-r<rep>.jsonl` (to compute its per-run standard errors).
