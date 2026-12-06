# Exponent of the best plane-quartic arm, q = 2^12 ... 2^18 (lead R13-A, frozen protocol, 2026-11-22)

Every figure `[pcc:unverified]`. Synthetic random smooth plane quartics over `F_q`, `#Pic^0 = h*r`, `h <= 2` (instance
selection only). Shared 4-vCPU container, not an isolated host: no row reaches the leaderboard (pre-gate). Measurement with
an existing binary; no code is written or changed.

## 1. Brief adopted

Source: `research/hecdlp_campaign_20261121/R13_PROPOSALS.md`, R13-A. Claim (adopted): the arm
`Q_diem_2lp+alg+sge(8,3)` (`genus_ladder run --quartic --quartic-alg --qc 3.0`) has total-cost exponent in q <= 1.15, 95%
upper bound < 1.22; top-octave local la_mul exponent <= 1.20; falsified by point exponent >= 1.25 with lower bound > 1.15, or
top-octave la_mul local exponent >= 1.25. Theory: Diem plane quartic Otilde(q); generic negation rho on genus 3 is q^1.5.
Deviations from the proposal, with reasons, all before data:

1. **Grid.** Proposal q in {8209 ... 262147}, 3 curves x 2 seeds. Kept, plus q = 4099 (cheap; links to C3's rows). The
   binary offers no way to skip `Q_diem_full` (full factor base, dense-size LA, `la_mul` about 4x per doubling of q: measured
   20.8 s at 16411 and 85 s at 32771 for one run, expected about 90 min per run at 262147). That arm, not the experiment's
   arm, sets the budget; it is run and reported as a reference arm. Feasibility timings (single run each, one thread,
   data not used in the analysis): instance search 73 s at q = 16411 (14 candidate seeds), 33 s at 32771 (3 seeds);
   whole run 100 s and 132 s. Quartic rho costs 69 microseconds per step (23.7 s for 342k steps at q = 4099).
2. **Rho: measured up to q = 131101 (rho cap 5e9, no skips expected), expected above (262147).** Measured rho at 262147
   would add about 5000 s per run, about 8 h of CPU, which the budget does not allow. The expected-rho reference
   (stated before data): per run, `0.886227*sqrt(r)` steps (the instance's own r) times the pooled mean counted cost per
   step of the measured rho rows with q >= 16411 (`c_step`, FPM per step, counted `cantor_mul + 10 cantor_inv` as in C3),
   and likewise wall time per step for the wall reference. The model is validated on the measured rows (measured steps over
   `0.886*sqrt(r)`, measured cost over model cost, per q) and the rows beyond 131101 are labelled **expected**.
   L10 (`g2plus_leads_20261116/README.md`): the lab's quartic rho is priced 1.73x too high. Primary ratios use the lab's
   price as in C3 and R13-A (arm/rho); the **L10-corrected** ratio (rho/1.73, the cheaper rho) is reported beside it and
   is the one that counts against the arm's distance claim.
3. **LA pricing.** `quartic_ladder.rs` imports `wiedemann` from `chained_transfer::ic_control` (line 49, call at line 1522
   and 1534): the quartic arm uses the ORIGINAL solver, not R8's faster `genus_ladder::wiedemann` (R8 RESULTS, Limits:
   "`quartic_ic` ... still use `ic_control::wiedemann`; they gain only the `mulmod`/`addm` change"). `la_mul` counts are
   the same unit in both. The cost is priced at kappa = 3 (the brief's, R8's in-situ kappa 2.66-2.96 for the FAST solver,
   which this arm does not call) and at kappa = 9 (C3's FPM_mid, continuity). Neither is the old solver's in-situ kappa
   (R8: 16-18 before its change). The wall time of the arm contains the old solver, so the wall exponent is the honest
   reading of the arm as built; the kappa = 3 count exponent is the arm with R8's solver, not measured. Both are reported;
   which phase dominates is reported under both kappas.

## 2. Instrument

Binary copied from `target/release` after BUILD_DONE5 (HEAD `b2af353322acfa25b5f22dc9b50260b6ade178e8`, `dirty_src: []`,
exit 0) to `.../scratchpad/r13a/`; SHA-256 in `binary.sha256` (equal to the build marker's:
`genus_ladder 99e57775...`, `genus_ladder_analyze 943d7f65...`). Only the copies are used.

## 3. Runs (`run.sh`, frozen)

- P1: `--primes 4099,8209,16411,32771,65537,131101 --curves 3 --seeds 2 --max-h 2 --qc 3.0 --quartic --quartic-alg
  --rho-cap 5e9 --threads 3 --arms Z --genera 2`.
- P2: `--primes 262147 ... --threads 4 --rho-cap 1` (rho skipped, expected reference).
- P3 (clean wall): after P1 and P2 finish, `--primes 4099,8209,16411,32771,65537 --curves 3 --seeds 1 --threads 1 --rho-cap 1`,
  nothing else running; also a determinism check (counts must equal P1's).
- `--arms Z --genera 2`: the genus-2 hyperelliptic block is only an instance search (unknown arm letter: no hyperelliptic
  run); the quartic block is the experiment. Curves: the first 3 seeds (1, 2, ...) whose quartic has `h <= 2`
  (`make_instance`), deterministic. 3 curves x 2 seeds per q, 6 runs per q, all five arms per run:
  `Q_diem_full`, `Q_diem_2lp`, `Q_diem_2lp+alg`, `Q_diem_2lp+alg+sge(8,3)` (the arm), `Q_rho_neg`.
- P1 and P2 run concurrently (P2's single-threaded instance search takes about two hours); up to 7 worker threads may
  share 4 vCPUs at times. **Counts are unaffected; the wall times of P1/P2 are contended** (also in C3, `--threads 4`),
  hence P3.
- Resume: results are written line by line; if a process dies the finished lines stay, the unfinished cells are reported
  as missing. Fallback if P2 does not finish within the time budget (about 8 h wall): the grid is 4099 ... 131101 (32x), and
  the proposal's grid is then reported as not completed.

## 4. Predictions (R13-A's, adopted; written before data)

| id | prediction | falsified if |
|---|---|---|
| Q1 | all runs certify (`certified` and `ok`, every arm, every q); at q = 4099 and 8209 the quartic rows reproduce C3's counts (`quartic_diem_alg_20261121/quartic_alg.jsonl`) on every counted field where instances coincide | any run not certified; any count differing on an identical instance |
| Q2 | total-cost exponent of the arm (`pic_mul + 10 pic_inv + rel_mul + 3 la_mul`, q = 8209 ... 262147) <= 1.15, with the upper end of its bootstrap interval below the lower end of rho's; the wall exponent within 0.05 of the count exponent | point >= 1.25 with lower bound > 1.15 (R13-A); or the upper bound >= 1.22; or no separation from rho (then no exponent claim) |
| Q3 | arm/rho falls with q (slope of ln ratio on ln q < 0, interval below 0), and is <= 0.004 at 262147 (expected rho) | slope interval contains 0 or ratio at 262147 > 0.004 |
| Q4 | relation-phase and LA exponents reported separately; which dominates at the largest q is reported (no prediction on which); top-octave local la_mul exponent <= 1.20; merged-core row weight exponent <= 0.20 | local la_mul exponent >= 1.25 (falsifies R13-A) |

R13-A's remaining sentences ("local la_mul exponents fall from octave to octave", "wall within 0.05") are reported as
observations with intervals. Failures are reported as failures. An exponent claim is made only if Q2's separation holds under
BOTH intervals defined below.

## 5. Analysis (`analyze.py`, frozen)

- Per-q means over the 6 (instance, seed) runs. Cost of the arm: `cantor_mul + 10 cantor_inv + rel_mul + kappa*la_mul`,
  kappa = 3 (primary) and 9; `la_mul` already includes SGE's. Rho: `cantor_mul + 10 cantor_inv`.
- Exponents: least-squares slope of `ln(mean over runs)` on `ln q`. Windows: **main** q = 8209 ... 262147 (6 values, 32x),
  **all** 4099 ... 262147, **top3** 65537 ... 262147; local exponents between consecutive q.
- Intervals, percentile 95%, B = 2000, seed 20261122: **run level** (runs resampled within each q, as in C3) and
  **curve level** (curves resampled within each q with all their runs, the conservative one, 3 curves per q so it has few
  distinct draws). Separation (Q2) = arm's upper end below rho's lower end under both.
- Rho exponent and ratios use, per run, the measured rho cost where run and the expected cost otherwise (rho's exponent over
  `main` therefore mixes the two; exponents over measured q only, 4099 ... 131101, are also reported).
- Ratio = ratio of per-q means with the same intervals (resampling both numerator and denominator by the same keys).
- Matched-rho GAE band of AGENTS.md 5a is NOT re-derived (single-method scaling study with FPM counts, as C3); no
  cross-method ranking beyond the FPM reading is made, and the rows are pre-gate.

## 6. Limits (stated before data)

Six runs and three curves per q; synthetic random quartics with `h <= 2`; one shared host; the quartic arm uses the original
Wiedemann; the expected-rho reference at 262147 is a model; the uncounted hash lookups of C3 deviation 5 persist; the
Pic-step price (`cantor_mul + 10 cantor_inv` counted Pic operations) is the lab's.
