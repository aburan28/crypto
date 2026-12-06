# Exponent of the best plane-quartic arm, q = 4099 ... 131101 (R13-A) — results

Every figure `[pcc:unverified]`. Shared 4-vCPU container, synthetic random smooth plane quartics (`h <= 2`), pre-gate (no leaderboard row).
Protocol [`PROTOCOL.md`](PROTOCOL.md) and [`AMENDMENT1.md`](AMENDMENT1.md) (`frozen.sha256`); data `p1.jsonl.gz`, `p3_clean.jsonl`
(`data.sha256`, hashes of the decompressed files); `analysis.json` (from `analyze.py`), [`tables.md`](tables.md) and
`fig_quartic_exponent.svg` (from `render.py`), post-hoc `posthoc.md`; `binary.sha256` (`genus_ladder 99e57775...`, HEAD b2af3533, `dirty_src: []`).

![fig](fig_quartic_exponent.svg)

## What was measured, and what was not

- **Grid: q = 4099, 8209, 16411, 32771, 65537, 131101 (32x). q = 262147 was NOT measured** (the R13-A claim names it): its instance search
  ran 3 h 11 min for 1 of 3 curves (about 120 s per candidate seed) and was stopped; the binary cannot skip `Q_diem_full`
  (about 90 min per run there). Fallback of PROTOCOL section 3. Window "all" (4099..131101) is primary; "main" (8209..131101) spans 15.97x.
- 131101 has **5 runs** (3 curves; curve 177 seed 2 lost to a host reset) and measured rho on 2 of them; the other 3 use the expected-rho
  model (AMENDMENT1). 4099..65537 have 3 curves x 2 seeds, all rho measured. 172 run rows; **all certified, 0 decomposition fallbacks**.
- The quartic arm calls the ORIGINAL `ic_control::wiedemann`, not R8's fast solver. Costs are priced at kappa = 3 (primary; R8's in-situ kappa
  of the fast solver, which this arm does not run) and kappa = 9 (C3 continuity). Wall time contains the old solver.

## Per-q table (means over runs; arm = `Q_diem_2lp+alg+sge(8,3)`)

| q | runs | pic | rel_mul | la_mul | total k=3 | wall s (contended) | rho FPM (measured/expected runs) | arm/rho k=3 [run 95%] | with rho/1.73 (L10) |
|--:|--:|--:|--:|--:|--:|--:|--:|---|---|
| 4099 | 6 | 3.17e6 | 2.63e6 | 4.04e5 | 7.01e6 | 0.06 | 1.82e9 (6/0) | 3.85e-3 [2.91e-3, 5.71e-3] | 6.66e-3 [5.04e-3, 9.89e-3] |
| 8209 | 6 | 7.49e6 | 6.39e6 | 2.15e6 | 2.03e7 | 0.28 | 4.72e9 (6/0) | 4.31e-3 [2.31e-3, 7.64e-3] | 7.45e-3 [3.99e-3, 1.32e-2] |
| 16411 | 6 | 6.54e6 | 1.26e7 | 2.95e6 | 2.80e7 | 0.44 | 1.09e10 (6/0) | 2.58e-3 [2.11e-3, 3.10e-3] | 4.46e-3 [3.66e-3, 5.37e-3] |
| 32771 | 6 | 9.28e6 | 2.33e7 | 5.55e6 | 4.92e7 | 0.93 | 4.30e10 (6/0) | 1.15e-3 [6.69e-4, 1.96e-3] | 1.98e-3 [1.16e-3, 3.40e-3] |
| 65537 | 6 | 1.18e7 | 5.65e7 | 1.11e7 | 1.02e8 | 1.91 | 1.51e11 (6/0) | 6.74e-4 [4.32e-4, 1.53e-3] | 1.17e-3 [7.48e-4, 2.64e-3] |
| 131101 | 5 | 4.19e7 | 1.26e8 | 6.23e7 | 3.55e8 | 9.66 | 3.26e11 (2/3) | 1.09e-3 [7.04e-4, 1.77e-3] | 1.88e-3 [1.22e-3, 3.07e-3] |

Distance to rho (not a gate): the arm costs 0.0007 to 0.004 of negation rho in FPM over the grid (0.002 to 0.007 with the L10-corrected rho),
the ratio at 131101 resting on 3 of 5 expected-rho runs. The matched-rho GAE band of AGENTS.md 5a was not re-derived; no ranking claim beyond FPM.
Measured rho wall: 71,787 ns/step; the rho model check (T6 in `tables.md`) has measured/model cost 0.79 to 1.15 at 8209..65537 and 0.67 at 131101 (2 runs).

## Exponents (slope of ln mean on ln q; run-level 95%, curve-level in brackets)

| quantity | all 4099..131101 | main 8209..131101 |
|---|---|---|
| arm total, k=3 | **1.032 [0.930, 1.132]** ([0.951, 1.126]) | 1.012 [0.863, 1.175] ([0.865, 1.192]) |
| arm total, k=9 | 1.122 [0.999, 1.243] | 1.080 [0.896, 1.263] |
| negation rho (measured + expected per run) | 1.555 [1.383, 1.705] ([1.354, 1.685]) | 1.603 [1.361, 1.790] ([1.364, 1.783]) |
| arm / rho slope | -0.523 [-0.677, -0.351] ([-0.693, -0.306]) | -0.591 [-0.822, -0.339] |
| Pic steps | 0.603 [0.451, 0.750] | 0.582 [0.372, 0.801] |
| relation phase | 1.093 [1.078, 1.110] | 1.078 [1.055, 1.103] |
| of which point enumeration | 1.122 [1.121, 1.122] | 1.107 [1.106, 1.107] |
| LA (la_mul) | 1.268 [1.116, 1.421] | 1.164 [0.924, 1.415] |
| merged-core row weight (nnz/rows) | 0.213 [0.208, 0.217] | 0.203 [0.193, 0.212] |
| arm wall, contended | 1.309 [1.169, 1.435] | 1.237 [1.042, 1.445] |
| arm wall, clean rerun (one thread, 4099..65537) | 1.085 [0.864, 1.348] | |
| scan arm `Q_diem_2lp`, k=3 | 1.495 [1.354, 1.633] | 1.522 [1.333, 1.726] |
| `Q_diem_full`, k=3 | 2.000 [1.996, 2.004] | |

Top-octave local exponent (65537 -> 131101), the only top octave measured: total 1.80 [1.24, 2.32]; la_mul **2.48 [1.47, 3.37]**; relation phase
1.16 [1.11, 1.22]; wall 2.34 [1.50, 3.08]. Local la_mul exponents by octave: 2.41, 0.45, 0.92, 1.01, 2.48 (not falling; T4).
Share of the arm's cost at 131101 (k=3): Pic 0.12, relations 0.36 (enumeration 0.80 of that), LA 0.53; at 65537 LA 0.33 and relations 0.56.

## Scorecard (frozen predictions; failures as failures)

| id | verdict | evidence |
|---|---|---|
| Q1 | **holds** | 172/172 rows certified and `ok`, 0 fallbacks; at 4099 and 8209 the 48 rows of 4 arms (6 instances) are identical to C3's on every counted field |
| Q2 count exponent <= 1.15, upper < 1.22 | **holds on the measured grid** | 1.032 [0.930, 1.132], upper 1.132 (curve-level 1.126); main 1.012, upper 1.175 / 1.192 (below 1.22). Not tested at 262147 |
| Q2 separation from rho | **holds** | arm upper 1.132 (curve 1.126) < rho lower 1.383 (curve 1.354); same for main (1.175/1.192 < 1.361/1.364). Rho's exponent mixes measured (to 65537) and expected (3 runs at 131101) |
| Q2 wall within 0.05 of count | **falsified** | contended wall 1.309 vs 1.032 (0.28 above); clean wall 1.085 [0.864, 1.348] over 4099..65537 against count exponent 0.900 [0.799, 1.010] on the same window (0.18 above, intervals overlap). The wall contains the original Wiedemann |
| Q3 ratio falls with q | **holds** (slope -0.52 [-0.68, -0.35]); non-monotone (rises 65537 -> 131101: 6.7e-4 -> 1.1e-3) | threshold "<= 0.004 at 262147" not evaluable; at 131101 it is 1.09e-3 (1.88e-3 with L10) |
| Q4 top-octave la_mul local exponent <= 1.20 | **falsified**; R13-A's falsification clause (>= 1.25) is met | 2.48 [1.47, 3.37] for 65537 -> 131101 (see diagnosis); not the proposal's octave (131101 -> 262147), which was not measured |
| Q4 merged-core weight exponent <= 0.20 | **marginally falsified on all (0.213 [0.208, 0.217]); consistent on main (0.203 [0.193, 0.212])** | |
| Q4 which phase dominates | LA at 131101 (0.53 at k=3), relations at 65537 (0.56) | at k=9 LA is larger still |

R13-A's two falsification clauses: point exponent >= 1.25 with lower bound > 1.15: **not met** (1.03, lower 0.93). Top-octave la_mul local exponent
>= 1.25: **met** at 65537 -> 131101. So by the frozen criterion the R13-A claim is falsified in its la_mul part and supported in its total-exponent part; an
exponent claim in the sense "arm is q^1.0x and separates from rho's q^1.55" is made for the window 4099..131101 only, and `[pcc:unverified]`.

## Diagnosis of the LA jump (post-hoc, `posthoc.md`; an observation, not a frozen test)

`la_mul` is the sum over Wiedemann attempts, and the number of attempts of the original solver varies from 1 to 19 per run: attempts sorted by q
are 4099 [1,1,1,1,2,2], 65537 [1,2,2,3,3,5], 131101 [3,4,7,8,19]. The cost per attempt grows as q^0.93 [0.90, 0.96] (core rows q^0.50, row weight q^0.21),
while the mean attempts grow as q^0.35 [0.18, 0.51] (mean 1.3 at 4099, 2.7 at 65537, 8.2 at 131101; the 131101 mean contains one run with 19). Replacing `la_mul` by
`la_mul / attempts` (one attempt) gives a total exponent 0.916 [0.862, 0.973]. The cause of the failed attempts was not investigated (assumption: the solver's random projection
fails more often when r has small factors or at larger core sizes; unverified), so the retry count is an effect of this instrument at these sizes, and
five runs at 131101 cannot say whether it keeps rising. The arm's cost is not made smaller by an assumption: the primary figures include every attempt.

## Deviations and limits

1. q = 262147 not measured (grid change, AMENDMENT1); the claim over 2^18 is untested. 131101 has 5 runs, rho measured on 2 (3 expected).
2. P1 and P2 ran concurrently (P2 until it was stopped at 18:11, then P1 alone with 3 worker threads): wall times of P1 are contended; P3 is the clean wall check, over 4099..65537 only
   (3 runs per q; its counts equal P1's on 15/15 pairs, a determinism check).
3. The binary runs `Q_diem_full` (full factor base) and the scan arm on every instance; they were the cost driver and are reference arms only.
4. Original Wiedemann (not R8's), kappa = 3 is an assumption of price, not a measurement of this arm; the L10 rho correction (1.73) is a prior finding, not re-measured.
5. 3 curves per q: the curve-level interval has few distinct draws. Six runs per q (5 at 131101). One shared host. Synthetic `h <= 2` quartics only.
6. Not done (scope: only this directory): session log, conductor/ACTIVE.md, resume checkpoint, benchmark record, leaderboard (pre-gate).
7. Instance search at large q is not charged to any arm; it cost 88 s, 121 s, 363 s, 237 s, 2689 s and about 3 h at 4099, 8209, 16411, 32771, 65537, 131101 respectively (single threads, partly concurrent).
Note: gunzip p1.jsonl.gz and analysis.json.gz before rerunning analyze.py / render.py / posthoc.py (hashes in data.sha256 are of the decompressed files).
