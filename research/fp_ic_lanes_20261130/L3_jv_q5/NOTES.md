# L3: Joux-Vitse (n-1) index calculus on E(F_{q^5}) vs matched rho, ladder q = 11..1021

2026-11-30, lane L3. All numbers [pcc:unverified]. Follow-up 2 of `research/m61_p25_ic_20261129/REPORT.md` section 6.
Figure: `fig_cost_vs_Q.svg` / `.png`. Raw: `data/` (IC cells), `data_rho/` (rho pass), `results.json` (fits, tables).
Code: `code/` (standalone crate; vendored copy of `src/cryptanalysis/{joux_vitse,f4_fp,...}.rs` at repo HEAD 9b7d450468, bit-op accounting stubbed), `run_ladder.sh`, `run_rho.sh`, `analyse.py`.

## Method (reuse first)
The lab already has the n=5 pipeline (`research/joux_vitse_n1_20261015/`, `src/cryptanalysis/joux_vitse.rs`: symmetrised S5, Weil restriction, F4 consistency test, factor base = x in F_q, MITM oracle). That only supports toy orders (brute-force point count). New here: BSGS point count in the Hasse interval (checked against brute force at q=11,31,41), random curves with j not in F_q and prime ell with cofactor <= 64, a ladder q = 11..1021 (q = 1 mod 5, 16 primes, 26 cells, seeds 1..4, rng = seed ^ (q<<20) ^ 0x13051130, curve params in `data/*.jsonl`), and a distinguished-point negation-map rho.
Per cell: (1) 8 F4 trials on random targets aP+bQ (cost C_trial, each cross-checked vs MITM: 208 trials, all agree, relations re-add); (2) q <= 101: complete DLP (16 cells, 15 verified = planted k recovered; q=11 seed 4 had 0 decompositions in 7.2e5 attempts, a weak factor base, recorded as censored, not replaced); (3) rho on the same group: 32 targets (16 for q >= 521), 1313 runs, all verified.
**Accounting caveat (important).** The relation search uses the MITM oracle as stand-in for F4 (identical decomposition sets on all 208 F4 trials plus 45 F4 runs on oracle-found positives, all agree, 0 failures); every attempt is charged the measured mean F4 cost of that curve (C_trial = 0.98..1.1e10 F_p mults, flat in q, slope 0.005). So IC "measured" = attempts (real, counted) x C_trial (real, measured) + target generation + final linear solve (mod-ell mults, ~1e-9 of total). A full F4-only DLP at 1e10 mults/attempt costs hours even at q=11 and was not run. Complete verified DLPs exist only for q <= 101; q = 131..1021 are cost-calibrated: attempts = kappa (m+1) #E / (16 C(m,4)) with kappa = 0.99 (n=15 DLPs, sd of log 0.28), using each curve's measured m = |factor base|, #E and C_trial. Wall times are contended (load 5-10 on 4 vCPUs, 1 thread); the numbers used are F_p multiplications (lab counter: 29/product in F_{q^5}). Peak RSS 379 MB (no cell near 3 GB). Setup (symmetrised S5 ~1.9e9) excluded from IC online and rho setup excluded from rho.
Rho: R=32 r-adding walk on canonical (+-y) points, fruitless-cycle escape by doubling, DP with ~sqrt(ell)/32 spacing. Measured ops / sqrt(pi ell/4): 0.95-1.4 for q >= 31 (1.5-1.9 at q=11). First-pass Brent-based rho was 1.5-2.5x worse with restarts; discarded and replaced (kept only as fallback fields in `data/`). c_add = 185-189 mults.

## Results (cost in F_p multiplications; IC model = calibrated, IC meas = complete DLP, geometric mean)
| q | log2 Q | C_trial | rho | IC meas | IC calibrated | IC/rho | band (rho walk priced 0..1 GAE) |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 11 | 17.3 | 9.8e9 | 2.0e4 | 2.6e13 | 5.4e13 | 2.6e9 | 1.3e9-2.6e9 |
| 31 | 24.8 | 1.0e10 | 5.1e5 | 1.3e14 | 1.3e14 | 2.6e8 | 1.3e8-2.6e8 |
| 41 | 26.8 | 1.0e10 | 5.5e5 | 3.5e14 | 4.7e14 | 8.6e8 | 4.3e8-8.6e8 |
| 61 | 29.7 | 1.1e10 | 1.7e6 | 9.3e14 | 9.1e14 | 5.5e8 | 2.7e8-5.5e8 |
| 71 | 30.8 | 1.1e10 | 2.1e6 | 5.1e14 | 4.8e14 | 2.3e8 | 1.1e8-2.3e8 |
| 101 | 33.3 | 1.1e10 | 9.9e6 | 1.3e15 | 1.5e15 | 1.5e8 | 7.4e7-1.5e8 |
| 131 | 35.2 | 1.0e10 | 2.4e7 | | 2.1e15 | 8.9e7 | 4.5e7-8.9e7 |
| 151 | 36.2 | 1.1e10 | 2.3e7 | | 3.8e15 | 1.6e8 | 8.1e7-1.6e8 |
| 211 | 38.6 | 1.1e10 | 7.1e7 | | 5.6e15 | 8.0e7 | 4.0e7-8.0e7 |
| 251 | 39.9 | 1.1e10 | 3.2e7 | | 9.1e15 | 2.9e8 | 1.4e8-2.9e8 |
| 311 | 41.4 | 1.1e10 | 2.9e8 | | 1.5e16 | 5.0e7 | 2.5e7-5.0e7 |
| 401 | 43.2 | 1.1e10 | 9.2e7 | | 2.1e16 | 2.3e8 | 1.1e8-2.3e8 |
| 521 | 45.1 | 1.1e10 | 5.9e8 | | 4.4e16 | 7.4e7 | 3.7e7-7.4e7 |
| 641 | 46.6 | 1.1e10 | 4.4e8 | | 6.0e16 | 1.4e8 | 6.8e7-1.4e8 |
| 761 | 47.9 | 1.1e10 | 7.8e8 | | 7.9e16 | 1.0e8 | 5.1e7-1.0e8 |
| 1021 | 50.0 | 1.1e10 | 5.7e9 | | 1.5e17 | 2.6e7 | 1.3e7-2.6e7 |
(One cell per q above 101 and 2-4 below; scatter across cells comes from random |factor base| m and cofactor, so single-cell ratios jump by 2-5x.) The band prices rho's unpriced walk work (hash, sign, compare) at 1 GAE per step (AGENTS 5a); IC's own unpriced symbolic F4 work is left at 0, which flatters IC, so rho stays ahead at every weight.

## Fits (OLS on log2, 26 cells, 95% t-intervals; Q = q^5)
- IC total cost: slope **0.370 [0.338, 0.401]** (per-q means, n=16: 0.367 [0.340, 0.395]; complete-DLP cells only, n=15: 0.362 [0.271, 0.453]). Consistent with the predicted 2/5 (cost ~ 12 kappa q^2 C_trial); attempts alone 0.364, C_trial slope 0.005.
- Rho (negation map): slope **0.520 [0.480, 0.559]** against Q; against the actual subgroup order ell it is 0.487 [0.478, 0.495] (sqrt, plus the small-q DP overhead). Consistent with 1/2. Scatter against Q comes from the cofactor.
- IC/rho ratio: slope -0.150 [-0.196, -0.104] per log2 Q, i.e. IC gains ~0.13-0.15 bits per bit of Q.

## Crossover and distance remaining
- Distance remaining: IC costs **2.6e7-2.6e9 times** matched rho over q = 11..1021 (1.3e7-2.6e9 across the 0-1 GAE band); 2.6e7 (about 2^24.6) at q = 1021, Q = 2^50. No q in the ladder is a crossover; IC does not beat rho at any runnable size.
- Closed form with measured constants (IC = 12 kappa q^2 C_trial vs rho = (sqrt(pi)/2) q^2.5 c_add x1.11): **q* = 2^58.7 [2^58.2, 2^59.1] (kappa interval only), log2 Q* ~ 293**. It agrees with the earlier report (2^58.2, Vitse's 2^60).
- Crossing of the two free-fit lines: log2 Q = 220 (bootstrap over cells 95%: 177-295). This is extrapolation over 170 bits from 33 bits of data and is dominated by finite-size slope bias (the free IC slope 0.37 < 0.4); the closed form is the better estimate. T0 (below rho) is not reached at any measured size; T1 (smaller exponent) holds only as the asymptotic 0.4 < 0.5, measured here as 0.37 vs 0.52 with disjoint intervals, but at constants 1e7-1e9 behind.
- Class: reproduction/refinement of the 2026-10-15 measurement (more rungs to q = 1021, BSGS-counted curves, DP rho); no new improvement. Engine note: the current vendored F4 gives C_trial 1.0e10 for full F4 on today's engine; trace replay costs 1.55e10 at q=11 (worse than full F4 here, 1.0e10; one-off check), so replay is off.

## Limits
Complete DLPs only to q=101 (<= 2^33 group), IC beyond is calibrated; MITM stands in for F4 inside the search; one curve per q above 101; contended wall not reported as a result; no validation-gate artefacts (not a leaderboard row). Session log / commit left to the main session.

## Reproduce
`cargo build --release` in `code/` (CARGO_TARGET_DIR=/tmp/L3), `sh run_ladder.sh` (cells with q >= 131 and the interrupted first launch used identical commands; q=131,151 run as non-DLP cells), `sh run_rho.sh`, `python3 -I analyse.py`.
