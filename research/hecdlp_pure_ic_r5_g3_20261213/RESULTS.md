# Round-5 Pure Index Calculus Genus-3 Results (`hecdlp_pure_ic_r5_g3_20261213`)

All numbers below are transcribed verbatim from `receipts/r5_genus3_campaign.json` (`28,118` bytes, `0`-byte bitwise `--out` replay diff, `17.05s` runtime, `12/12` `cargo test --release` in `0.62s`, `0` clippy warnings, `0` non-IC grep hits, `0` walk group ops) [pcc:unverified].

## 1. Disjoint Solve Accounting (`solve_accounting`)

| Category | Count | Details |
| :--- | ---: | :--- |
| `disjoint_known_order_solves` | `136` | `108` hyperelliptic (`6 arms x 6 rungs x 3 trials`) + `28` live `Jac(Q_4)` (`8` Frozen-R4 + `10` R5-L2a + `10` R5-L2b) |
| `disjoint_order_free_solves` | `318` | `3` rungs (`p in {127, 257, 521}`) x `2` trials x `(1 + 4 + 16 + 32 = 53)` targets |
| `disjoint_control_solves` | `8` | `6` paired independent-seed A/A (`3` instances) + `2` deterministic replay checks |
| **`total_disjoint_dlp_solves`** | **`462`** | **`462/462` coordinate-only `[d_hat] D_1 == D_2` verified on `Jac(C_3)` / `CompactQuarticJac3` (`100%`)** [pcc:unverified] |
| `non_dlp_benchmark_runs` | `4` | `3` negative-control rejections + `1` curve-eligibility suite (`11/11` rejected) |

## 2. Breakthrough #1 & #2: `CompactQuarticJac3` & 6-Rung Live Non-Hyperelliptic `Jac(Q_4)(F_p)` Ladder

Direct head-to-head on identical certified ordinary (`p`-rank 3, `Aut(Q_4) = {id}`, `3 x 3` Hasse–Witt `det(W) != 0`) smooth plane quartics `Q_4 / F_p` against Frozen Round-4 `QuarticJacobian3` (`p <= 521`), extended live to `p = 1031` and `p = 2053` (`28/28` live verified solves) [pcc:unverified]:

| `p` | Trials | Mean `log2 r` | `|B|` | `|B|/sqrt(r)` | R4 Verify FPM | R5-L2a Verify FPM | **Verify Speedup** | R4 Total FPM | R5-L2a Pre-Verify FPM | R5-L2a Total FPM | **Total Speedup** | R5-L2b Total FPM | R5-L2b Conic 2-Hit Rels | Matched Hyp `R5-L3a` Total FPM |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `73` | `2` | `12.882` | `23.00` | `0.27057` | `3,652,691.50` | `340,222.50` | **`10.736x`** | `3,714,700.50` | `90,005.50` | `430,228.00` | **`8.634x`** | `673,418.50` | `54.50` | `—` |
| `127` | `2` | `13.117` | `30.00` | `0.32551` | `3,686,999.50` | `358,462.00` | **`10.286x`** | `3,789,517.50` | `159,720.50` | `518,182.50` | **`7.313x`** | `807,030.00` | `82.00` | `36,275.33` |
| `257` | `2` | `22.575` | `42.00` | `0.01694` | `6,706,163.00` | `546,210.00` | **`12.278x`** | `6,901,574.50` | `321,100.00` | `867,310.00` | **`7.957x`** | `1,312,745.50` | `187.00` | `49,456.67` |
| `521` | `2` | `19.734` | `60.00` | `0.06995` | `5,217,991.00` | `497,739.00` | **`10.483x`** | `5,592,163.50` | `577,782.00` | `1,075,521.00` | **`5.199x`** | `1,625,696.50` | `200.50` | `100,116.33` |
| `1031` | `1` | `21.144` | `84.00` | `0.05518` | `—` | `526,710.00` | `—` | `—` | `1,141,967.00` | `1,668,677.00` | `—` | `2,281,151.00` | `213.00` | `202,421.33` |
| `2053` | `1` | `16.922` | `118.00` | `0.33487` | `—` | `411,199.00` | `—` | `—` | `2,320,219.00` | `2,731,418.00` | `—` | `3,800,382.00` | `307.00` | `397,486.33` |

### Stage Breakdown & Asymptotic Log-Log Slopes (`p = 73..2053`)

- `R5-L2a` (`PointedLine-CompactJac3`) stage FPM at `p = 2053`: `setup = 59,632.00`, `rel = 583,717.00`, `la = 623,250.00`, `descent = 1,053,620.00`, `verify = 411,199.00` (`pre_verify = 2,320,219.00`, `total = 2,731,418.00`) [pcc:unverified].
- **6-rung OLS scaling exponents on `Jac(Q_4)(F_p)` (`p = 73..2053`)**:
  - `R5-L2a` **pre-verify pure-IC slope**: **`beta_pre_verify = 0.9600`** (`R^2 = 0.99916`) [pcc:unverified]
  - `R5-L2a` relation slope: **`beta_rel = 0.8729`** (`R^2 = 0.99644`) [pcc:unverified]
  - `R5-L2a` total slope (including `O(log p)` `CompactQuarticJac3` verify): **`beta_total = 0.5485`** (`R^2 = 0.98782`) [pcc:unverified]
  - `R5-L2b` (`Conic2Hit-SlopeBucket`) total slope: **`beta_total = 0.5068`** (`R^2 = 0.98635`), with `r5b_rel_fpm = 269,686.00 .. 1,651,695.00` across `p = 73..2053`. Honest ablation finding: although `R5-L2b` certifies `54.50..307.00` exact 8-point conic relations via zero-Frobenius `quad_pellet_jacobi` and verifies `10/10` live DLPs, its degree-8 conic-quartic resultant costs `2.83x..9.10x` more relation FPM than pointed-line `deg 4 -> deg 3` (`R5-L2a`), leaving `R5-L2b` `1.37x..1.57x` costlier end-to-end than `R5-L2a` [pcc:unverified].
- **Non-Hyperelliptic `Jac(Q_4)` vs Hyperelliptic `Jac(C_3)` (`R5-L3a`)**: Both achieve virtually identical sub-linear empirical scaling (`beta_pre_verify(Q_4) = 0.9600` vs `beta_total(H_3) = 0.9584`), with `CompactQuarticJac3` shrinking Round 4's `56.62x..156.91x` end-to-end `Q_4 / H_3` gap down to `14.28x` at `p = 127`, `10.74x` at `p = 521`, `8.24x` at `p = 1031`, and **`6.87x`** (`5.84x` pre-verify) at `p = 2053` [pcc:unverified].

## 3. Breakthrough #3: Sign-Split Zero-Mul CSR Adaptive `b = 4 / b = 8` Block Wiedemann (`p = 127..4099`)

6 arms x 6 rungs (`p in {127, 257, 521, 1031, 2053, 4099}`) x 3 general ordinary hyperelliptic curves (`108/108` live verified solves, `|B| / sqrt(r) in [0.00366, 0.11147] < 0.50`, up to `mean log2 r = 32.214`) [pcc:unverified]:

### Head-to-Head at `p = 4099` (`|B| = 257`, `mean log2 r = 32.214`, `|B|/sqrt(r) = 0.00366`)

| Arm | `SGE` Cols | `BW` Width | Seq Passes | Zero-Mul Frac | Mod Reds (Delayed / Naive) | LA FPM | Total FPM | `fpm_add015` | `fpm_inv30` | `beta_total` (`R^2`) | `beta_la` (`R^2`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Frozen-R4-L3b-OddGray-MarkowitzSGE-Scalar` | `258 -> 190.67` | `1.00` | `762.67` | `0.0000` | `—` | `1,066,663.67` | `1,243,461.00` | `2,067,007.90` | `1,260,747.67` | `1.1448` (`0.99144`) | `1.4406` (`0.98695`) |
| `Frozen-R4-L4a-OddGray-SGE-BW-b8` | `258 -> 190.67` | `8.00` | `75.00` | `0.0000` | `83,356.00 / 3,898,407.33` | `1,793,127.67` | `1,969,925.00` | `2,749,220.95` | `1,988,071.67` | `1.2452` (`0.98982`) | `1.4945` (`0.99045`) |
| `Frozen-R4-L3a-BiGraySplitEven-GTTD` | `257.67` | `1.00` | `515.33` | `0.0000` | `—` | `1,224,779.33` | `1,468,734.67` | `2,576,003.22` | `1,554,648.00` | `1.0410` (`0.99323`) | `1.2211` (`0.99643`) |
| **`R5-L3a-OddGray-SignSplitCSR-BW-b4`** | `258 -> 190.67` | **`4.00`** | **`146.00`** | **`0.9276`** | **`84,543.33 / 3,999,356.67`** | **`774,916.00`** | **`951,713.33`** | **`1,727,747.98`** | **`969,353.33`** | **`0.9584`** (`0.98529`) | **`1.1268`** (`0.98500`) |
| `R5-L3b-OddGray-SignSplitCSR-BW-b8` | `258 -> 190.67` | `8.00` | `75.00` | `0.9276` | `83,356.00 / 3,943,217.33` | `1,343,945.67` | `1,520,743.00` | `2,373,829.85` | `1,538,889.67` | `1.1209` (`0.97989`) | `1.3245` (`0.97740`) |
| `R5-L3c-BiGraySplitEven-SignSplitCSR-BW-b8` | `258 -> 197.67` | `8.00` | `78.00` | `0.9318` | `89,699.33 / 4,181,223.67` | `1,421,364.67` | `1,665,320.00` | `2,572,988.25` | `1,754,986.67` | `1.1531` (`0.99040`) | `1.4401` (`0.99267`) |

### Full 6-Rung Total FPM Progression (`R5-L3a` vs Frozen Round-4 Baselines)

| `p` | `Frozen-R4-L3b` (Scalar) | `Frozen-R4-L4a` (`b = 8`) | `Frozen-R4-L3a` (SplitEven) | **`R5-L3a` (`SignSplit b = 4`)** | `R5-L3b` (`SignSplit b = 8`) | `R5-L3a` Speedup vs R4-Scalar | `R5-L3a` Speedup vs R4-BW-b8 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `127` | `28,111.67` | `31,346.00` | `41,172.67` | `36,275.33` | `36,275.33` | `0.775x` | `0.864x` |
| `257` | `42,119.33` | `50,243.33` | `66,961.33` | `49,456.67` | `49,456.67` | `0.852x` | `1.016x` |
| `521` | `108,845.33` | `121,363.33` | `145,723.33` | **`100,116.33`** | `100,116.33` | **`1.087x`** | **`1.212x`** |
| `1031` | `276,669.00` | `387,325.00` | `276,629.00` | **`202,421.33`** | `298,009.33` | **`1.367x`** | **`1.913x`** |
| `2053` | `593,036.67` | `824,608.00` | `641,957.33` | **`397,486.33`** | `597,808.00` | **`1.492x`** | **`2.075x`** |
| `4099` | `1,243,461.00` | `1,969,925.00` | `1,468,734.67` | **`951,713.33`** | `1,520,743.00` | **`1.307x`** | **`2.070x`** |

- **`R5-L3a` wins `#1` across every sensitivity model at `p = 4099`**: `951,713.33` primary FPM (`1.307x` below `R4-L3b` Scalar), `1,727,747.98` `fpm_add015` (`1.196x` below `2,067,007.90`), and `969,353.33` `fpm_inv30` (`1.301x` below `1,260,747.67`) [pcc:unverified].

## 4. Order-Free (`r = None`) Unimodular `Z`-SGE Multi-Target Amortization (`K = 1, 4, 16, 32`)

`318/318` targets verified with `24/24` exact order recoveries (`2` trials per `(p, K)` cell) [pcc:unverified]:

| `p` | `Z`-SGE Cols (Drop %) | Mean CRT Primes | `K = 1` FPM/target | `K = 4` FPM/target (`Amort`) | `K = 16` FPM/target (`Amort`) | `K = 32` FPM/target (`Amort`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `127` | `21.00 -> 15.50` (`26.19%`) | `2.00` | `176,321.00` | `58,940.12` (`2.992x`) | `16,551.25` (`10.653x`) | `12,002.58` (`14.690x`) |
| `257` | `33.00 -> 20.50` (`37.88%`) | `2.50` | `227,889.00` | `69,204.38` (`3.293x`) | `22,524.12` (`10.118x`) | `16,374.03` (`13.918x`) |
| `521` | `52.00 -> 40.00` (`23.08%`) | `8.00` | `1,150,895.50` | `274,791.62` (`4.188x`) | `81,871.16` (`14.057x`) | **`45,647.48` (`25.213x`)** |

## 5. Controls & Prior-Art Citations

- **Curve-eligibility rejections**: `11/11` invalid/special curves programmatically rejected (`curve_eligibility_rejections_passed = 11`) [pcc:unverified].
- **Independent-seed paired A/A control**: `3` paired instances, `aa_independent_seed_mean_ratio = 0.992048` (`aa_independent_seed_rel_diff = 0.007952`) [pcc:unverified].
- **Negative controls & deterministic replay**: `negative_controls_all_rejected = true`, `deterministic_replay_exact = true` (`0`-byte diff on independent `--out` replay) [pcc:unverified].
- **KB & Lab Receipts**: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`; `PR #6925`, `PR #7417`, `PR #7587`, `PR #8102`.
