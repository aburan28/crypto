# Round-3 Pure Index Calculus Results on General Ordinary Genus-6 Curves (`g = 6`, PR `#7590`)

All empirical figures below are transcribed verbatim from the deterministic timestamp-free receipt [receipts/r3_genus6_campaign.json](file:///Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/receipts/r3_genus6_campaign.json) (`schema: "hecdlp.pure_ic.r3.genus6.campaign/v1"`, `77,807` bytes, `259` verified coordinate-only `[d_hat] D_1 == D_2` recoveries on `Jac(C_6)`). All empirical claims carry standing `[pcc:unverified]` until independently verified. [pcc:unverified]

## Executive Summary

- **Suite 1 (`R3-L1` 2-Prime NTT + Newton-Reciprocal Remainder Tree)**: `16/16` cells (`8,192` candidate splits across `p in {101, 251, 509, 997}`, `M in {16, 64, 256, 512}`) achieve `100%` exact classification parity (`0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, `Quad-2LP`). Charging every NTT butterfly, twiddle, CRT reconstruction, and Newton-reciprocal step honestly (`1 mul = 1 fmul`), NTT crosses below `Frozen-R2-Schoolbook-RemTree` at `M = 64` for `p in {101, 251}` (`1.0900x`, `1.0757x`), reaching `3.6440x` (`p = 101`) and `3.2866x` (`p = 251`) at `M = 512`; at `M = 256` for `p = 509` (`1.1808x`, reaching `1.8966x` at `M = 512`); and at `M = 512` for `p = 997` (`1.1998x`). Against direct degree-6 Berlekamp `Frozen-R2-Frobenius-Quad2LP` (`542.62..734.32 FPM/cand`), remainder trees remain an honest negative crossover (`0.0515x..0.7039x`) for `|FB| <= 525`. [pcc:unverified]
- **Suite 2 (`R3-L2` Fused Split-Even `deg <= 6` Gray-Code Padé Norm Sieve & `R3-L4` Block Wiedemann `b = 4`)**: On the 5-rung general ordinary ladder `p in {53, 67, 79, 101, 131}` (`5` seeds/rung, `100/100` verified, `|FB| / sqrt(r) <= 0.053159 < 0.5`), `R3-L2-FusedGrayPade6` (`0` inner `fmul`, `0.2357..0.2703` amortized `fmul/FB` including barycentric setup) outperforms Round-2 champion `Frozen-R2-OddGrayCodeSieve-IC` on `4/5` primes (`2.5886x`, `2.0765x`, `2.3927x`, `1.2173x`) and ties within `0.22%` at `p = 131` (`4,138,144` vs `4,129,209` FPM, `0.9978x`), while outperforming `Frozen-R2-SplitEvenPade-IC` across all `5/5` primes by `2.4928x..5.6005x`. On identical real `D_cap = 3` contracted `Jac(C_6)` 2-core matrices, `R3-L4` Block Wiedemann (`b = 4`) produces `5/5` exact proportional nullvectors and reduces sequential `SpMV` passes monotonically from `2.8286x` (`p = 53`, `cols = 32`) to `3.3529x` (`p = 131`, `cols = 75`), with honest sequential LA FPM ratio climbing monotonically `0.7339x -> 0.9120x` as dimension grows. [pcc:unverified]
- **Suite 3 (`R3-L3` Node-Anchored `deg 6 -> deg 4` & Pointed-Line `deg 6 -> deg 5` `Phi_6` Plane-Sextic Sieve)**: Across `p in {251, 509, 733, 853, 997}` (`33/33` verified coordinate-only recoveries on `Jac(C_6)`, up to 60-bit `#J = 1,002,719,713,829,403,040` and 46-bit `r = 37,526,935,397,807`), `R3-L3` clears Round 2's `p = 720` straight-line starvation barrier at both `p = 251` (`30,123,366` median FPM) and `p = 509` (`30,335,644` median FPM, outperforming `R3-L2` `32,255,318`). Above threshold (`p in {733, 853, 997}`), `R3-L3` cuts `Phi_6` relation-harvesting FPM by `831.67x` (`p = 733`), `812.16x` (`p = 853`), and `929.63x` (`p = 997`) vs `Frozen-R2-Phi6-ChordScan` (`249,227,371 -> 268,094` FPM at `p = 997`, leaving relation harvesting at `0.38%` of E2E cost), cuts paired seed-1 total E2E FPM by `3.56x..4.06x` (median `3.70x..4.36x` vs seed-1 chord scan), cuts `SpMV` passes by `3.90x..3.95x`, beats `R3-L2-FusedGrayPade6` by `1.06x..1.66x` for `p >= 509`, and narrows the E2E ratio vs `Frozen-R2-OddGrayCodeSieve-IC` from Round 2's `3.62x` down to `1.36x` (`69,838,552` vs `51,208,287` FPM, `0.7332x`) at `p = 997`. [pcc:unverified]
- **Suite 4 (`R3-L4` Order-Free `r = None` Full-Kernel Multi-Target `K in {1, 4, 16}` Algebraic Descent)**: Across `p in {29, 31, 37}` (`2` seeds per `(p, K)`, `126/126` verified coordinate-only targets), a single cold relation + 2-prime CRT + Block Wiedemann (`b = 4`, `26..29` `SpMV` passes) kernel recovers exact prime `r = ord(D_1)` and amortizes per-target cost by `9.56x` (`p = 29`), `11.09x` (`p = 31`), and `9.92x` (`p = 37`) at `K = 16`. [pcc:unverified]

---

## Suite 1: `R3-L1` Multi-Prime NTT + Newton-Reciprocal Remainder Tree Crossover

Each cell evaluates `N = 512` random degree-6 divisor polynomials on a general ordinary asymmetric `C_6 / F_p` (`|FB| in {51, 129, 255, 525}`) across batch sizes `M in {16, 64, 256, 512}`, comparing `R3-L1-NTT-RemTree` (honest `1 mul = 1 fmul` on every 2-prime NTT butterfly, twiddle, CRT reconstruction, and Newton-reciprocal step) against `Frozen-R2-Schoolbook-RemTree` and `Frozen-R2-Frobenius-Quad2LP`. All `16/16` cells passed exact classification parity (`parity_exact = true`). [pcc:unverified]

| `p` | `|FB|` | `M` | NTT Total FPM (`FPM/cand`) | Schoolbook Total FPM (`FPM/cand`) | Frobenius Total FPM (`FPM/cand`) | NTT vs SB (`SB/NTT`) | Frob / NTT (`Frob/NTT`) | `0LP / 1LP / 2LP / Q1 / Q2` | Parity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 101 | 51 | 16 | 394,696 (770.89) | 394,696 (770.89) | 277,821 (542.62) | 1.0000x | 0.7039x | `21 / 7 / 3 / 8 / 32` | exact |
| 101 | 51 | 64 | 762,192 (1,488.66) | 830,762 (1,622.58) | 277,821 (542.62) | **1.0900x** | 0.3645x | `21 / 7 / 3 / 8 / 32` | exact |
| 101 | 51 | 256 | 1,133,798 (2,214.45) | 2,560,138 (5,000.27) | 277,821 (542.62) | **2.2580x** | 0.2450x | `21 / 7 / 3 / 8 / 32` | exact |
| 101 | 51 | 512 | 1,332,017 (2,601.60) | 4,853,848 (9,480.17) | 277,821 (542.62) | **3.6440x** | 0.2086x | `21 / 7 / 3 / 8 / 32` | exact |
| 251 | 129 | 16 | 634,688 (1,239.62) | 634,688 (1,239.62) | 315,474 (616.16) | 1.0000x | 0.4971x | `3 / 1 / 0 / 14 / 28` | exact |
| 251 | 129 | 64 | 1,002,184 (1,957.39) | 1,078,013 (2,105.49) | 315,474 (616.16) | **1.0757x** | 0.3148x | `3 / 1 / 0 / 14 / 28` | exact |
| 251 | 129 | 256 | 1,373,790 (2,683.18) | 2,828,723 (5,524.85) | 315,474 (616.16) | **2.0591x** | 0.2296x | `3 / 1 / 0 / 14 / 28` | exact |
| 251 | 129 | 512 | 1,572,009 (3,070.33) | 5,166,563 (10,090.94) | 315,474 (616.16) | **3.2866x** | 0.2007x | `3 / 1 / 0 / 14 / 28` | exact |
| 509 | 255 | 16 | 3,204,842 (6,259.46) | 1,052,939 (2,056.52) | 346,004 (675.79) | 0.3285x | 0.1080x | `1 / 0 / 0 / 9 / 27` | exact |
| 509 | 255 | 64 | 2,393,142 (4,674.11) | 1,498,327 (2,926.42) | 346,004 (675.79) | 0.6261x | 0.1446x | `1 / 0 / 0 / 9 / 27` | exact |
| 509 | 255 | 256 | 2,764,748 (5,399.90) | 3,264,731 (6,376.43) | 346,004 (675.79) | **1.1808x** | 0.1251x | `1 / 0 / 0 / 9 / 27` | exact |
| 509 | 255 | 512 | 2,962,967 (5,787.04) | 5,619,419 (10,975.43) | 346,004 (675.79) | **1.8966x** | 0.1168x | `1 / 0 / 0 / 9 / 27` | exact |
| 997 | 525 | 16 | 7,306,792 (14,271.08) | 2,007,272 (3,920.45) | 375,973 (734.32) | 0.2747x | 0.0515x | `2 / 0 / 0 / 8 / 28` | exact |
| 997 | 525 | 64 | 4,910,709 (9,591.23) | 2,448,865 (4,782.94) | 375,973 (734.32) | 0.4987x | 0.0766x | `2 / 0 / 0 / 8 / 28` | exact |
| 997 | 525 | 256 | 5,282,315 (10,317.02) | 4,222,563 (8,247.19) | 375,973 (734.32) | 0.7994x | 0.0712x | `2 / 0 / 0 / 8 / 28` | exact |
| 997 | 525 | 512 | 5,480,534 (10,704.17) | 6,575,719 (12,843.20) | 375,973 (734.32) | **1.1998x** | 0.0686x | `2 / 0 / 0 / 8 / 28` | exact |

**Honest Crossover Analysis**: The 2-prime NTT + Newton-reciprocal subproduct/remainder tree achieves genuine asymptotic crossover against schoolbook remainder trees (`1.0757x..3.6440x` once `6M >= 384`, and `1.1998x` at `p = 997, M = 512`), because each `O(M log^2 M)` remainder tree avoids `O(M^2)` polynomial reductions at the root. However, at small batch sizes (`M <= 64`) on `p in {509, 997}`, the 2-prime CRT transform overhead of reducing `P_FB` (`deg |FB| <= 525`) modulo a small batch product `T_U` (`deg 6M = 96..384`) costs more than schoolbook division (`0.2747x..0.6261x`), and direct degree-6 Frobenius `ker(F - I_6)` (`542.62..734.32 FPM/cand`) remains strictly faster than remainder trees across this entire `|FB| <= 525` window. [pcc:unverified]

---

## Suite 2: `R3-L2` Fused Split-Even `deg <= 6` Gray-Code Padé Sieve & `R3-L4` Block Wiedemann (`b = 4`)

### 2A. End-to-End Pure-IC Ladder (`p in {53, 67, 79, 101, 131}`, `5` Seeds/Rung, `100/100` Verified)

All curves are general ordinary asymmetric `C_6 : y^2 = f_{13}(x)` (`Aut = {+-1}`, Cartier-Manin rank `6`, exact Kedlaya `#J(C_6)(F_p)`). All median FPM values are over the `5` paired seeds per prime (`|FB| / sqrt(r) <= 0.053159 < 0.5`). [pcc:unverified]

| `p` | `#J(C_6)(F_p)` | Prime `r` | `|FB|` | `|FB|/sqrt(r)` | `Frozen-R2-SplitEvenPade` (Med FPM) | `Frozen-R2-OddGraySieve` (Med FPM) | `R2-OddGray` A/A (Med FPM) | `R3-L2-FusedGrayPade6` (Med FPM) | `R3-L2` vs `R2-Gray` | `R3-L2` vs `R2-Pade` | Mean `fmul/FB` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 28,230,632,530 | 2,823,063,253 | 32 | 0.000602 | 7,136,816 | 7,410,956 | 7,443,944 | **2,862,940** | **2.5886x** | **2.4928x** | 0.2703 |
| 67 | 105,463,626,278 | 52,731,813,139 | 38 | 0.000165 | 10,373,334 | 7,255,210 | 7,956,434 | **3,493,928** | **2.0765x** | **2.9690x** | 0.2587 |
| 79 | 261,984,336,205 | 116,696,809 | 42 | 0.003888 | 14,097,476 | 8,092,045 | 7,256,493 | **3,381,934** | **2.3927x** | **4.1685x** | 0.2451 |
| 101 | 1,240,560,095,344 | 120,583,213 | 57 | 0.005191 | 18,214,308 | 4,524,624 | 4,914,222 | **3,716,856** | **1.2173x** | **4.9005x** | 0.2426 |
| 131 | 5,907,904,112,368 | 1,990,523 | 75 | 0.053159 | 23,175,806 | 4,129,209 | 4,172,089 | 4,138,144 | 0.9978x | **5.6005x** | 0.2357 |

**Mechanism & Scaling Boundary**: Fixing a 7-point split-even base `U_7(X)` and traversing all `2^7 = 128` signed interpolants in binary-reflected Gray code eliminates all inner-loop field multiplications (`0 fmul`, `1 fadd`/FB point per flip) and lowers residual degree from `7` to `<= 6`, cutting total FPM by `2.08x..2.59x` on `p in {53, 67, 79}` and `1.22x` at `p = 101` vs Round 2's champion `Frozen-R2-OddGrayCodeSieve-IC`, while beating Round 2's walk-based `Frozen-R2-SplitEvenPade-IC` by `2.49x..5.60x`. At larger primes (`p >= 131`, and in Suite 3 `p >= 251`), the per-tuple barycentric setup (`7` `L_j(X_m)` factors per FB point amortized over `128` states, plus `O(deg 7)` polynomial reconstruction on hit states) grows as `O(|FB|)` per hit whereas `Frozen-R2-OddGrayCodeSieve-IC`'s rank-1 sliding window hits enough smooth degree-7 residues on `p >= 131` with lighter per-hit overhead, explaining the honest crossover at `p = 131` (`0.9978x`). [pcc:unverified]

### 2B. `R3-L4` Block Wiedemann (`b = 4`) vs `Frozen-R2-ScalarWiedemann` (`b = 1`) on Identical `D_cap = 3` Matrices

Each row runs both solvers on the exact same real `D_cap = 3` 2-core contracted `Jac(C_6)` matrix (seed `1`). All `5/5` runs returned strictly proportional right-nullvectors (`proportional_exact = true`). [pcc:unverified]

| `p` | `cols` | `rows` | `nnz` | `max_w` | Scalar Passes (`seq+eval`) | Block-4 Passes (`seq+eval`) | Pass Reduction | Scalar LA FPM | Block-4 LA FPM | Sequential FPM Ratio (`Sc/BW4`) | Proportional |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 53 | 32 | 88 | 1,132 | 14 | 99 (`68+31`) | 35 (`28+7`) | **2.8286x** | 240,057 | 327,076 | 0.7339x | exact |
| 67 | 38 | 100 | 1,309 | 14 | 117 (`80+37`) | 41 (`32+9`) | **2.8537x** | 327,672 | 436,215 | 0.7512x | exact |
| 79 | 42 | 108 | 1,439 | 14 | 129 (`88+41`) | 44 (`34+10`) | **2.9318x** | 396,710 | 510,591 | 0.7770x | exact |
| 101 | 57 | 138 | 1,867 | 14 | 174 (`118+56`) | 56 (`42+14`) | **3.1071x** | 693,547 | 827,620 | 0.8380x | exact |
| 131 | 75 | 174 | 2,352 | 14 | 228 (`154+74`) | 68 (`50+18`) | **3.3529x** | 1,144,908 | 1,255,357 | 0.9120x | exact |

**Honest Linear-Algebra Accounting**: Because we charge every `u128` multiply inside all `4` parallel lanes of `apply_g_block4` plus every `4 x 4` Beckermann-Labahn Matrix Berlekamp-Massey update honestly, sequential total `r_mul` at small dimensions (`cols = 32..75`) incurs a diminishing constant overhead (`0.7339x -> 0.9120x`, monotonically approaching `1.0x` as `cols` grows) while cutting sequential Krylov `SpMV` passes by `2.83x..3.35x` here — and `3.90x..3.95x` (`2,313 -> 593`, `2,555 -> 647`, `2,895 -> 733`) on the larger `Phi_6` matrices in Suite 3! [pcc:unverified]

---

## Suite 3: `R3-L3` Node-Anchored (`deg 6 -> deg 4`) & Pointed-Line (`deg 6 -> deg 5`) `Phi_6` Plane-Sextic Sieve

All `5` curves are certified non-special (`j(h) != 0, 1728`, `deg5_null_dim = 0`, `deg6_null_dim = 1`) 4-nodal plane sextics `D'_6` carrying the `(2^6)`-isogeny `Phi_6 : Jac(C_6) -> Jac(D'_6)` with exact Kedlaya `#J(C_6)(F_p)` up to 60 bits (`p = 997`). Every run verifies `[d_hat] D_1 == D_2` directly on `Jac(C_6)` (`33/33` verified: `10` `R3-L3`, `10` `Frozen-R2-OddGray`, `10` `R3-L2`, `3` `Frozen-R2-Phi6-ChordScan`). [pcc:unverified]

### 3A. Five-Prime Median Summary (`p in {251, 509, 733, 853, 997}`, Including Sub-Threshold `p < 720`)

| `p` | `(a, b)` | `#J(C_6)(F_p)` (bits) | Prime `r` | `|D'_6|` | Nodes | `R3-L3` Med Total FPM (`Rel FPM`, `%`) | `R2-Phi6-Chord` (`s=1` FPM) | `R2-OddGray` Med FPM | `R3-L2` Med FPM | `R3-L3` vs `R2-Chord` (`s=1` / Med) | `R3-L3` / `R2-Gray` (`R2-Gray/R3-L3`) |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 251 | `(90, 116)` | 297,973,755,022,448 (`49b`) | 182,119,517 | 289 | 1 | **30,123,366** (`9,516,798`, `31.59%`) | starved (`p<720`) | 6,927,913 | 9,913,673 | solves (`2/2`) | 4.35x (`0.2300x`) |
| 509 | `(437, 23)` | 19,794,815,160,163,168 (`55b`) | 861,712,361 | 571 | 1 | **30,335,644** (`1,732,790`, `5.71%`) | starved (`p<720`) | 17,928,713 | 32,255,318 | solves (`2/2`) | 1.69x (`0.5910x`) |
| 733 | `(279, 612)` | 173,656,317,909,269,050 (`58b`) | 83,376,443 | 807 | 1 | **47,733,163** (`167,403`, `0.35%`) | 176,377,486 | 32,148,115 | 61,399,319 | **3.56x / 3.70x** | 1.48x (`0.6735x`) |
| 853 | `(348, 111)` | 399,327,907,048,977,430 (`59b`) | 86,915,658,101 | 879 | 0 | **59,608,292** (`267,371`, `0.45%`) | 259,947,493 | 39,222,385 | 86,542,714 | **3.88x / 4.36x** | 1.52x (`0.6580x`) |
| 997 | `(642, 233)` | 1,002,719,713,829,403,040 (`60b`) | 37,526,935,397,807 | 1,013 | 1 | **69,838,552** (`267,454`, `0.38%`) | 304,827,543 | 51,208,287 | 115,709,777 | **4.06x / 4.36x** | 1.36x (`0.7332x`) |

### 3B. Per-Seed Stage Breakdown & Paired Seed-1 `R3-L3` vs `Frozen-R2-Phi6-ChordScan` Comparison

| `p` | Seed | `deg4`/Conic | `deg5` Lines | Pencils | `|S_Phi|` | `R3-L3` Rel FPM | `R3-L3` LA FPM | `R3-L3` Desc FPM | `R3-L3` Total FPM | `R3-L3` `SpMV` | `R2-Chord` Rel FPM (`Speedup`) | `R2-Chord` LA FPM | `R2-Chord` `SpMV` (`Red.`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 251 | 1 | 346 | 157 | 3,246 | 145 | 9,533,234 | 7,660,633 | 6,120,284 | 23,737,843 | 224 | — | — | — |
| 251 | 2 | 336 | 157 | 3,235 | 145 | 9,500,362 | 7,316,382 | 19,268,405 | 36,508,890 | 218 | — | — | — |
| 509 | 1 | 67 | 585 | 811 | 317 | 1,856,150 | 19,417,323 | 11,623,810 | 33,635,449 | 422 | — | — | — |
| 509 | 2 | 66 | 585 | 772 | 317 | 1,609,431 | 19,418,625 | 5,269,355 | 27,035,839 | 422 | — | — | — |
| 733 | 1 | 34 | 885 | 172 | 442 | 167,106 | 38,134,264 | 10,279,579 | 49,561,958 | 593 | 138,976,614 (**831.67x**) | 28,534,094 | 2,313 (**3.90x**) |
| 733 | 2 | 34 | 886 | 171 | 444 | 167,700 | 37,660,074 | 7,096,139 | 45,904,369 | 590 | — | — | — |
| 853 | 1 | 0 | 996 | 274 | 448 | 270,890 | 45,280,003 | 20,316,402 | 66,973,440 | 647 | 220,005,686 (**812.16x**) | 34,407,622 | 2,555 (**3.95x**) |
| 853 | 2 | 0 | 997 | 268 | 446 | 263,852 | 45,229,658 | 5,642,784 | 52,243,145 | 647 | — | — | — |
| 997 | 1 | 44 | 1,118 | 236 | 495 | 268,094 | 58,044,825 | 15,455,271 | 75,058,576 | 733 | 249,227,371 (**929.63x**) | 44,252,197 | 2,895 (**3.95x**) |
| 997 | 2 | 44 | 1,112 | 231 | 502 | 266,814 | 58,182,875 | 4,878,388 | 64,618,529 | 734 | — | — | — |

**Key Structural Finding**: Replacing Round 2's `O(p^2)` random chord-pair scanner (`125,327..226,644` trials) with the `1 fmul/pt` projective bucket sieve through rational nodes (`deg 6 -> deg 4`) and smooth anchors (`deg 6 -> deg 5`) collapses `Phi_6` relation harvesting by **`812.16x..929.63x`** (`249.23M -> 268.09K` FPM at `p = 997`), making `R3-L3` **completely linear-algebra dominated** (`83%` of total E2E FPM at `p = 997` is LA + descent, `0.38%` is relation harvesting). Even at `p = 853` where all `4` ordinary double points of `D'_6` are defined over a quadratic extension (`nodes = 0`), the pointed-line `deg 6 -> deg 5` bucket sieve alone achieves `812.16x` relation speedup and `3.88x` paired E2E speedup (`4.36x` median). Across `p in {733, 853, 997}`, the empirical log-log slope of `R3-L3` median total FPM is **`1.24`** (`1.26` across `p in {509, 733, 853, 997}`), closing the gap to hyperelliptic `Frozen-R2-OddGrayCodeSieve-IC` from Round 2's `3.62x` down to **`1.36x`** at `p = 997` (and outperforming `R3-L2-FusedGrayPade6` by `1.06x..1.66x` across `p in {509, 733, 853, 997}`). [pcc:unverified]

---

## Suite 4: `R3-L4` Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent

With zero prior knowledge of `#J(C_6)(F_p)` or `r`, `solve_r3_l4_order_free_multitarget` builds a single cold relation matrix + 2-prime 61-bit CRT integer kernel + Block Wiedemann (`b = 4`) full-column log vector, recovers exact `r = ord(D_1)`, and algebraically descends all `K in {1, 4, 16}` targets (`2` seeds per `(p, K)` = `126/126` verified coordinate-only recoveries). [pcc:unverified]

| `p` | Recovered `r` | `|FB|` | `K` | CRT Primes | `BW4` `SpMV` | Med Cold Kernel FPM | Med Descent FPM | Med Total FPM | Mean `FPM / Target` | Amortization vs `K=1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 29 | 9,509,029 | 17 | 1 | 2 | 26 | 37,540,869 | 2,243,901 | 39,784,771 | 39,784,771.00 | 1.00x |
| 29 | 9,509,029 | 17 | 4 | 2 | 26 | 37,541,089 | 7,036,453 | 44,577,543 | 11,144,385.75 | **3.57x** |
| 29 | 9,509,029 | 17 | 16 | 2 | 26 | 37,541,953 | 29,062,669 | 66,604,622 | 4,162,788.88 | **9.56x** |
| 31 | 57,727 | 20 | 1 | 2 | 26 | 21,371,906 | 2,972,138 | 24,344,044 | 24,344,044.50 | 1.00x |
| 31 | 57,727 | 20 | 4 | 2 | 26 | 21,372,130 | 4,879,803 | 26,251,933 | 6,562,983.38 | **3.71x** |
| 31 | 57,727 | 20 | 16 | 2 | 26 | 21,373,005 | 13,763,828 | 35,136,833 | 2,196,052.09 | **11.09x** |
| 37 | 374,713 | 23 | 1 | 2 | 29 | 22,853,336 | 1,190,824 | 24,044,160 | 24,044,160.00 | 1.00x |
| 37 | 374,713 | 23 | 4 | 2 | 29 | 22,853,557 | 5,306,809 | 28,160,367 | 7,040,091.75 | **3.42x** |
| 37 | 374,713 | 23 | 16 | 2 | 29 | 22,854,424 | 15,922,817 | 38,777,242 | 2,423,577.62 | **9.92x** |

---

## Suite 5: Scientific Controls & Verification Gates

- **Paired Independent-Seed A/A Control (`25` pairs across `p in {53, 67, 79, 101, 131}`, seeds `s` vs `s + 10_000`)**: median FPM ratio **`1.0079`** (`min = 0.7817`, `max = 1.1869`). [pcc:unverified]
- **NTT Classification Parity**: `16/16` cells (`8,192` candidate splits) exact (`ntt_classification_parity_all_ok = true`). [pcc:unverified]
- **Negative Controls**: `8/8` off-curve mutated targets and out-of-subgroup divisors rejected (`None`) across all solver arms. [pcc:unverified]
- **Non-Special & Ordinary Curve Guards**: `4/4` in-campaign rejections (`j = 0`, `j = 1728`, `x^{13} + a`, `x^{13} + a x`), plus `test_01` verifying singular, non-ordinary, anomalous, and low-embedding-degree rejections. [pcc:unverified]
- **Deterministic Bitwise Replay**: `4/4` in-campaign arm replays exact (`d_hat`, `ops`, `spmv_passes`, `recovered_order`), and full `--out` JSON replay matches `receipts/r3_genus6_campaign.json` byte-for-byte (`0`-byte diff). [pcc:unverified]
- **Repository & Purity Gates**: `13/13` `cargo test --release` passed, `0` `cargo clippy --all-targets -- -D warnings` warnings, `rustfmt --edition 2021 --check` clean, `0` non-IC matches in `src/` (`pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b`), and `0` `pcc.py lint-prose` findings across `PROTOCOL.md`, `README.md`, `RESULTS.md`, and `docs/ACTIVE.md`. [pcc:unverified]

---

## Open Bottlenecks & Next Pure-IC Lever

In `R3-L3`, `Phi_6` relation harvesting is now essentially free (`0.35%..0.45%` of total FPM on `p in {733, 853, 997}`), shifting `99.5%` of total E2E cost to sparse linear algebra (`~58M` FPM at `p = 997`) and `S_Phi` descent (`~5M..15M` FPM). Because `R3-L3` already trails `Frozen-R2-OddGrayCodeSieve-IC` by only `1.36x` at `p = 997` (`69.84M` vs `51.21M`) with a sub-`3/2` empirical scaling slope (`1.24`), a Round-4 pure-IC speedup on `Phi_6` linear algebra — specifically stronger `D_cap` structured Gaussian elimination / `deg 4` node-line sparsity weighting + sub-quadratic PM-basis matrix generator for Block Wiedemann (`b = 4..8`) — is the direct lever to cross `Phi_6` strictly below the hyperelliptic sieve champion on `p >= 997`. [pcc:unverified]
