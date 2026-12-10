# Round-3 Genus-5 (`g = 5`) Pure Index Calculus Results

All measurements below are extracted verbatim from the deterministic, timestamp-free JSON receipt [`receipts/r3_genus5_campaign.json`](receipts/r3_genus5_campaign.json) (`44,277` bytes, bitwise replay verified). Every coordinate-only HECDLP arm enforces `assert_ordinary_nonspecial_curve`, uses zero secret access, and checks `[d_hat] D_1 == D_2` directly on $\operatorname{Jac}(C_5)(\mathbb{F}_p)$ (`310` verified coordinate-only recoveries across Suites 1, 3, 4, 5, and 6; `4,240/4,240` exact remainder-tree parity checks; `10/10` negative/special-curve rejections). Prior art cited: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round 1 (`PR #6927`, `crypto#7208..#7314`, `workspace#472`), and Round 2 (`PR #7419`, `crypto#7436..#7443`, `workspace#481`). [pcc:unverified]

---

## Suite 1: Strictly Ordinary Non-Special Curve Ladder (`p in {73, 131, 257, 509, 733}`, 5 seeds/arm)

All five curves are Kedlaya-certified ordinary non-special genus-5 curves ($\operatorname{Aut}(C_5) = \{\pm 1\}$, Cartier-Manin rank `5`, $|\mathcal{B}|/\sqrt{r} \le 0.006521 \ll 0.5$):

| `p` | `#J(C_5)(F_p)` | Prime `r` (`bits`) | `|B|` | Arm | Verified | Mean Total FPM | Median Total FPM | Mean Rel FPM | Mean LA FPM | Seq SpMV | `t=0` Deg-`<=5` Rels |
| ---: | ---: | ---: | ---: | :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 73 | `1,920,334,192` | `17,145,841` (25b) | 27 | `Frozen-R2-SplitEvenPade-IC` | 5/5 | 2,898,646.2 | 2,756,869 | 1,526,190.8 | 110,900.0 | 107.0 | 0.0 |
| 73 | `1,920,334,192` | `17,145,841` (25b) | 27 | `Frozen-R2-GrayCodeSieve-IC` | 5/5 | 2,308,378.0 | 2,397,112 | 246,093.0 | 106,189.0 | 107.0 | 0.0 |
| 73 | `1,920,334,192` | `17,145,841` (25b) | 27 | **`R3-L2-FusedEvenGray-IC`** | 5/5 | **2,116,491.0** | **2,102,778** | 351,514.2 | 154,488.0 | 109.4 | 7.8 |
| 73 | `1,920,334,192` | `17,145,841` (25b) | 27 | `R3-L4-BlockWiedemann4-IC` | 5/5 | 2,189,233.6 | 2,175,714 | 351,514.2 | 227,230.6 | **37.0** | 7.8 |
| 73 | `1,920,334,192` | `17,145,841` (25b) | 27 | `R3-L1-NTT-RemTree-IC` | 5/5 | 12,466,307.6 | 12,196,675 | 10,538,359.4 | 204,469.2 | 36.2 | 0.0 |
| 131 | `38,323,552,618` | `1,473,982,793` (31b) | 53 | `Frozen-R2-SplitEvenPade-IC` | 5/5 | 2,069,845.0 | 1,997,249 | 542,737.8 | 457,099.8 | 200.0 | 0.0 |
| 131 | `38,323,552,618` | `1,473,982,793` (31b) | 53 | **`Frozen-R2-GrayCodeSieve-IC`** | 5/5 | **1,798,498.6** | **1,726,537** | **87,976.8** | 456,660.0 | 200.0 | 0.0 |
| 131 | `38,323,552,618` | `1,473,982,793` (31b) | 53 | `R3-L2-FusedEvenGray-IC` | 5/5 | 1,963,896.2 | 1,935,416 | 99,564.8 | 472,906.0 | 200.6 | 6.2 |
| 131 | `38,323,552,618` | `1,473,982,793` (31b) | 53 | `R3-L4-BlockWiedemann4-IC` | 5/5 | 2,083,420.4 | 2,053,593 | 99,564.8 | 592,430.2 | **60.2** | 6.2 |
| 131 | `38,323,552,618` | `1,473,982,793` (31b) | 52 | `R3-L1-NTT-RemTree-IC` | 5/5 | 15,352,096.4 | 14,966,849 | 13,444,274.6 | 569,797.8 | 57.8 | 0.0 |
| 257 | `1,105,886,027,397` | `368,628,675,799` (39b) | 103 | `Frozen-R2-SplitEvenPade-IC` | 5/5 | 3,551,500.4 | 3,466,039 | 725,020.2 | 1,458,700.4 | 378.2 | 0.0 |
| 257 | `1,105,886,027,397` | `368,628,675,799` (39b) | 103 | **`Frozen-R2-GrayCodeSieve-IC`** | 5/5 | **3,124,326.8** | 3,052,840 | **101,182.6** | 1,449,740.6 | 377.0 | 0.0 |
| 257 | `1,105,886,027,397` | `368,628,675,799` (39b) | 103 | `R3-L2-FusedEvenGray-IC` | 5/5 | 3,220,665.0 | **2,986,483** | 149,983.0 | 1,480,816.8 | 376.4 | 4.4 |
| 257 | `1,105,886,027,397` | `368,628,675,799` (39b) | 103 | `R3-L4-BlockWiedemann4-IC` | 5/5 | 3,430,720.0 | 3,209,157 | 149,983.0 | 1,690,871.8 | **104.0** | 4.4 |
| 257 | `1,105,886,027,397` | `368,628,675,799` (39b) | 100 | `R3-L1-NTT-RemTree-IC` | 5/5 | 50,627,530.8 | 49,770,738 | 47,568,482.2 | 1,613,976.6 | 100.6 | 0.0 |
| 509 | `33,980,351,003,832` | `3,621,094,523` (32b) | 207 | `Frozen-R2-SplitEvenPade-IC` | 5/5 | 7,825,637.8 | 7,540,819 | 1,071,955.2 | 5,318,044.0 | 748.4 | 0.0 |
| 509 | `33,980,351,003,832` | `3,621,094,523` (32b) | 207 | `Frozen-R2-GrayCodeSieve-IC` | 5/5 | 6,938,770.6 | 7,032,554 | **176,250.4** | 5,256,933.2 | 744.2 | 0.0 |
| 509 | `33,980,351,003,832` | `3,621,094,523` (32b) | 207 | **`R3-L2-FusedEvenGray-IC`** | 5/5 | **6,840,070.4** | **6,893,235** | 241,872.2 | 5,271,170.6 | 738.8 | 3.8 |
| 509 | `33,980,351,003,832` | `3,621,094,523` (32b) | 207 | `R3-L4-BlockWiedemann4-IC` | 5/5 | 7,265,839.0 | 7,303,842 | 241,872.2 | 5,696,939.2 | **194.6** | 3.8 |
| 733 | `224,478,415,911,528` | `107,508,819,881` (37b) | 318 | `Frozen-R2-SplitEvenPade-IC` | 5/5 | 14,610,224.0 | 14,600,492 | 1,223,344.2 | 11,938,639.0 | 1,133.6 | 0.0 |
| 733 | `224,478,415,911,528` | `107,508,819,881` (37b) | 318 | `Frozen-R2-GrayCodeSieve-IC` | 5/5 | 13,775,817.8 | 13,744,664 | **195,949.2** | 12,105,983.6 | 1,146.8 | 0.0 |
| 733 | `224,478,415,911,528` | `107,508,819,881` (37b) | 318 | **`R3-L2-FusedEvenGray-IC`** | 5/5 | **13,602,965.4** | **13,572,459** | 298,128.4 | **11,780,740.0** | 1,115.0 | 2.6 |
| 733 | `224,478,415,911,528` | `107,508,819,881` (37b) | 318 | `R3-L4-BlockWiedemann4-IC` | 5/5 | 14,278,832.2 | 14,278,511 | 298,128.4 | 12,456,606.8 | **289.0** | 2.6 |

- **Empirical log-log scaling (`p in {73..733}`):** `Frozen-R2-SplitEvenPade-IC` $\beta_{\mathrm{tot}} = 0.7511$ ($R^2 = 0.8016$), `Frozen-R2-GrayCodeSieve-IC` $\beta_{\mathrm{tot}} = 0.8095$ ($R^2 = 0.8334$), `R3-L2-FusedEvenGray-IC` $\beta_{\mathrm{tot}} = 0.8171$ ($R^2 = 0.8772$), `R3-L4-BlockWiedemann4-IC` $\beta_{\mathrm{tot}} = 0.8227$ ($R^2 = 0.8865$). [pcc:unverified]
- **Lead R3-L2 assessment:** `R3-L2-FusedEvenGray-IC` slashes relation FPM `4.10x..5.45x` below `Frozen-R2-SplitEvenPade-IC` across all 5 primes (`298,128.4` vs `1,223,344.2` at `p = 733`) while harvesting `2.6..7.8` exact `t == 0` degree-`<= 5` Padé relations per solve, and achieves the lowest mean total FPM at `p = 73`, `p = 509`, and `p = 733` (`13,602,965.4` vs `13,775,817.8` for `Frozen-R2-GrayCodeSieve-IC`) and lowest median total FPM at `p = 73, 257, 509, 733`. Honestly, `Frozen-R2-GrayCodeSieve-IC` retains lower raw relation FPM (`195,949.2` vs `298,128.4` at `p = 733`) because its 1-parameter linear sweep amortizes one batch inversion across 256 steps versus 16 sign states for 4-point sign flipping, while `R3-L2-FusedEvenGray-IC` edges ahead in total FPM on the larger rungs due to slightly smaller contracted 2-core LA (`371.0` vs `381.6` core cols at `p = 733`). [pcc:unverified]

---

## Suite 2: Lead R3-L1 Multi-Prime NTT + Newton-Reciprocal Crossover (`4,240/4,240` exact parity)

### Part A: Direct Polynomial Multiply & Newton `div_rem` Crossover (`p = 1277`, honest auxiliary-prime `fmul` charging)

| Degree `D` | Mul Schoolbook | Mul Karatsuba | Mul 2-Prime NTT | NTT vs SB | NTT vs KA | `div_rem` SB | `div_rem` KA | `div_rem` NTT | `div_rem` NTT vs SB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 1,089 | 834 | 3,350 | 0.33x | 0.25x | 272 | 272 | 272 | 1.00x |
| 64 | 4,225 | 2,436 | 7,446 | 0.57x | 0.33x | 1,056 | 3,586 | 8,874 | 0.12x |
| 128 | 16,641 | 7,176 | 16,406 | **1.01x** | 0.44x | 4,160 | 10,758 | 26,002 | 0.16x |
| 256 | 66,049 | 21,215 | 35,862 | **1.84x** | 0.59x | 16,512 | 31,916 | 67,510 | 0.24x |
| 512 | 263,169 | 63,199 | 77,846 | **3.38x** | 0.81x | 65,792 | 95,230 | 158,170 | 0.42x |
| 1024 | 1,049,600 | 188,590 | **167,958** | **6.25x** | **1.12x** | 262,144 | 283,644 | 354,814 | 0.74x |
| 2048 | 4,186,115 | 563,068 | **360,470** | **11.61x** | **1.56x** | 1,043,462 | 846,555 | **778,786** | **1.34x** |

### Part B: Remainder-Tree Batch Smoothness Grid (`M = 512` highlighted; all `20` `(p, M)` cells `100%` parity)

| `p` | `|B|` | `M` | `P_B` Setup (SB / KA / NTT) | Schoolbook FPM/cand | Karatsuba FPM/cand | 2-Prime NTT FPM/cand | SingleGCD FPM/cand | NTT vs SB | NTT vs KA |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 257 | 106 | 256 | 6,286 / 5,211 / 9,262 | 3,774.1 | 2,176.7 | 2,959.4 | 285.6 | **1.28x** | 0.74x |
| 257 | 106 | 512 | 6,286 / 5,211 / 9,262 | 6,941.9 | 2,746.1 | 3,289.2 | 285.6 | **2.11x** | 0.83x |
| 509 | 213 | 512 | 24,415 / 16,820 / 30,974 | 7,540.5 | 3,837.5 | 5,760.8 | 550.8 | **1.31x** | 0.67x |
| 733 | 297 | 512 | 46,823 / 29,416 / 67,768 | 7,959.0 | 4,702.6 | 7,957.9 | 542.5 | **1.00x** | 0.59x |
| 1009 | 430 | 512 | 95,616 / 50,985 / 92,684 | 8,644.0 | 5,458.1 | 8,658.0 | 545.8 | 1.00x | 0.63x |
| 1277 | 565 | 512 | 165,183 / 82,636 / 173,959 | 9,328.0 | 6,197.0 | 9,622.5 | 623.0 | 0.97x | 0.64x |

- **Lead R3-L1 honest crossover finding:** Under full auxiliary-prime `fmul` accounting (`P_1 = 998,244,353`, `P_2 = 1,004,535,809`, CRT), 2-prime NTT crosses Schoolbook multiplication at `deg = 128` (`1.01x`), crosses Karatsuba multiplication at `deg = 1024` (`1.12x`, `1.56x` at `deg = 2048`), and crosses both Schoolbook (`1.34x`) and Karatsuba (`1.09x`) Newton `div_rem` at `deg = 2048`. Inside the genus-5 remainder tree at `|B| <= 565` and `M <= 512`, internal node degrees stay below the `deg = 2048` `div_rem` crossover, so 2-prime NTT beats Schoolbook up to `2.11x` (`p = 257, M = 512`) while single-prime Karatsuba (`0.59x..0.83x`) and per-candidate `SingleGCD` (`285.6..623.0 FPM/cand`) remain faster at these moderate `|B|`. [pcc:unverified]

---

## Suite 3: Lead R3-L3 Node-Anchored & Cremona `Phi_5` 5-Nodal Plane-Sextic Ladder (`p in {509, 733, 853, 997}`, 3 seeds/prime)

All four $\Phi_5$ plane sextics pass `assert_nonspecial_elliptic_or_cubic` (`j(h) != 0, 1728`), `quintic_rank == 21`, `sextic_rank == 27`, `hasse_witt_rank == 5`, and exact Kedlaya `#J` certification, with every HECDLP solution verified via `[d_hat] D_1 == D_2` directly on $\operatorname{Jac}(C_5)(\mathbb{F}_p)$ [pcc:unverified]:

| `p` | Prime `r` | Smooth Pts | Rational Nodes | `R3-L3` Verified | `R3-L3` Rels (`deg4` / `Cremona` / `line`) | `R3-L3` Total FPM (Rel / LA) | `Frozen-R2-Phi5` Verified | `Frozen-R2-Phi5` Total FPM (Rel / LA) | `R3-L3` vs `R2-Phi5` | Hyperelliptic `R3-L4` FPM | `R3-L3 / HEC` |
| ---: | ---: | ---: | ---: | :---: | :---: | ---: | :---: | ---: | ---: | ---: | ---: |
| **509** | `1,013,972,423` | 517 | 3 | **3/3** | 62 / 165 / 382 | **42,868,162.7** (636K / 18.99M) | **0/3** | 36,483,625.7 (starved) | **Unlocked** | 7,471,341.3 | 5.74x |
| 733 | `8,292,832,201` | 771 | 2 | **3/3** | 79 / 0 / 782 | **49,909,909.0** (604K / 37.64M) | 3/3 | 51,263,080.0 (754K / 34.07M) | **1.03x** | 14,438,327.0 | 3.46x |
| 853 | `38,329,554,493` | 884 | 2 | **3/3** | 77 / 0 / 897 | 71,668,363.3 (654K / 48.78M) | 3/3 | 71,429,225.7 (760K / 43.79M) | 1.00x | 17,772,769.7 | 4.03x |
| 997 | `21,201,218,181,137` | 1022 | 3 | **3/3** | 122 / 0 / 991.7 | **72,133,608.7** (640K / 62.70M) | 3/3 | 74,697,101.7 (742K / 57.07M) | **1.04x** | 23,617,355.7 | **3.05x** |

- **Lead R3-L3 breakthrough & honest trade-off:** At `p = 509` (strictly below the `p = 720` straight-line density threshold), `Frozen-R2-Phi5-PlaneSextic` starves `0/3` (`382` straight lines for `517` smooth points), whereas `R3-L3-Phi5-NodalPencil` unlocks `3/3` verified coordinate-only solves via `62` node-anchored `deg 4` relations (`3` rational nodes) plus `165` Cremona 3-node conic relations (`609` total relations). Above `p > 720`, node-anchored `deg 4` pencils cut relation FPM `1.16x..1.25x` (`603,791` vs `753,564` at `p = 733`; `639,750` vs `741,547` at `p = 997`), cut total FPM `1.03x..1.04x` at `p = 733, 997` (parity `0.997x` at `p = 853`), reduce sequential SpMV passes to `390.0..745.7` via `b = 4` Block Wiedemann, and narrow the gap vs hyperelliptic `R3-L4-BlockWiedemann4-IC` to `3.05x` at `p = 997` (`Phi_5` remains `~3.05x` higher than hyperelliptic at `p = 997` because its plane factor base has `~2x` more active columns than the hyperelliptic quotient by `+-1`). [pcc:unverified]

---

## Suite 4: Lead R3-L4 (Part A) Block Wiedemann (`b = 4`) vs Scalar Wiedemann (`b = 1`) on Identical `D_cap = 3` Matrices

| `p` | Seeds | Verified | Mean Core Cols | Mean Core `nnz` | Scalar (`b=1`) Seq SpMV | Block (`b=4`) Seq SpMV | **SpMV Pass Speedup** | Scalar LA FPM | Block (`b=4`) LA FPM | LA FPM Ratio (`SB/B4`) |
| ---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 131 | 3 | 3/3 | 66.3 | 1,038.3 | 201.0 | 60.3 | **3.33x** | 474,393.0 | 594,823.7 | 0.80x |
| 257 | 3 | 3/3 | 125.0 | 1,714.3 | 377.0 | 104.3 | **3.61x** | 1,480,703.7 | 1,691,714.3 | 0.88x |
| 509 | 3 | 3/3 | 247.7 | 3,121.3 | 745.0 | 196.3 | **3.79x** | 5,358,320.0 | 5,788,008.7 | 0.93x |
| 733 | 3 | 3/3 | 373.7 | 4,594.0 | 1,123.0 | 290.7 | **3.86x** | 11,904,854.7 | 12,584,859.0 | **0.95x** |

- **Lead R3-L4 (Part A) finding:** Pure-Rust Block Wiedemann (`b = 4`) with Beckermann-Labahn right $\sigma$-basis over $\mathbb{F}_r^{4 \times 4}[z]$ and single-vector Horner Pass-2 evaluation reduces sequential `SpMV` passes monotonically from `3.33x` (`p = 131`) to `3.86x` (`p = 733`, approaching the exact `4.00x` ceiling), while keeping sequential LA FPM overhead down to just `5.7%` (`0.946x` ratio) at `p = 733` (`12/12` verified on identical matrices). [pcc:unverified]

---

## Suite 5: Lead R3-L4 (Part B) Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`, `126/126` Verified)

Every run receives ONLY public coordinates `(curve, d1, targets, seed)` with **`r = None`** (zero knowledge of `#J` or `r`), recovers exact prime `r = ord(D_1)` via multi-prime CRT Wiedemann + Wang rational reconstruction, runs ONE Block Wiedemann (`b = 4`) nullspace pass for the full FB discrete-log vector $\ell \in (\mathbb{Z}/r\mathbb{Z})^{|\mathcal{B}|}$, and resolves all `K` targets via Padé degree-`<= 5` descent + `O(g)` dot product [pcc:unverified]:

| `p` | True Prime `r` | `K` | Verified Targets | Exact `r` Match | Mean CRT Primes | Mean Cold FPM | Mean Descent FPM / Target | Amortized FPM / Target | **Amortization vs `K=1`** |
| ---: | ---: | ---: | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 73 | `17,145,841` | 1 | 2/2 | 100% | 8.0 | 1,275,351.0 | 607,668.5 | 1,905,105.5 | 1.00x |
| 73 | `17,145,841` | 4 | 8/8 | 100% | 8.0 | 1,275,501.0 | 534,561.0 | 875,726.8 | **2.18x** |
| 73 | `17,145,841` | 16 | 32/32 | 100% | 8.0 | 1,276,092.5 | 510,469.7 | **613,632.2** | **3.10x** |
| 131 | `1,473,982,793` | 1 | 2/2 | 100% | 10.0 | 2,401,747.5 | 522,150.0 | 2,951,043.0 | 1.00x |
| 131 | `1,473,982,793` | 4 | 8/8 | 100% | 10.0 | 2,401,892.5 | 526,864.6 | 1,156,508.0 | **2.55x** |
| 131 | `1,473,982,793` | 16 | 32/32 | 100% | 10.0 | 2,402,478.5 | 555,412.3 | **736,050.8** | **4.01x** |
| 257 | `368,628,675,799` | 1 | 2/2 | 100% | 12.0 | 6,214,807.5 | 802,865.0 | 7,057,718.0 | 1.00x |
| 257 | `368,628,675,799` | 4 | 8/8 | 100% | 12.0 | 6,214,957.5 | 796,377.6 | 2,388,169.0 | **2.96x** |
| 257 | `368,628,675,799` | 16 | 32/32 | 100% | 12.0 | 6,215,545.5 | 847,545.5 | **1,274,068.5** | **5.54x** |

- **Lead R3-L4 (Part B) finding:** Even without knowing `#J` or `r`, amortized Order-Free multi-target HECDLP at `K = 16` reaches `613,632.2 FPM/target` (`p = 73`), `736,050.8 FPM/target` (`p = 131`), and `1,274,068.5 FPM/target` (`p = 257`) — **`2.53x..3.45x` below known-order single-target `R3-L2-FusedEvenGray-IC`** (`2,116,491.0`, `1,963,896.2`, `3,220,665.0` FPM) with `126/126` targets verified on `Jac(C_5)`. [pcc:unverified]

---

## Suite 6: Scientific Controls

- **Independent-Seed Paired A/A Control (`p = 257`, 5 pairs = 10 solves on `R3-L4-BlockWiedemann4-IC`):** Mean FPM ratio `1.084686` (`10/10` exact discrete-log recovery). [pcc:unverified]
- **Negative & Special-Curve Rejections (`10/10` passed):** Isotrivial $x^{11} + a$, isotrivial $x^{11} + ax$, odd-symmetric curve, singular curve, cubic $j = 0$, cubic $j = 1728$, anomalous $r = p$, low embedding degree $k \le 12$, composite order $2r$, and identity generator $D_1 = 0$ all rejected deterministically. [pcc:unverified]
- **Deterministic Replay:** Identical-seed replay exact (`true`), and independent full campaign replay `--out /tmp/r3_g5_replay_check.json` matches `receipts/r3_genus5_campaign.json` bitwise (`0`-byte diff). [pcc:unverified]
