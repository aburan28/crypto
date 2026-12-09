# Round-2 Pure Index Calculus Empirical Results (`g = 2`, `receipts/r2_genus2_campaign.json`)

All metrics below are reproducible via `r2_g2_campaign` (`wall_time_ms = 2595`, `18/18` release unit tests, `240/240` coordinate-only end-to-end `[d_hat] D_1 == D_2` recoveries, `0` non-IC subroutines) under cold-start `FPM = fmul + fsqr + 10 * finv`. [pcc:unverified]

## 1. Certified General Ordinary Non-Special Genus-2 Ladder

Every rung curve $C_2 : y^2 = f_5(x)$ over $\mathbb{F}_p$ passed non-singularity, depressed quintic non-isotriviality, non-dihedrality, non-biellipticity, exact $2 \times 2$ Cartier-Manin Hasse-Witt rank-2 certification ($\det(H_{\text{HW}}) \not\equiv 0 \pmod p$, cross-checked against Weil $L$-polynomial coefficients $a_1 \equiv -\operatorname{tr}(H), a_2 \equiv \det(H) \pmod p$), non-anomalous order ($\#J \ne p^2, r \ne p$), and MOV embedding degree $> 12$: [pcc:unverified]

| $p$ | $f_5(x)$ coefficients `[f0, f1, f2, f3, f4, 1]` | $\det(H_{\text{HW}})$ | $(a_1, a_2)$ | $\#\operatorname{Jac}(C_2)(\mathbb{F}_p)$ | $h$ | Prime $r$ |
|---:|---|---:|---:|---:|---:|---:|
| 131 | `[73, 49, 92, 68, 114, 1]` | 2 | `(-14, 264)` | 15,578 | 2 | 7,789 |
| 251 | `[202, 157, 62, 231, 231, 1]` | 248 | `(3, 248)` | 64,006 | 2 | 32,003 |
| 521 | `[469, 356, 16, 265, 212, 1]` | 93 | `(-26, 614)` | 258,484 | 4 | 64,621 |
| 1031 | `[718, 1011, 213, 393, 211, 1]` | 152 | `(11, 1183)` | 1,075,497 | 3 | 358,499 |
| 2081 | `[150, 553, 757, 1539, 1448, 1]` | 1905 | `(-59, 1905)` | 4,209,629 | 1 | 4,209,629 |

## 2. End-to-End IC-vs-IC Median Total `FPM` Across All 8 Pure-IC Arms (`6/6` Solves per Cell)

| Pure-IC Arm | $p = 131$ | $p = 251$ | $p = 521$ | $p = 1031$ | $p = 2081$ | Mean Steps ($p = 2081$) | $\|\mathcal{B}\|/\sqrt{r}$ ($p = 2081$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Frozen-R1-Cantor-2LP-IC` | 137,749 | 192,350 | 284,024 | 468,987 | 842,505 | 2,428 | 0.040 |
| `Frozen-R1-HarleyVieta-2LP-IC` | 43,850 | 58,654 | 87,439 | 149,274 | 286,905 | 2,405 | 0.040 |
| `Frozen-R1-OddPencilSieve-2LP-IC` | 19,042 | 37,270 | 76,935 | 174,045 | 394,141 | 9 | 0.054 |
| `Lead-R2-L1-SplitEvenPade-IC` | 24,644 | 52,046 | 105,011 | 282,758 | 714,970 | 10 | 0.054 |
| `Lead-R2-L2-RemainderTree-Quad1LP-IC` | 65,612 | 108,264 | 217,301 | 522,223 | 1,483,877 | 2,458 | 0.040 |
| `Lead-R2-L3-GraySieve-ExteriorVieta-IC` | 17,929 | 36,361 | 72,851 | 160,997 | 395,228 | 0 | 0.054 |
| `Lead-R2-L4-BoundedContract-IC` | 21,997 | 46,084 | 106,429 | 276,585 | 759,402 | 0 | 0.054 |
| `Lead-R2-L4-OrderFree-CRT-IC` (`r = None`) | 69,106 | 119,588 | 517,271 | 3,181,135 | 8,519,541 | 0 | 0.041 |

### Stage-Decomposed Median `FPM` at $p = 1031$ and $p = 2081$

| Pure-IC Arm | $p = 1031$ Setup | $p = 1031$ Rel | $p = 1031$ LA | $p = 2081$ Setup | $p = 2081$ Rel | $p = 2081$ LA | $p = 2081$ `nnz` (`max_w`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Frozen-R1-Cantor-2LP-IC` | 113,541 | 296,114 | 58,289 | 144,870 | 547,790 | 143,130 | 991 (3) |
| `Frozen-R1-HarleyVieta-2LP-IC` | 43,963 | 40,974 | 62,753 | 58,227 | 78,872 | 148,534 | 1,010 (3) |
| `Frozen-R1-OddPencilSieve-2LP-IC` | 7,920 | 19,641 | 144,572 | 14,187 | 36,749 | 341,874 | 5,051 (31) |
| `Lead-R2-L1-SplitEvenPade-IC` | 17,028 | 34,209 | 231,840 | 32,282 | 65,651 | 613,705 | 3,290 (16) |
| `Lead-R2-L2-RemainderTree-Quad1LP-IC` | 45,992 | 233,611 | 236,471 | 60,856 | 629,690 | 788,643 | 1,534 (3) |
| `Lead-R2-L3-GraySieve-ExteriorVieta-IC` | 16,936 | 12,943 | 130,383 | 32,179 | 24,930 | 336,849 | 3,948 (22) |
| `Lead-R2-L4-BoundedContract-IC` | 16,936 | 12,943 | 245,873 | 32,179 | 24,930 | 701,185 | 3,291 (16) |
| `Lead-R2-L4-OrderFree-CRT-IC` (`r = None`) | 11,009 | 13,159 | 3,153,173 | 22,184 | 24,989 | 8,468,063 | 3,454 (15) |

## 3. Lead-by-Lead Analysis and Honest Crossover Regimes

### Lead R2-L1: Balanced Split Even-Model (`Y^2 = F_6(X)`) Half-GCD / Padé Degree-2 Residual Norm
- Transforming $C_{\text{odd}} : y^2 = f_5(x)$ at rational non-Weierstrass anchor $(x_0, y_0)$ into $C_{\text{even}} : Y^2 = F_6(X)$ with $F_6(X) - Y_\infty(X)^2 = E_2(X)$ ($\deg E_2 \le 2$) lowers the principal-divisor residual degree from $g + 1 = 3$ (split probability $1/6$) to $g = 2$ (split probability $1/2$, `3x` higher complete-splitting density), tracking $D_\infty = [\infty_+] - [\infty_-] = 2[(x_0, y_0) - \infty_{\text{odd}}]$ as 1 dedicated sparse column (`30/30` live E2E solves). [pcc:unverified]
- `Lead-R2-L1-SplitEvenPade-IC` reduces median total `FPM` relative to `Frozen-R1-Cantor-2LP-IC` on every rung (`5.59x` at $p = 131$, `3.70x` at $p = 251$, `2.70x` at $p = 521$, `1.66x` at $p = 1031$, `1.18x` at $p = 2081$). Because pair harvesting evaluates explicit $(a, b)$ chords (`~10 FPM/pair`) whereas 1D bucket sieving amortizes $p$ lines simultaneously at `2 fmul`/point, `Lead-R2-L3` achieves `2.63x` lower `rel_fpm` at $p = 2081$ (`24,930` vs `65,651 FPM`). [pcc:unverified]

### Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Oracle (`P_B mod T_U`) & `Quad-1LP`

| $p$ | $\|\mathcal{B}\|$ | $M = 8$ `FPM/cand` | $M = 16$ `FPM/cand` | $M = 32$ `FPM/cand` | $M = 64$ `FPM/cand` | $M = 128$ `FPM/cand` | `0LP / 1LP / 2LP / Quad-1LP` (`/512`) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 131 | 21 | 67.96 | 67.53 | 67.31 | 67.20 | 67.14 | `34 / 93 / 94 / 288` |
| 251 | 29 | 85.18 | 84.74 | 84.53 | 84.42 | 84.36 | `15 / 77 / 159 / 259` |
| 521 | 42 | 112.25 | 125.97 | 125.75 | 125.64 | 125.59 | `4 / 65 / 184 / 259` |
| 1031 | 58 | 146.01 | 159.73 | 159.51 | 159.40 | 159.35 | `3 / 45 / 206 / 258` |
| 2081 | 83 | 198.99 | 212.63 | 232.49 | 232.38 | 232.33 | `1 / 26 / 219 / 266` |

- At $p \in \{131, 251\}$, increasing batch size $M : 8 \to 128$ monotonically reduces `FPM/cand` via Montgomery inversion sharing across linear remainders; for $|\mathcal{B}| \in \{42, 58, 83\}$, schoolbook polynomial remainder propagation ($O(d^2)$ before NTT/FFT crossover) makes shallow subtrees ($M = 8$) `1.09x..1.17x` cheaper than deeper trees ($M = 128$), while direct degree-2 Vieta discriminant lookup (`Frozen-R1-HarleyVieta-2LP-IC`) remains optimal specifically at $g = 2$ where $\deg(u) = 2$ needs no higher-degree polynomial GCD. [pcc:unverified]
- Admitting `Quad-1LP` classifies the `~50.4%..56.3%` irreducible quadratic divisors (`chi(Delta) == -1`) into canonical prime-divisor LP columns (`30/30` solves), confirming that at $g = 2$ the $\approx p^2/2$ quadratic LP pool yields mostly weight-1 singletons under an $O(p)$ relation budget (unlike $g \ge 4$ where degree-1 splitting drops as $1/g!$). [pcc:unverified]

### Lead R2-L3: Gray-Window `2 fmul`/pt Sieve Amortization & Zero-Walk 3-Divisor Exterior-Vieta Cubic
- Reusing precomputed anchor evaluations $\kappa_\pm(c)$ and pairwise inverses $(x_c - x_a)^{-1}$ reduces relation-collection `FPM` on every rung vs `Frozen-R1-OddPencilSieve-2LP-IC`: `3,856 -> 2,471` (`1.56x`, $p = 131$), `6,180 -> 3,880` (`1.59x`, $p = 251$), `11,113 -> 7,081` (`1.57x`, $p = 521$), `19,641 -> 12,943` (`1.52x`, $p = 1031$), and `36,749 -> 24,930` (`1.47x`, $p = 2081$; `21.97x` below `Frozen-R1-Cantor-2LP-IC` and `3.16x` below `Frozen-R1-HarleyVieta-2LP-IC`). [pcc:unverified]
- Direct 3-divisor Exterior-Vieta cubic elimination ($e_1 = (x_a - u_{11}) + (1 - 2 s \kappa_a) s^{-2} \pmod p$) decomposes both $D_1$ and $D_2$ over the cascading 2-core with **`0` Jacobian group-walk steps** on all `30/30` targets, giving the lowest total `FPM` of all zero-walk / 1D-sieve arms across $p \in \{131, 251, 521, 1031\}$ (`17,929..160,997 FPM`), while at $p = 2081$ (`395,228 FPM`) random-walk `Frozen-R1-HarleyVieta-2LP-IC` (`286,905 FPM`, `max_w = 3`) crosses below 5-term cubic-sieve matrices (`max_w = 22`) on Wiedemann matrix-vector density. [pcc:unverified]

### Lead R2-L4: Bounded-Degree `D_cap` 2-Core Contraction & Order-Free `U512`-CRT HECDLP

| $p$ | `Implicit2Core` ($D_1$) LA `FPM` (`cols`, `nnz`, `w`) | `D_cap = 2` LA `FPM` (`cols`, `nnz`, `w`) | `D_cap = 3` LA `FPM` (`cols`, `nnz`, `w`) | `D_cap = 4` LA `FPM` (`cols`, `nnz`, `w`) | `SpanningTree` LA `FPM` (`cols`, `nnz`, `w`) |
|---:|---|---|---|---|---|
| 131 | `21,243` (`58, 440, 5`) | `17,755` (`50, 409, 7`) | `15,755` (`41, 382, 8`) | `15,269` (`37, 370, 8`) | `12,797` (`29, 364, 10`) |
| 251 | `63,295` (`110, 761, 5`) | `45,402` (`89, 666, 8`) | `35,310` (`67, 594, 9`) | `30,153` (`57, 570, 9`) | `22,992` (`40, 555, 11`) |
| 521 | `188,538` (`197, 1313, 5`) | `122,741` (`141, 1119, 9`) | `95,550` (`109, 1052, 10`) | `82,152` (`89, 1023, 10`) | `60,828` (`56, 1096, 14`) |
| 1031 | `700,809` (`384, 2560, 5`) | `401,579` (`257, 2074, 12`) | `275,087` (`183, 1887, 12`) | `207,626` (`138, 1876, 14`) | `149,402` (`79, 2035, 18`) |
| 2081 | `2,331,749` (`700, 4734, 5`) | `1,272,766` (`457, 3840, 14`) | `728,226` (`287, 3505, 16`) | `563,453` (`221, 3477, 16`) | `338,855` (`111, 4127, 22`) |

- **Bounded `D_cap` Contraction (`R2-L4a`)**: Contracting degree-`<= 3` (`<= 4`) LP vertices cuts `Implicit2Core` Sparse Wiedemann LA `FPM` by `1.35x -> 3.20x` (`1.39x -> 4.14x` at $D_{\text{cap}} = 4$) across $p : 131 \to 2081$, and already achieves lower total matrix `nnz` (`3,477` vs `4,127`, `15.8%` fewer nonzeros) and lower `max_row_weight` (`16` vs `22`) than `SpanningTree` for all $p \ge 521$, while at $p \le 2081$ `SpanningTree`'s $2\times$ smaller Krylov dimension (`111` vs `221` cols) keeps its total Wiedemann `FPM` lower (`338,855` vs `563,453`). [pcc:unverified]
- **Order-Free HECDLP (`R2-L4b`)**: Supplied with `r_or_none = None`, Markowitz minimum-degree unimodular $\pm 1$ $\mathbb{Z}$-contraction (down to $\le 8..14$ core columns) + 14-prime `U512` CRT Sparse Wiedemann + Euclidean rational reconstruction (`DEN_BOUND = 2^204`) certified the exact prime order $\hat{r} = \operatorname{ord}(D_1) \in \{7\,789, 32\,003, 64\,621, 358\,499, 4\,209\,629\}$ and recovered $\hat{d} = \log_{D_1}(D_2)$ on `30/30` (`100%`) instances with `0` walk steps. [pcc:unverified]

## 4. Controls and Reproducibility Gates

- **Paired-Seed A/A Control (`Lead-R2-L4-BoundedContract-IC`)**: Stream A vs Stream B median `FPM` ratios across $p \in \{131, 251, 521, 1031, 2081\}$ are `1.001` (`21,410 vs 21,379`), `0.979` (`47,209 vs 48,204`), `0.933` (`99,183 vs 106,283`), `0.961` (`271,435 vs 282,489`), and `0.956` (`755,074 vs 789,503`).
- **Negative Controls**: `20/20` campaign off-curve targets rejected (`recovered_d == None, verified == false`), plus unit-test rejections for non-subgroup coset torsion (`test_14`), corrupted target relations (`test_15`), $j \in \{0, 1728\}$ / supersingular / anomalous elliptic curves (`test_01`), and isotrivial / affine-shifted isotrivial / dihedral / bielliptic / MOV genus-2 curves (`test_02`, `test_03`). [pcc:unverified]
- **Deterministic Replay**: `40/40` bitwise `OpCount` and scalar replays matched across all 8 arms and 5 rungs. [pcc:unverified]
