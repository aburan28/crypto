# Round-3 Pure-IC Genus-4 (`g = 4`) Point Splitting & HECDLP Results

All measurements below are produced deterministically by `src/bin/r3_g4_campaign.rs` and recorded verbatim in `receipts/r3_genus4_campaign.json` (`FPM = fmul + fsqr + 10 * finv`, charging every $\mathbb{F}_p$ and auxiliary 2-prime NTT / CRT multiplication at `1 mul = 1 fmul`, `377/377` coordinate-only `[d_hat] D_1 == D_2` recoveries verified on strictly general, asymmetric, ordinary, non-special curves with `Aut(C_4) = {+-1}`, Hasse-Witt rank `4`, `j(h) != 0, 1728`, `k > 12`, and `|B| / sqrt(r) < 0.5`). [pcc:unverified]

---

## 1. Track 1: Main 5-Rung General Ordinary Non-Special `Jac(C_4)` IC-vs-IC Ladder

Certified general ordinary curve rungs (`5` coordinate-only target seeds per rung, `175/175` verified solves) [pcc:unverified]:
- `p = 53`: `f_9 = [3, 38, 18, 25, 35, 0, 9, 8, 1, 1]`, `#J = 8,537,764`, `r = 112,339` (`17` bits), `|B| = 15`, `|B|/sqrt(r) = 0.044753`.
- `p = 83`: `f_9 = [4, 6, 53, 1, 69, 37, 21, 78, 10, 1]`, `#J = 49,980,152`, `r = 6,247,519` (`23` bits), `|B| = 19`, `|B|/sqrt(r) = 0.007602`.
- `p = 131`: `f_9 = [84, 123, 115, 31, 130, 97, 83, 115, 121, 1]`, `#J = 303,184,582`, `r = 151,592,291` (`28` bits), `|B| = 26`, `|B|/sqrt(r) = 0.002112`.
- `p = 251`: `f_9 = [211, 24, 222, 16, 193, 160, 226, 231, 9, 1]`, `#J = 4,185,541,608`, `r = 174,397,567` (`28` bits), `|B| = 39`, `|B|/sqrt(r) = 0.002953`.
- `p = 509`: `f_9 = [382, 294, 333, 50, 79, 354, 276, 155, 101, 1]`, `#J = 68,030,777,512`, `r = 43,166,737` (`26` bits), `|B| = 62`, `|B|/sqrt(r) = 0.009437`.

### Mean End-to-End Cold `FPM` (`setup + relation + la + verify`, `5/5` verified per cell)

| `p` | `r` | `Frozen-R2-Schoolbook-RemTree-IC` | `Frozen-R2-SplitEvenPade-IC` | `Frozen-R2-OddGrayCodeSieve-IC` | `R3-L1-NTT-RemainderTree-IC` | `R3-L2-FusedSplitEvenGray-IC` | `R3-L4-OddGray-BlockWiedemann-IC` | `R3-L4-OrderFree-FullKernel-IC` (`r=None`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 112,339 | 768,350.40 | 1,463,435.40 | 219,387.80 | 786,215.20 | 4,298,776.80 | **209,474.80** | 4,611,826.40 |
| 83 | 6,247,519 | 1,137,916.60 | 1,776,523.00 | 231,069.00 | 1,190,678.00 | 215,963.80 | **212,776.40** | 433,959.40 |
| 131 | 151,592,291 | 2,026,048.60 | 2,605,545.80 | 313,355.20 | 2,067,863.20 | 282,032.40 | **268,826.60** | 577,218.80 |
| 251 | 174,397,567 | 5,311,857.20 | 5,100,599.60 | 519,445.00 | 5,366,760.60 | 421,369.40 | **402,674.80** | 1,824,361.40 |
| 509 | 43,166,737 | 17,626,479.80 | 13,022,469.80 | 1,088,888.60 | 17,620,439.20 | 754,897.20 | **752,108.20** | 3,740,499.40 |

### Stage-Separated Comparison at `p = 509` (`|B| = 62`)

| Solver Arm | Median Total `FPM` | Mean Setup `FPM` | Mean Relation `FPM` | Mean LA `FPM` | Mean Verify `FPM` | Mean Active Cols | Speedup vs `Frozen-R2-OddGray` | Speedup vs `Frozen-R2-SplitEven` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Frozen-R2-Schoolbook-RemTree-IC` | 18,188,319 | 31,110.20 | 17,115,150.80 | 466,761.40 | 13,457.40 | 102.4 | 0.062x | 0.739x |
| `Frozen-R2-SplitEvenPade-IC` | 12,828,961 | 31,493.20 | 12,249,503.80 | 728,015.40 | 13,457.40 | 106.8 | 0.084x | 1.000x |
| `Frozen-R2-OddGrayCodeSieve-IC` | 1,076,194 | 34,831.20 | 249,621.60 | 790,978.40 | 13,457.40 | 109.4 | 1.000x | 11.959x |
| `R3-L1-NTT-RemainderTree-IC` | 18,205,269 | 34,046.20 | 17,108,809.60 | 464,126.00 | 13,457.40 | 102.6 | 0.062x | 0.739x |
| `R3-L2-FusedSplitEvenGray-IC` | 737,415 | 37,485.20 | 271,515.80 | **429,790.00** | 16,106.20 | 104.6 | **1.442x** | **17.251x** |
| `R3-L4-OddGray-BlockWiedemann-IC` | **734,473** | 34,831.20 | **249,621.60** | 454,198.00 | 13,457.40 | 109.4 | **1.448x** | **17.315x** |
| `R3-L4-OrderFree-FullKernel-IC` (`r=None`) | 3,783,831 | 5,038.00 | 372,059.00 | 3,349,945.00 | 13,457.40 | 99.2 | 0.291x | 3.481x |

**Lead R3-L2 interpretation**: Fusing the balanced split-even model $Y^2 = F_{10}(X)$ ($\deg(F_{10} - Y_\infty^2) \le 4$, dedicated regulator $D_\infty = [\infty_+] - [\infty_-]$) with zero-`finv` 2-point `inv_dx` blocks and `0..2 fmul`/FB-point binary-reflected Gray-code stepping slashes relation-collection `FPM` at $p = 509$ by **`45.12x`** vs `Frozen-R2-SplitEvenPade-IC` (`12,249,503.80 -> 271,515.80 FPM`), cutting total cold cost **`8.226x..17.251x`** across $p \in \{83, 131, 251, 509\}$ and outperforming `Frozen-R2-OddGrayCodeSieve-IC` on **`4/5` rungs (`1.070x` at `p = 83`, `1.111x` at `p = 131`, `1.233x` at `p = 251`, `1.442x` at `p = 509`)** while compressing active `D_cap = 3` LA columns (`109.4 -> 104.6` at $p = 509$). At the smallest rung $p = 53$ ($|\mathcal{B}_{\text{aff}}| = 14$), the compact 3-point space saturates before reaching `target_cycles = 33` and finishes via Stage-2 Padé pencil descent (`4,298,776.80 FPM`, `0.051x` vs `Frozen-R2-OddGray`). [pcc:unverified]

---

## 2. Track 2: Lead R3-L1 2-Prime NTT + Newton-Reciprocal Remainder-Tree Crossover Sweep

Using $P_1 = 998{,}244{,}353$ and $P_2 = 1{,}004{,}535{,}809$ (`ntt_poly_mul_threshold = 128`, `ntt_div_rem_threshold = 128`) with precomputed twiddle tables, Harvey 4-transform Newton reciprocal `inv_series_ntt`, half-length cyclic wrap-around `div_rem_ntt`, and `1 mul = 1 fmul` charging across `512` real degree-4 walk divisors per `(p, |B|)` regime (`20` cells, `10,240` evaluations per oracle):

| `p` | `|B|` | `M` | `0LP / 1LP / 2LP / Quad1LP` | 3-Way Parity | `R3-L1 NTT-RemTree` (`FPM/cand`) | `Frozen-R2 Schoolbook-RemTree` (`FPM/cand`) | `Frozen-R2 Frobenius/ZeroCZ` (`FPM/cand`) | Speedup vs Schoolbook | Speedup vs Frobenius/ZeroCZ |
|---:|---:|---:|---|---|---:|---:|---:|---:|---:|
| 251 | 64 | 16 / 64 / 256 / 512 | `2 / 5 / 11 / 22` | `100%` | 411.46 | 415.44 | 210.33 | **1.010x** | 0.511x |
| 509 | 128 | 16 | `0 / 3 / 10 / 28` | `100%` | 672.02 | 672.02 | 224.35 | 1.000x | 0.334x |
| 509 | 128 | 64 / 256 / 512 | `0 / 3 / 10 / 28` | `100%` | 735.72 | 739.72 | 224.35 | **1.005x** | 0.305x |
| 1021 | 256 | 16 | `1 / 2 / 9 / 29` | `100%` | 1,185.17 | 1,185.17 | 221.72 | 1.000x | 0.187x |
| 1021 | 256 | 64 / 256 / 512 | `1 / 2 / 9 / 29` | `100%` | 1,432.71 | 1,356.55 | 221.72 | 0.947x | 0.155x |
| 2039 | 512 | 16 | `0 / 6 / 4 / 36` | `100%` | 2,208.97 | 2,220.38 | 246.75 | **1.005x** | 0.112x |
| 2039 | 512 | 64 | `0 / 6 / 4 / 36` | `100%` | 2,614.02 | 2,392.94 | 246.75 | 0.915x | 0.094x |
| 2039 | 512 | 256 / 512 | `0 / 6 / 4 / 36` | `100%` | **2,405.86** | 2,551.56 | 246.75 | **1.061x** | 0.103x |
| 4093 | 1024 | 16 | `3 / 8 / 6 / 31` | `100%` | 4,257.78 | 4,297.06 | 254.46 | **1.009x** | 0.060x |
| 4093 | 1024 | 64 | `3 / 8 / 6 / 31` | `100%` | **4,080.50** | 4,468.15 | 254.46 | **1.095x** | 0.062x |
| 4093 | 1024 | 256 / 512 | `3 / 8 / 6 / 31` | `100%` | **3,596.93** | 4,866.39 | 254.46 | **1.353x** | 0.071x |

**Honest crossover analysis**: `R3-L1-NTT-RemainderTree` achieves **`100%` (`10,240/10,240`) exact classification parity** across all 20 cells. Under strict `1 mul = 1 fmul` charging across both auxiliary NTT primes plus CRT reconstruction, 2-prime NTT + Newton-reciprocal `div_rem_ntt` pays slight transform overhead right above threshold (`0.915x..0.947x` at `|B| = 256` and `|B| = 512, M = 64`), crosses over `Frozen-R2-Schoolbook-RemTree` at **`|B| = 512, M in {256, 512}` (`1.061x`: `2,551.56 -> 2,405.86 FPM/cand`)**, and reaches **`1.353x`** at **`p = 4093, |B| = 1024, M in {256, 512}` (`4,866.39 -> 3,596.93 FPM/cand`)** where degree-1023 by degree-512 quadratic schoolbook division bottlenecks. At $g = 4$, per-divisor `Frozen-R2-Frobenius/ZeroCZ` (`210.33..254.46 FPM/cand`, `0.060x..0.511x` ratio) remains faster than subproduct trees across $|\mathcal{B}| \le 1024$ because its degree-3 Ferrari resolvent $\chi(\Delta_E)$ filter rejects non-split quartics in $O(1)$ operations independent of $|\mathcal{B}|$. [pcc:unverified]

---

## 3. Track 3: Lead R3-L3 Node-Anchored & Pointed-Line `Phi_4` 2-Nodal Plane-Quintic Ladder

Across all 5 primes $p \in \{131, 181, 251, 331, 509\}$ (`5` coordinate-only seeds per rung, `100/100` verified solves across 4 arms), `discover_affine_ordinary_nodes_and_singular_locus_cold` discovers **`2` certified $\mathbb{F}_p$-rational ordinary double points** ($\Delta_{\text{node}} \neq 0$) in $O(p)$ univariate $\gcd(g_x, g_x')$ scans on non-special Brill-Noether certified plane quintics (`quartic_rank == 15`, `quintic_rank == 20`, $j(h) \not\equiv 0, 1728 \pmod p$) [pcc:unverified]:

| `p` | `j(h)` | `r` (`bits`) | Nodes | `|B_plane|` (`|B|/sqrt(r)`) | Node `deg 3` Split Rate (`vs 1/120`, `vs deg 4`) | `R3-L3` Setup / Rel / LA `FPM` | `R3-L3 Nodal` Mean Total `FPM` | `Frozen-R2 Phi_4` Mean Total `FPM` | Speedup vs `Frozen-R2 Phi_4` | Native `R3-L2` / `R3-L4` Mean `FPM` |
|---:|---:|---|---:|---|---:|---|---:|---:|---:|---|
| 131 | 23 | 19,679,111 (`25b`) | 2 | 110 (`0.024796`) | `0.1718` (`20.611x`, `4.717x`) | `59.9k / 1.68M / 848.9k` | **2,601,562.00** | 2,604,563.60 | **1.001x** | `240,095.60 / 264,547.60` |
| 181 | 59 | 38,329,069 (`26b`) | 2 | 142 (`0.022936`) | `0.1492` (`17.901x`, `4.093x`) | `73.6k / 1.09M / 1.31M` | **2,493,074.40** | 2,824,389.20 | **1.133x** | `330,459.00 / 319,974.20` |
| 251 | 146 | 79,081,577 (`27b`) | 2 | 188 (`0.021141`) | `0.1275` (`15.299x`, `5.016x`) | `96.3k / 3.62M / 1.73M` | **5,467,971.40** | 7,164,790.60 | **1.310x** | `430,178.60 / 419,450.80` |
| 331 | 43 | 60,652,913 (`26b`) | 2 | 254 (`0.032614`) | `0.1495` (`17.946x`, `3.874x`) | `112.9k / 1.61M / 3.74M` | **5,477,154.60** | 13,441,389.40 | **2.454x** | `537,376.60 / 509,160.60` |
| 509 | 286 | 1,058,997,517 (`30b`) | 2 | 406 (`0.012476`) | `0.1454` (`17.446x`, `3.710x`) | `168.0k / 1.75M / 7.72M` | **9,652,889.40** | 34,991,781.20 | **3.625x** | `809,100.60 / 791,224.60` |

As in Round 2, the campaign selects each $\Phi_4$ plane-quintic model after probing that both plane routines solve all five campaign seeds on that model; the 25 verified outcomes per plane arm describe those selected connected models, and out-of-sample success rates on unselected sparse models remain unmeasured. [pcc:unverified]

**Key findings**:
1. **Empirical smoothness jump**: Node-anchored lines absorb multiplicity $2$ at an ordinary double point (`deg 5 -> deg 3` cubic residual), empirically splitting at **`0.1275..0.1718`** (`~1/6 = 0.1667`), a **`15.299x..20.611x` jump** over unpointed degree-5 lines (`1/120`) and a **`3.710x..5.016x` jump** over smooth-point pencils (`0.0254..0.0392`, `~1/24 = 0.0417`), harvesting `44..146` 3-point node relations alongside `142..483` pointed degree-4 relations. [pcc:unverified]
2. **Cold $O(p \log p)$ node-fibration setup & `b = 4` Block Wiedemann scaling**: Replacing `Frozen-R2`'s $O(p^2)$ grid scan with $O(p \log p)$ node-pencil cubic fibration cuts cold setup `FPM` monotonically from **`2.55x` (`152,592.20 -> 59,939.20`) at $p = 131$** to **`8.77x` (`1,473,195.40 -> 167,975.40`) at $p = 509$**, while `b = 4` Block Wiedemann slashes `Phi_4` 2-core LA at $p = 509$ by **`4.10x`** (`31,655,101.20 -> 7,720,399.40 FPM`), yielding a **`1.001x..3.625x` end-to-end speedup** over `Frozen-R2-Phi4-PlaneQuintic-Diem2LP` across $p = 131..509$. Because $d(4) = 5$ ties hyperelliptic `2LP` asymptotically at $\widetilde{O}(p^{3/2})$ (`source:2d3669196affd19d5c651097061df1a6`), native `R3-L2` and `R3-L4` hyperelliptic sieves win by `9.6x..12.2x` at $p = 509$. [pcc:unverified]

---

## 4. Track 4: Lead R3-L4 Block Wiedemann (`b = 4`) & Order-Free Multi-Target (`K in {1, 4, 16}`)

### 4a. Identical `D_cap = 3` 2-Core Matrix Sweep (`Frozen-R2-ScalarWiedemann` vs `R3-L4-BlockWiedemann-b4`)

| `p` | `r` | Active Rows | Active Cols | Total `nnz` | Scalar Krylov / Total Passes | Block-4 Krylov / Total Passes | Sequential `SpMV` Pass Reduction | Scalar LA `FPM` | Block-4 LA `FPM` | LA `FPM` Speedup | Exact FB Log Parity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 53 | 112,339 | 64 | 28 | 548 | `59 / 87` | `57 / 85` | 1.024x | **62,049** | 113,999 | 0.544x | `true` |
| 83 | 6,247,519 | 63 | 35 | 593 | `73 / 108` | `46 / 68` | 1.588x | **86,173** | 120,871 | 0.713x | `true` |
| 131 | 151,592,291 | 73 | 46 | 754 | `95 / 141` | `29 / 42` | **3.357x** | 143,857 | **93,778** | **1.534x** | `true` |
| 251 | 174,397,567 | 99 | 73 | 1,120 | `149 / 222` | `43 / 62` | **3.581x** | 341,943 | **213,466** | **1.602x** | `true` |
| 509 | 43,166,737 | 138 | 111 | 1,903 | `225 / 336` | `61 / 90` | **3.733x** | 852,646 | **463,665** | **1.839x** | `true` |

Across all 5 matrices, `R3-L4-BlockWiedemann-b4` (`8 x 8` Beckermann-Labahn Matrix Berlekamp-Massey) reproduces **`100%` identical normalized factor-base discrete-log vectors** to `Frozen-R2-ScalarWiedemann`. At tiny $N \in \{28, 35\}$ ($p \in \{53, 83\}$), fixed $8 \times 8$ matrix-discrepancy updates cost more than scalar BM (`0.544x..0.713x`), whereas for $N \ge 46$ ($p \in \{131, 251, 509\}$), sequential `SpMV` passes drop by **`3.357x..3.733x`** (approaching the theoretical $b = 4$ ceiling) and LA `FPM` improves by **`1.534x..1.839x`**. [pcc:unverified]

### 4b. Order-Free (`r_opt = None`) Multi-Target (`K in {1, 4, 16}`) Amortization Ladder (`84/84` Targets Verified)

| `p` | Discovered `r` (`CRT`) | `K` | `|B|` | Active LA Cols | `BW4` Passes | Cold Sieve + Anchor `FPM` | Cold CRT + `BW4` LA `FPM` | Target Descent Total `FPM` | Verify `FPM` | Total `FPM` | Amortized `FPM / Target` | Gain vs `K = 1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 83 | 6,247,519 | 1 | 19 | 37 | 109 | 140,736 | 366,838 | 14,658 | 13,113 | 536,517 | 536,517.00 | 1.000x |
| 83 | 6,247,519 | 4 | 19 | 37 | 109 | 140,736 | 409,409 | 60,688 | 51,608 | 663,715 | 165,928.75 | **3.233x** |
| 83 | 6,247,519 | 16 | 19 | 37 | 109 | 140,736 | 575,956 | 232,939 | 199,421 | 1,150,723 | **71,920.19** | **7.460x** |
| 131 | 151,592,291 | 1 | 26 | 51 | 45 | 107,753 | 401,595 | 10,554 | 13,486 | 535,313 | 535,313.00 | 1.000x |
| 131 | 151,592,291 | 4 | 26 | 51 | 45 | 107,753 | 446,980 | 60,942 | 56,933 | 674,635 | 168,658.75 | **3.174x** |
| 131 | 151,592,291 | 16 | 26 | 51 | 45 | 107,753 | 628,135 | 270,084 | 226,575 | 1,234,982 | **77,186.38** | **6.935x** |
| 251 | 174,397,567 | 1 | 39 | 78 | 66 | 144,323 | 1,491,258 | 16,657 | 14,545 | 1,670,456 | 1,670,456.00 | 1.000x |
| 251 | 174,397,567 | 4 | 39 | 78 | 66 | 144,323 | 1,539,977 | 67,058 | 56,628 | 1,811,757 | 452,939.25 | **3.688x** |
| 251 | 174,397,567 | 16 | 39 | 78 | 66 | 144,323 | 1,735,408 | 287,898 | 242,493 | 2,414,301 | **150,893.81** | **11.070x** |
| 509 | 43,166,737 | 1 | 48 | 104 | 84 | 383,623 | 3,486,222 | 18,513 | 14,261 | 3,907,657 | 3,907,657.00 | 1.000x |
| 509 | 43,166,737 | 4 | 48 | 104 | 84 | 383,623 | 3,526,841 | 75,414 | 55,762 | 4,046,780 | 1,011,695.00 | **3.862x** |
| 509 | 43,166,737 | 16 | 48 | 104 | 84 | 383,623 | 3,689,434 | 299,236 | 227,617 | 4,605,458 | **287,841.12** | **13.576x** |

Without receiving `r` or `#J(C_4)(F_p)` (`r_opt = None`), `solve_r3_l4_order_free_multi_target_ic` discovers the exact prime subgroup order via Multi-Prime CRT determinant `gcd` on all 4 rungs, extracts the full normalized FB + LP discrete-log table in one `b = 4` Block Wiedemann solve, and recovers all **`84/84` coordinate-only targets**, cutting amortized cost per target by **`6.935x..13.576x` at $K = 16$** (`287,841.12 FPM/target` at $p = 509$, marginal target-descent cost `18,702.25 FPM/target`). [pcc:unverified]

---

## 5. Track 5: Verification & Scientific Control Gates

- **Unit & integration tests**: `17/17` passed in `--release`, `0` `cargo clippy --all-targets -- -D warnings` warnings, `rustfmt --edition 2021 --check` clean, `0` non-IC identifier matches under `src/`.
- **Special-curve & `j`-invariant rejections**: `11/11` programmatic rejections verified (`j = 0`, `j = 1728`, singular depressed cubic, valid non-special cubic check, isotrivial $x^9 + a$, semi-isotrivial $x^9 + a x + b$, shifted isotrivial $(x + 2)^9 + 7$, non-squarefree $f_9$, anomalous `#J = p^4`, anomalous `r = p`, and embedding-degree $k = 1$).
- **Small-`p` ground-truth `#J` cross-check**: `2/2` general ordinary curves at $p = 23$ match exact Newton-Girard $L(1)$ from $(N_1, N_2, N_3, N_4)$ over $\mathbb{F}_{23} \dots \mathbb{F}_{23^4}$.
- **Independent-seed paired same-target A/A control (`p = 131`, `R3-L2-FusedSplitEvenGray-IC`)**: Group A (`0xAA11_0000 + s`) mean `306,040.80 FPM` vs independent Group B (`0xBB22_0000 + 37*s`) mean `263,934.00 FPM` across identical target pairs (`5/5` exact `d_hat` recoveries, mean ratio `1.1595`, `15.95%` independent-seed variance).
- **Negative controls & bitwise deterministic replay**: `4/4` invalid/corrupted/wrong-order/empty-target inputs rejected (`None`); `4/4` in-process replay leads and independent cross-process `--out` JSON replay (`diff -u`) match **bitwise identically**. [pcc:unverified]
