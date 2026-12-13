# Round-4 Pure-IC Genus-4 (`g = 4`) Point-Splitting & HECDLP Results

All numerical results below are reproduced verbatim from [receipts/r4_genus4_campaign.json](receipts/r4_genus4_campaign.json) (`33,447` bytes, verified via independent second-process `--out` replay with `0`-byte diff, `19/19` release unit tests, `0` clippy warnings, `0` non-IC subroutines, and `0 JOPS` across all relation-harvesting and target-descent stages). [pcc:unverified]

## 1. Disjoint Solve Accounting & Programmatic Validation Ledger

| Ledger Field | Value | Notes |
| --- | --- | --- |
| `disjoint_known_order_solves` | `175` | `100` Track 1 (`5` primes $\times 5$ seeds $\times 4$ arms) + `75` Track 3 (`5` primes $\times 5$ seeds $\times 3$ arms) |
| `disjoint_order_free_solves` | `265` | `5` primes $\times (1 + 4 + 16 + 32) = 5 \times 53$ strictly disjoint coordinate-only targets (`r = None`) |
| `disjoint_control_solves` | `10` | `5` independent-seed paired A/A solves (`Stream-Alpha` + `Stream-Beta`) at `p = 131` |
| **`total_disjoint_dlp_solves`** | **`450`** | **`450/450` (`100%`) verified `[d_hat] D_1 == D_2` coordinate-only recoveries** |
| `non_dlp_benchmark_runs` | `29` | `9` Pellet-AddChain + `10` Scaled 2-/3-Prime NTT + `5` Cremona profiles + `5` 4-way LA sweeps |
| `exclusion_and_subsqrt_guards` | `12/12` | Rejects isotrivial/depressed/odd-symmetric nonics, $j \in \{0, 1728\}$, MOV $k \le 12$, anomalous $r = p$, and $\|\mathcal{B}\|/\sqrt{r} \ge 0.50$ |
| `small_p_newton_girard_order_parity_checks` | `2/2` | Exact $p = 23$ Cartier-Manin + Newton-Girard $\#\operatorname{Jac}(C_4)(\mathbb{F}_p)$ vs Pure-IC Order-Free CRT parity |
| `zero_group_walk_target_descent` | `true` | `descent_jops == 0` across every Track-1, Track-3, Track-4, and Track-5 solver arm |

Prior-art anchors cited across design and evaluation: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, `source:2d3669196affd19d5c651097061df1a6`, and prior rounds `PR #6926` (Round 1), `PR #7418` (Round 2), and `PR #7588` (Frozen Round 3).

---

## 2. Track 1 — 5-Rung General Ordinary `Jac(C_4)` Known-Order IC-vs-IC Ladder (`100/100` Solves)

All $5$ rungs are strictly general asymmetric ordinary monic nonics $y^2 = f_9(x)$ (`Aut = {+-1}`, Hasse-Witt rank $4$, MOV $k > 12$, $|\mathcal{B}|/\sqrt{r} \in [0.000088, 0.011289] < 0.50$), solved across $5$ disjoint target seeds per rung with `descent_jops = 0`. [pcc:unverified]

| $p$ | $\#\operatorname{Jac}(C_4)$ | Prime $r$ (`bits`) | $\|\mathcal{B}\|$ ($\|\mathcal{B}\|/\sqrt{r}$) | Solver Arm | Ver | Mean Total FPM | Median Total FPM | Mean Harvest FPM | Mean Zero-Walk Descent FPM | Mean LA FPM | Cols (`Before -> After`) | `b` | Speedup vs R3-SplitEven (Med) | Speedup vs R3-OddGray (Med) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `83` | `52468023` | `17489341` (`25`) | `19` (`0.004543`) | `Frozen-R3-FusedSplitEvenGray-IC` | `5/5` | `412332.2` | `422853` | `202634.0` | `91749.8` | `69878.8` | `37.2 -> 37.2` | `4` | `1.000x` | `0.486x` |
| `83` | `52468023` | `17489341` (`25`) | `19` (`0.004543`) | `Frozen-R3-OddGray-BW4-IC` | `5/5` | `218113.0` | `205702` | `107157.2` | `588.2` | `66029.6` | `36.2 -> 36.2` | `4` | `2.056x` | `1.000x` |
| `83` | `52468023` | `17489341` (`25`) | `19` (`0.004543`) | `R4-L3-BiGraySplitEven-IC` | `5/5` | `353879.2` | `368731` | `169591.2` | `91749.8` | `44531.6` | `46.4 -> 30.2` | `4` | `1.147x` | `0.558x` |
| `83` | `52468023` | `17489341` (`25`) | `19` (`0.004543`) | `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` | `5/5` | `199012.6` | `185393` | `107157.2` | `588.2` | `46929.2` | `44.0 -> 32.4` | `4` | `2.281x` | `1.110x` |
| `131` | `328852774` | `5304077` (`23`) | `26` (`0.011289`) | `Frozen-R3-FusedSplitEvenGray-IC` | `5/5` | `488466.0` | `504821` | `260939.4` | `79416.8` | `104450.4` | `47.2 -> 47.2` | `4` | `1.000x` | `0.449x` |
| `131` | `328852774` | `5304077` (`23`) | `26` (`0.011289`) | `Frozen-R3-OddGray-BW4-IC` | `5/5` | `230970.2` | `226515` | `82775.8` | `2296.2` | `106327.6` | `48.8 -> 48.8` | `4` | `2.229x` | `1.000x` |
| `131` | `328852774` | `5304077` (`23`) | `26` (`0.011289`) | `R4-L3-BiGraySplitEven-IC` | `5/5` | `427273.8` | `440802` | `240356.4` | `79416.8` | `63901.8` | `65.6 -> 38.2` | `4` | `1.145x` | `0.514x` |
| `131` | `328852774` | `5304077` (`23`) | `26` (`0.011289`) | `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` | `5/5` | `192733.2` | `194245` | `82775.8` | `2296.2` | `68090.6` | `67.2 -> 40.6` | `4` | `2.599x` | `1.166x` |
| `257` | `4045798452` | `337149871` (`29`) | `40` (`0.002178`) | `Frozen-R3-FusedSplitEvenGray-IC` | `5/5` | `990882.6` | `1039509` | `554470.4` | `181933.6` | `195458.2` | `67.2 -> 67.2` | `4` | `1.000x` | `0.399x` |
| `257` | `4045798452` | `337149871` (`29`) | `40` (`0.002178`) | `Frozen-R3-OddGray-BW4-IC` | `5/5` | `415140.6` | `415187` | `144442.4` | `2144.4` | `214289.4` | `72.4 -> 72.4` | `4` | `2.504x` | `1.000x` |
| `257` | `4045798452` | `337149871` (`29`) | `40` (`0.002178`) | `R4-L3-BiGraySplitEven-IC` | `5/5` | `830497.0` | `845571` | `509160.2` | `132100.8` | `130205.4` | `106.8 -> 57.6` | `4` | `1.229x` | `0.491x` |
| `257` | `4045798452` | `337149871` (`29`) | `40` (`0.002178`) | `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` | `5/5` | `336751.8` | `336897` | `144442.4` | `2144.4` | `135900.6` | `104.8 -> 60.4` | `4` | `3.086x` | `1.232x` |
| `509` | `64755132389` | `64755132389` (`36`) | `62` (`0.000244`) | `Frozen-R3-FusedSplitEvenGray-IC` | `5/5` | `866293.6` | `947300` | `214269.6` | `141684.4` | `432347.2` | `104.2 -> 104.2` | `4` | `1.000x` | `0.834x` |
| `509` | `64755132389` | `64755132389` (`36`) | `62` (`0.000244`) | `Frozen-R3-OddGray-BW4-IC` | `5/5` | `784482.6` | `789864` | `238960.6` | `5697.4` | `467613.0` | `110.8 -> 110.8` | `4` | `1.199x` | `1.000x` |
| `509` | `64755132389` | `64755132389` (`36`) | `62` (`0.000244`) | `R4-L3-BiGraySplitEven-IC` | `5/5` | `905512.6` | `975722` | `134158.2` | `141684.4` | `551733.8` | `183.6 -> 91.6` | `8` | `0.971x` | `0.810x` |
| `509` | `64755132389` | `64755132389` (`36`) | `62` (`0.000244`) | `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` | `5/5` | `899708.0` | `886388` | `238960.6` | `5697.4` | `582838.4` | `185.0 -> 97.0` | `8` | `1.069x` | `0.891x` |
| `1031` | `1226667617969` | `1226667617969` (`41`) | `98` (`0.000088`) | `Frozen-R3-FusedSplitEvenGray-IC` | `5/5` | `2635482.4` | `2683963` | `1199998.2` | `159893.2` | `1179260.6` | `178.4 -> 178.4` | `4` | `1.000x` | `0.685x` |
| `1031` | `1226667617969` | `1226667617969` (`41`) | `98` (`0.000088`) | `Frozen-R3-OddGray-BW4-IC` | `5/5` | `1862894.6` | `1837790` | `484395.0` | `2608.8` | `1287037.0` | `189.4 -> 189.4` | `4` | `1.460x` | `1.000x` |
| `1031` | `1226667617969` | `1226667617969` (`41`) | `98` (`0.000088`) | `R4-L3-BiGraySplitEven-IC` | `5/5` | `2668201.2` | `2717380` | `995651.2` | `159893.2` | `1416236.8` | `343.8 -> 156.0` | `8` | `0.988x` | `0.676x` |
| `1031` | `1226667617969` | `1226667617969` (`41`) | `98` (`0.000088`) | `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` | `5/5` | `2207742.2` | `2149048` | `484395.0` | `2608.8` | `1631884.6` | `347.4 -> 168.8` | `8` | `1.249x` | `0.855x` |

**Key Findings (`Track 1`)**:
- **2D Bi-Gray Split-Even Sieve (`R4-L3`) Harvest Savings**: Reusing outer $(i_1, i_2)$ differences across 3-bit Gray sign cubes (`0 fmul, 0 finv, 2 fadd`/FB point) $\times$ rank-1 shift-norm lines reduces Split-Even relation-harvesting FPM on **5/5** rungs (`202,634.0 -> 169,591.2` at `p = 83`; `260,939.4 -> 240,356.4` at `p = 131`; `554,470.4 -> 509,160.2` at `p = 257`; `214,269.6 -> 134,158.2` = **`1.597x` lower harvest FPM** at `p = 509`; `1,199,998.2 -> 995,651.2` = **`1.205x` lower harvest FPM** at `p = 1031`). [pcc:unverified]
- **End-to-End Wins & Honest `D_cap = 0` SGE vs `D_cap = 3` Trade-off**: Across `p in {83, 131, 257}` (where post-SGE core dimension $N_{\text{core}} \in [30.2, 60.4] < 64$ selects adaptive `b = 4`), `R4-L3-BiGraySplitEven-IC` beats `Frozen-R3-FusedSplitEvenGray-IC` by `1.145x..1.229x` and `R4-L4-OddGray-ZeroWalk-SGE-BW8-IC` sets the lowest total FPM across all 4 arms (`1.110x..1.232x` over `Frozen-R3-OddGray-BW4-IC`, `2.281x..3.086x` over `Frozen-R3-FusedSplitEvenGray-IC`). At `p in {509, 1031}`, retaining the full uncapped `D_cap = 0` LP multigraph (`343.8..347.4` raw columns compressed by Markowitz SGE to `156.0..168.8` columns for complete zero-walk LP coverage) crosses $N_{\text{core}} \ge 64$ into `b = 8` (`16x16` Matrix-BM dense generator cost), giving near-parity `0.971x..0.988x` (`R4-L3` vs `Frozen-R3-SplitEven`) and `0.855x..0.891x` (`R4-L4` vs `D_cap = 3` `b = 4` `Frozen-R3-OddGray`), while `R4-L4` beats `Frozen-R3-SplitEven` by `1.249x` at `p = 1031`. Section 5 (`Track 4A`) isolates the pure identical-matrix LA speedup (`2.638x` at `p = 1031`) when both solvers operate on the same `D_cap = 0` matrix. [pcc:unverified]

---

## 3. Track 2 — `R4-L1a` Pellet-AddChain Oracle & `R4-L1b` Scaled 2-/3-Prime Harvey `2s` Cyclic NTT Sweep (`19` Runs)

### 3A. `R4-L1a`: Division-Free Subresultant Pellet Jacobi + Addition-Chain Frobenius + Montgomery Batch `inv` (`9,216/9,216` Parity)

| $p$ | $\deg$ | Cands | Pellet Rejected (`%`) | Split Hits | Exact Parity | `R4-L1a` FPM/cand | `R4-L1a` `finv` | `Frozen-R1-CZ` FPM/cand | `Frozen-R1` `finv` | Speedup vs `Frozen-R1` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `257` | `2` | `1024` | `510` (`49.80%`) | `514` | `true` | `6.99` | `1` | `20.96` | `1020` | **`2.997x`** |
| `257` | `3` | `1024` | `501` (`48.93%`) | `171` | `true` | `67.15` | `172` | `117.60` | `1509` | **`1.751x`** |
| `257` | `4` | `1024` | `506` (`49.41%`) | `41` | `true` | `96.35` | `42` | `167.23` | `1192` | **`1.736x`** |
| `509` | `2` | `1024` | `476` (`46.48%`) | `548` | `true` | `7.04` | `1` | `20.99` | `1017` | **`2.980x`** |
| `509` | `3` | `1024` | `526` (`51.37%`) | `170` | `true` | `73.07` | `171` | `133.57` | `1511` | **`1.828x`** |
| `509` | `4` | `1024` | `488` (`47.66%`) | `37` | `true` | `113.38` | `38` | `186.97` | `1189` | **`1.649x`** |
| `1031` | `2` | `1024` | `510` (`49.80%`) | `514` | `true` | `7.01` | `1` | `20.99` | `1023` | **`2.996x`** |
| `1031` | `3` | `1024` | `480` (`46.88%`) | `168` | `true` | `86.23` | `169` | `142.27` | `1484` | **`1.650x`** |
| `1031` | `4` | `1024` | `515` (`50.29%`) | `27` | `true` | `120.45` | `28` | `191.75` | `1147` | **`1.592x`** |

### 3B. `R4-L1b`: Scaled 2-/3-Prime Harvey `2s` Cyclic NTT Remainder Tree (`10,240/10,240` 4-Way Parity)

Auxiliary NTT primes `[998244353, 1004535809, 469762049]`, all butterfly, pointwise, Newton-reciprocal, and Garner CRT multiplications charged honestly at `1 mul = 1 fmul`. [pcc:unverified]

| $p$ | $\|\mathcal{B}\|$ | Batch $M$ | NTT Primes | Cands | Pellet Non-Pos | `0LP` / `1LP` / `2LP` / `Quad-1LP` | 4-Way Parity | `R4-Harvey-2s-NTT` FPM/cand | `Frozen-R3-NTT` FPM/cand | `Frozen-R2-Schoolbook` FPM/cand | `R4-L1a-Pellet` FPM/cand | Speedup vs R2-Schoolbook | Speedup vs R3-NTT |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `2053` | `1024` | `256` | `2` | `1024` | `482` | `50 / 4 / 0 / 246` | `true` | `2900.18` | `3567.71` | `4960.64` | `256.86` | **`1.710x`** | **`1.230x`** |
| `2053` | `1024` | `512` | `2` | `1024` | `482` | `50 / 4 / 0 / 246` | `true` | `2900.18` | `3567.71` | `4960.64` | `256.86` | **`1.710x`** | **`1.230x`** |
| `2053` | `1024` | `1024` | `2` | `1024` | `482` | `50 / 4 / 0 / 246` | `true` | `2900.18` | `3567.71` | `4960.64` | `256.86` | **`1.710x`** | **`1.230x`** |
| `4099` | `2048` | `256` | `2` | `1024` | `515` | `45 / 1 / 0 / 263` | `true` | `4267.64` | `5219.94` | `9151.87` | `280.55` | **`2.144x`** | **`1.223x`** |
| `4099` | `2048` | `512` | `2` | `1024` | `515` | `45 / 1 / 0 / 263` | `true` | `3879.57` | `4957.71` | `9513.49` | `280.55` | **`2.452x`** | **`1.278x`** |
| `4099` | `2048` | `1024` | `2` | `1024` | `515` | `45 / 1 / 0 / 263` | `true` | `3879.57` | `4957.71` | `9513.49` | `280.55` | **`2.452x`** | **`1.278x`** |
| `8209` | `4096` | `256` | `2` | `1024` | `534` | `45 / 3 / 0 / 273` | `true` | `6005.92` | `7033.24` | `17628.07` | `303.79` | **`2.935x`** | **`1.171x`** |
| `8209` | `4096` | `512` | `2` | `1024` | `534` | `45 / 3 / 0 / 273` | `true` | `5420.49` | `6816.33` | `17991.79` | `303.79` | **`3.319x`** | **`1.258x`** |
| `8209` | `4096` | `1024` | `2` | `1024` | `534` | `45 / 3 / 0 / 273` | `true` | `4996.41` | `6528.48` | `18534.68` | `303.79` | **`3.710x`** | **`1.307x`** |
| `8209` | `2048` | `512` | `3` | `1024` | `546` | `0 / 14 / 18 / 64` | `true` | `5541.46` | `6759.37` | `9336.47` | `304.76` | **`1.685x`** | **`1.220x`** |

**Honest Per-Divisor vs Batch-Tree Baseline Finding**: While Harvey `2s` cyclic wrap-around Newton reciprocals + sibling-shared parent NTTs decisively beat both `Frozen-R3-NTT` (`1.171x..1.307x`) and `Frozen-R2-Schoolbook` (`1.685x..3.710x`) across all `10/10` cells, per-divisor `R4-L1a` Pellet-AddChain (`256.86..304.76 FPM/cand`) remains `11.29x..18.18x` lower-cost at degree $g = 4$ because $O(g^2 \log p)$ Frobenius + `~50%` zero-`fmul` Pellet rejection avoids the $\Theta(|\mathcal{B}| \log^2 |\mathcal{B}|)$ tree floor. [pcc:unverified]

---

## 4. Track 3 — `R4-L2` 2-Node Cremona Conic `deg 5 -> 3 -> 2` $\Phi_4$ 5-Rung Ladder (`75/75` Solves)

Each rung constructs an irreducible 2-nodal Recillas-Smith plane quintic $D'_4 \subset \mathbb{P}^2$ over a non-special depressed cubic $h(x) = x^3 + a x + b$ ($j(E_h) \notin \{0, 1728\}$), standardizes 2-node + 4-anchor projective triangles $[N_1 \mid N_2 \mid P_a]$, applies the zero-multiplication Cremona quadratic monomial permutation $\mathcal{C}_a$ (`deg 5 -> 3 -> 2`), and recovers `[d_hat] D_1 == D_2` on $\operatorname{Jac}(C_4)(\mathbb{F}_p)$ across $5$ disjoint target seeds per rung with `descent_jops = 0`. [pcc:unverified]

| $p$ | $j(E_h)$ | Nodes | $\#\operatorname{Jac}(C_4)$ | Prime $r$ (`bits`) | $\|\mathcal{B}_{\text{plane}}\|$ ($\|\mathcal{B}\|/\sqrt{r}$) | Single-Node `deg 3` Split Rate | Cremona 2-Node `deg 2` Split Rate | `deg 2` / `deg 3` Ratio | `deg 2` / $(1/120)$ Ratio | Cremona `deg 2` Rels | `R4-L2-Cremona` Median FPM | `Frozen-R3-SingleNode` Median FPM | `R4-L3-BiGray` Native Median FPM | Speedup vs `Frozen-R3-Phi4` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `131` | `79` | `2` | `297106778` | `6458843` (`23`) | `104` (`0.040922`) | `0.1756` | `0.4904` | `2.79x` | `58.84x` | `695` | `1305147` | `893709` | `488198` | `0.685x` |
| `181` | `126` | `2` | `1010929760` | `6318311` (`23`) | `133` (`0.052912`) | `0.1492` | `0.4499` | `3.02x` | `53.98x` | `840` | `2171781` | `1545316` | `759056` | `0.712x` |
| `257` | `98` | `2` | `4357583792` | `272348987` (`29`) | `200` (`0.012119`) | `0.1556` | `0.4878` | `3.13x` | `58.54x` | `1215` | `1779010` | `2501753` | `737280` | **`1.406x`** |
| `509` | `399` | `2` | `64598653536` | `10043323` (`24`) | `390` (`0.123063`) | `0.1473` | `0.4848` | `3.29x` | `58.18x` | `2365` | `4695719` | `7846512` | `1756262` | **`1.671x`** |
| `1031` | `562` | `2` | `1190509605540` | `6613942253` (`33`) | `865` (`0.010636`) | `0.1775` | `0.5227` | `2.95x` | `62.73x` | `4775` | `16786202` | `35483772` | `3058700` | **`2.114x`** |

**Key Findings (`Track 3`)**:
- Collapsing 2-node + 4-anchor conic intersections on $D'_4$ to degree $2$ achieves the theoretical $1/2! = 50\%$ quadratic smoothness ceiling (`44.99%..52.27%`), delivering a **`2.79x..3.29x` smoothness jump** over single-node `deg 3` lines and **`53.98x..62.73x`** over unpointed `1/120` lines. [pcc:unverified]
- End-to-end cold FPM crosses over `Frozen-R3-Phi4-Single-Node-IC` at `p = 257` (`1.406x`) and accelerates to **`1.671x` at `p = 509`** and **`2.114x` at `p = 1031`** (`35,483,772 -> 16,786,202` median FPM; honest `0.685x..0.712x` sub-crossover at `p in {131, 181}` where projective-triangle setup amortizes over small $|\mathcal{B}_{\text{plane}}| \le 133$), while native hyperelliptic `R4-L3-BiGraySplitEven-IC` (`3,058,700` median FPM at `p = 1031`) remains `5.49x` faster at $g = 4$ due to its ~`8.8x` smaller factor base. [pcc:unverified]

---

## 5. Track 4 — 4-Way Identical-Matrix LA Sweep & Unimodular-SGE Order-Free Multi-Target $K \in \{1, 4, 16, 32\}$ (`265/265` Solves)

### 5A. 4-Way Identical-Matrix Linear Algebra Sweep (`100%` Exact 4-Way FB Log Parity)

| $p$ | Raw `Cols x Rows` (`nnz`) | Post-SGE `Cols x Rows` | SGE Col Shrink | Adaptive `b` | `Scalar-b1` Passes (`FPM`) | `Frozen-R3-BW4` Passes (`FPM`) | `R4-DelayedBW8-Raw` Passes (`FPM`) | `R4-SGE+AdaptiveBW` Passes (`FPM`) | Pass Cut vs `R3-BW4` (`Scalar`) | LA FPM Speedup vs `R3-BW4` (`Scalar`) | 4-Way Parity |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `83` | `45 x 83` (`715`) | `36 x 71` | `20.00%` | `4` | `138` (`139975`) | `41` (`94747`) | `24` (`163323`) | `33` (`54659`) | **`1.242x`** (`4.182x`) | **`1.733x`** (`2.561x`) | `true` |
| `131` | `65 x 99` (`864`) | `41 x 73` | `36.92%` | `4` | `198` (`251418`) | `56` (`175202`) | `32` (`307263`) | `38` (`77835`) | **`1.474x`** (`5.211x`) | **`2.251x`** (`3.230x`) | `true` |
| `257` | `109 x 141` (`1250`) | `64 x 96` | `41.28%` | `8` | `330` (`628718`) | `89` (`442406`) | `48` (`727195`) | `30` (`280820`) | **`2.967x`** (`11.000x`) | **`1.575x`** (`2.239x`) | `true` |
| `509` | `194 x 223` (`1993`) | `101 x 129` | `47.94%` | `8` | `585` (`1830424`) | `153` (`1306278`) | `81` (`2120286`) | `45` (`639748`) | **`3.400x`** (`13.000x`) | **`2.042x`** (`2.861x`) | `true` |
| `1031` | `350 x 376` (`3373`) | `165 x 191` | **`52.86%`** | `8` | `1053` (`5670372`) | `270` (`4094383`) | `138` (`6433458`) | `69` (`1552172`) | **`3.913x`** (`15.261x`) | **`2.638x`** (`3.653x`) | `true` |

### 5B. Order-Free (`r = None`) Direct `[A_FB | B_LP]` Unimodular `+-1` SGE over $\mathbb{Z}$ + Multi-Target $K \in \{1, 4, 16, 32\}$ (`265/265` Verified)

| $p$ | $K$ | CRT-Certified Prime $r$ (`bits`) | $\|\mathcal{B}\|$ ($\|\mathcal{B}\|/\sqrt{r}$) | Unimodular $\mathbb{Z}$-SGE Cols (`Shrink`) | CRT Primes | Mod-$r$ SGE Cols (`b`) | Descent `JOPS` | Total Batch FPM | Amortized FPM / Target | Amortization vs $K = 1$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `83` | `1` | `17489341` (`25`) | `19` (`0.004543`) | `45 -> 35` (`22.22%`) | `4` | `36` (`4`) | `0` | `700087` | `700087.00` | `1.00x` |
| `83` | `4` | `17489341` (`25`) | `19` (`0.004543`) | `44 -> 30` (`31.82%`) | `4` | `31` (`4`) | `0` | `662479` | `165619.75` | `4.23x` |
| `83` | `16` | `17489341` (`25`) | `19` (`0.004543`) | `45 -> 35` (`22.22%`) | `4` | `36` (`4`) | `0` | `1166459` | `72903.69` | `9.60x` |
| `83` | `32` | `17489341` (`25`) | `19` (`0.004543`) | `45 -> 34` (`24.44%`) | `4` | `35` (`4`) | `0` | `1603671` | `50114.72` | **`13.97x`** |
| `131` | `1` | `5304077` (`23`) | `26` (`0.011289`) | `72 -> 40` (`44.44%`) | `5` | `40` (`4`) | `0` | `1141521` | `1141521.00` | `1.00x` |
| `131` | `4` | `5304077` (`23`) | `26` (`0.011289`) | `70 -> 42` (`40.00%`) | `5` | `43` (`4`) | `0` | `1354186` | `338546.50` | `3.37x` |
| `131` | `16` | `5304077` (`23`) | `26` (`0.011289`) | `72 -> 42` (`41.67%`) | `5` | `44` (`4`) | `0` | `1670492` | `104405.75` | `10.93x` |
| `131` | `32` | `5304077` (`23`) | `26` (`0.011289`) | `72 -> 38` (`47.22%`) | `5` | `40` (`4`) | `0` | `1932460` | `60389.38` | **`18.90x`** |
| `257` | `1` | `337149871` (`29`) | `40` (`0.002178`) | `112 -> 62` (`44.64%`) | `7` | `64` (`8`) | `0` | `4930541` | `4930541.00` | `1.00x` |
| `257` | `4` | `337149871` (`29`) | `40` (`0.002178`) | `116 -> 61` (`47.41%`) | `7` | `63` (`4`) | `0` | `4707147` | `1176786.75` | `4.19x` |
| `257` | `16` | `337149871` (`29`) | `40` (`0.002178`) | `111 -> 59` (`46.85%`) | `7` | `61` (`4`) | `0` | `4792661` | `299541.31` | `16.46x` |
| `257` | `32` | `337149871` (`29`) | `40` (`0.002178`) | `116 -> 60` (`48.28%`) | `7` | `61` (`4`) | `0` | `5476991` | `171155.97` | **`28.81x`** |
| `509` | `1` | `64755132389` (`36`) | `62` (`0.000244`) | `226 -> 102` (`54.87%`) | `10` | `102` (`8`) | `0` | `26728431` | `26728431.00` | `1.00x` |
| `509` | `4` | `64755132389` (`36`) | `62` (`0.000244`) | `227 -> 99` (`56.39%`) | `11` | `100` (`8`) | `0` | `28628247` | `7157061.75` | `3.73x` |
| `509` | `16` | `64755132389` (`36`) | `62` (`0.000244`) | `227 -> 101` (`55.51%`) | `10` | `99` (`8`) | `0` | `27818818` | `1738676.12` | `15.37x` |
| `509` | `32` | `64755132389` (`36`) | `62` (`0.000244`) | `234 -> 96` (`58.97%`) | `10` | `95` (`8`) | `0` | `25327277` | `791477.41` | **`33.77x`** |
| `1031` | `1` | `1226667617969` (`41`) | `64` (`0.000058`) | `446 -> 124` (`72.20%`) | `13` | `124` (`8`) | `0` | `64715325` | `64715325.00` | `1.00x` |
| `1031` | `4` | `1226667617969` (`41`) | `64` (`0.000058`) | `453 -> 136` (`69.98%`) | `13` | `133` (`8`) | `0` | `77355668` | `19338917.00` | `3.35x` |
| `1031` | `16` | `1226667617969` (`41`) | `64` (`0.000058`) | `436 -> 123` (`71.79%`) | `12` | `123` (`8`) | `0` | `60958344` | `3809896.50` | `16.99x` |
| `1031` | `32` | `1226667617969` (`41`) | `64` (`0.000058`) | `452 -> 121` (**`73.23%`**) | `12` | `121` (`8`) | `0` | `57800780` | **`1806274.38`** | **`35.83x`** |

**Key Findings (`Track 4B`)**:
- Direct integer `[A_FB | B_LP]` Unimodular `pivot in {+-1}` Markowitz SGE (`unimodular_sge_int`) compresses the integer relation matrix before Multi-Prime CRT by up to **`73.23%` (`452 -> 121` columns at `p = 1031`)** while preserving the exact integer determinant lattice. [pcc:unverified]
- At `p = 1031` (`41`-bit prime $r = 1{,}226{,}667{,}617{,}969$), amortizing the one-time order-discovery + factor-base kernel solve across $K = 32$ disjoint targets (`12` CRT primes on the $K = 32$ seed vs `13` CRT primes on the independent $K = 1$ seed) reaches **`1,806,274.38 FPM/target` (`35.83x` amortization vs $K = 1$)** — lower than even single-target Known-Order `Frozen-R3-OddGray-BW4-IC` (`1,837,790` median / `1,862,894.6` mean FPM) without any prior knowledge of $\#\operatorname{Jac}(C_4)$ or $r$. [pcc:unverified]

---

## 6. Track 5 — Controls, Negative Rejections, & Bitwise Determinism

- **Independent-Seed Paired A/A Control (`p = 131`, `5` pairs = `10` disjoint control solves)**: `R4-L3-BiGraySplitEven-IC` under independent solver seeds `Stream-Alpha` (`486,626` median FPM) vs `Stream-Beta` (`491,255` median FPM) yields **`alpha_over_beta_ratio = 0.9906`** (`0.94%` median spread, `descent_jops == 0`). [pcc:unverified]
- **Negative Controls (`5/5` rejected)**: Identity generator $D_1 = O$ (`3` arms) and composite / wrong subgroup orders $r_{\text{bad}} = r + 2$ (`2` arms) all return `None` without false positives. [pcc:unverified]
- **Bitwise Deterministic Replay**: Both in-process (`in_process_bitwise_replay_exact = true`) and cross-process `--out` JSON replay match [receipts/r4_genus4_campaign.json](receipts/r4_genus4_campaign.json) (`33,447` bytes) with **`0`-byte diff**. [pcc:unverified]
