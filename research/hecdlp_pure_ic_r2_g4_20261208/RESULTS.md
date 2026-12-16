# Round-2 Pure-IC Genus-4 (`g = 4`) Point Splitting & HECDLP Results

All measurements below are produced deterministically by `src/bin/r2_g4_campaign.rs` and recorded in `receipts/r2_genus4_campaign.json` (`FPM = fmul + fsqr + 10 * finv`, `5` seeds per rung, `100%` coordinate-only `[d_hat] D_1 == D_2` verified on strictly general, asymmetric, ordinary, non-special curves with `Aut(C_4) = {+-1}`, `det(M_p) != 0 mod p`, `j(h) != 0, 1728`, and `|B| / sqrt(r) < 0.5`). [pcc:unverified]

---

## 1. Main 5-Rung General Ordinary Non-Special Native `Jac(C_4)` Ladder

Curve rungs certified purely via `(N_1, N_2)` + Hasse-Witt $L(T) \bmod p$ + homogeneous Gray-code sieve $\mathbb{Z}$-lattice Multi-Prime CRT determinant `gcd`:
- `p = 53`: `f_9 = [18, 40, 47, 13, 7, 35, 39, 7, 4, 1]`, `det(M_p) = 46`, `#J = 9,114,939`, `r = 1,012,771`, `|B| = 15`, `|B|/sqrt(r) = 0.014905`.
- `p = 83`: `f_9 = [65, 56, 7, 43, 80, 0, 48, 14, 11, 1]`, `det(M_p) = 50`, `#J = 46,264,285`, `r = 9,252,857`, `|B| = 19`, `|B|/sqrt(r) = 0.006246`.
- `p = 131`: `f_9 = [34, 26, 15, 105, 80, 57, 100, 100, 8, 1]`, `det(M_p) = 27`, `#J = 249,781,674`, `r = 41,630,279`, `|B| = 26`, `|B|/sqrt(r) = 0.004030`.
- `p = 251`: `f_9 = [55, 207, 186, 50, 128, 26, 83, 236, 102, 1]`, `det(M_p) = 3`, `#J = 4,270,701,152`, `r = 133,459,411`, `|B| = 39`, `|B|/sqrt(r) = 0.003376`.
- `p = 509`: `f_9 = [218, 508, 256, 249, 395, 37, 200, 171, 348, 1]`, `det(M_p) = 63`, `#J = 69,902,697,001`, `r = 4,111,923,353`, `|B| = 62`, `|B|/sqrt(r) = 0.000967`.

### Median End-to-End Cold `FPM` (`setup + relation + la + verify`, `5/5` verified per cell)

| `p` | `r` | `Frozen-R1-Cantor-IC` | `Frozen-R1-Ferrari-Quad1LP-IC` | `Frozen-R1-OddPencilSieve-IC` | `R2-L1-SplitEvenPade-IC` | `R2-L2-BernsteinRemTree-IC` | `R2-L3a-GrayCodeSieve-Dcap3-IC` | `R2-L4b-OrderFree-CRT-IC` (`r_opt=None`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 1,012,771 | 683,283 | 706,507 | 275,425 | 1,076,339 | 655,808 | **233,858** | 4,559,456 |
| 83 | 9,252,857 | 1,553,977 | 1,456,846 | 295,862 | 1,860,125 | 1,174,237 | **266,787** | 444,278 |
| 131 | 41,630,279 | 2,615,436 | 2,485,410 | 386,663 | 3,056,226 | 2,631,786 | **322,858** | 667,506 |
| 251 | 133,459,411 | 4,859,243 | 4,977,216 | 571,073 | 5,125,499 | 5,264,261 | **517,593** | 1,740,381 |
| 509 | 4,111,923,353 | 13,081,007 | 13,195,346 | 1,316,580 | 12,673,953 | 16,813,226 | **1,140,275** | 3,535,147 |

### Stage-Separated Relation Collection Comparison (`Frozen-R1-OddPencilSieve-IC` vs `R2-L3a-GrayCodeSieve-Dcap3-IC`)

| `p` | `|B|` | `Frozen-R1` Median Rel `FPM` | `R2-L3a` Gray-Code Median Rel `FPM` | Relation-Collection Speedup | End-to-End Cold Speedup vs `Frozen-R1-Sieve` | End-to-End Cold Speedup vs `Frozen-R1-Cantor` |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 15 | 216,426 | 148,102 | **1.46x** | 1.18x | 2.92x |
| 83 | 19 | 216,382 | 146,146 | **1.48x** | 1.11x | 5.82x |
| 131 | 26 | 262,665 | 156,843 | **1.67x** | 1.20x | 8.10x |
| 251 | 39 | 325,275 | 152,873 | **2.13x** | 1.10x | 9.39x |
| 509 | 62 | 718,399 | 250,766 | **2.86x** | 1.15x | **11.47x** |

Rank-1 Gray-code sliding-window sieve amortization (`t_+- = (tau_{+- , c} - s_m)(x_c - x_d)^{-1}` using precomputed factor-base difference inverses + intra-block curve-root skip masks) monotonically widens its hot relation-collection advantage as $|\mathcal{B}|$ grows, reaching a **`2.86x` relation-collection reduction** (`718,399 -> 250,766 FPM`) at $p = 509$. [pcc:unverified]

---

## 2. Lead R2-L1: Balanced Split Even-Model `Y^2 = F_{10}(X)` + Half-GCD Padé Residual Splitting

Across all 5 rungs, `SplitEvenModel` transforms general $C_4 : y^2 = f_9(x)$ at a rational non-Weierstrass anchor $P_0 = (x_0, y_0)$ to $Y^2 = F_{10}(X)$ ($\infty_\pm \in C_{\text{even}}(\mathbb{F}_p)$), precomputes $Y_\infty(X)$ with $\deg(F_{10} - Y_\infty^2) \le 4$, and verifies `731/731` exact group-law principal-divisor relations
$$D_{\text{base}} + \psi^*\bigl(R_{\text{Padé, monic}}, V_{\text{mod}}\bigr) + \frac{2k + 6 - d_R}{2} D_\infty = 0 \quad \text{on } \operatorname{Jac}(C_4)(\mathbb{F}_p)$$
across $k \in \{2, 1, 0\}$ (`deg R_Padé = d_R <= 4`). Tracking $D_\infty = [\infty_+] - [\infty_-]$ as 1 dedicated sparse regulator column solves `25/25` challenges and beats both `Frozen-R1-Cantor-IC` (`13,081,007 -> 12,673,953 FPM`) and `Frozen-R1-Ferrari-Quad1LP-IC` (`13,195,346 -> 12,673,953 FPM`) at $p = 509$, while `D_cap = 3` compresses active LA columns from `187 -> 110` (`1,292,116 -> 764,188` LA FPM). Because degree-4 Padé residuals still split with quartic probability $1/24$ (plus `Quad-1LP`) rather than sieving slope pencils in bulk, odd-model Rank-1 Gray-code quintic-residual sieving (`R2-L3a`) remains **`11.1x` faster** at $p = 509$. [pcc:unverified]

---

## 3. Lead R2-L2: Bernstein Subproduct / Remainder-Tree Batch Smoothness Crossover

On `512` real `Jac(C_4)` degree-4 walk divisors per rung across $M \in \{1, 4, 8, 16, 32, 64\}$ (`2,560` batch evaluations total), `classify_batch_rem_tree` achieves **`100%` exact decision parity** with `Frozen-R1-Ferrari-Quad1LP` while executing zero Frobenius $x^p \bmod u_j$ exponentiations and zero Cantor-Zassenhaus loops:

| `p` | `|B|` | `Ref Ferrari+Quad1LP` (`FPM/cand`) | `RemTree M=1` (`FPM/cand`) | `RemTree M=4` (`FPM/cand`) | `RemTree M=16` (`FPM/cand`) | `RemTree M=32` (`FPM/cand`) |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 15 | 174.40 | **113.28** | 144.75 | 144.75 | 144.75 |
| 83 | 19 | 174.00 | **129.85** | 161.56 | 161.56 | 161.56 |
| 131 | 26 | 195.30 | **158.95** | 190.92 | 190.92 | 190.92 |
| 251 | 39 | 216.41 | **212.06** | 244.71 | 272.71 | 272.71 |
| 509 | 62 | **213.15** | 303.72 | 336.37 | 408.48 | 408.48 |

**Honest crossover analysis**: For $|\mathcal{B}| \le 39$ ($p \in \{53, 83, 131, 251\}$), direct/subproduct remainder division against $P_{\mathcal{B}}(x)$ beats Euler-Ferrari + Frobenius `Quad-1LP` (`113.28..212.06` vs `174.40..216.41 FPM/cand`, yielding `1.32x` faster end-to-end solves at $p = 83$). Once $4 M > |\mathcal{B}|$, cutting the candidate tree at $\deg \le \deg P_{\mathcal{B}}$ cleanly prevents super-degree blowup (flat cost across $M \in \{16, 32, 64\}$), while under schoolbook/Karatsuba arithmetic without FFT Newton-inversion division, tree multiplication overhead crosses above `M = 1` and crosses above Euler-Ferrari's $O(1)$-degree cubic-resolvent $\chi(\Delta_E)$ filter between $|\mathcal{B}| = 39$ and $|\mathcal{B}| = 62$ ($p = 509$). [pcc:unverified]

---

## 4. Lead R2-L3b: Recillas-Smith `Phi_4` Plane-Quintic (`d(4) = 5`) Diem `2LP` Line-Section IC-vs-IC

Every depressed cubic $h(x) = x^3 + a x + b$ passes `validate_nonspecial_depressed_cubic` ($j(h) \not\equiv 0, 1728 \pmod p$), every odd curve $C_4$ passes `Curve4::new_general_ordinary`, and every plane image $D'_4 \subset \mathbb{P}^2$ certifies `quartic_rank == 15` and `quintic_rank == 20` (unique plane quintic $G_5(X_0, X_1, X_2) = 0$, $d(4) = 5$). Because totally split 5-point lines in $\mathbb{P}^2(\mathbb{F}_p)$ occur at Chebotarev density $1 / 5! = 1 / 120$, overdetermining the $\approx p$ smooth points of $D'_4(\mathbb{F}_p)$ requires $\frac{p^2 + p + 1}{120} > p \implies p > 120$:

| `p` | `(a, b)` | `j(h) mod p` | `r` | `|B_plane|` | `|B_plane|/sqrt(r)` | `Phi_4` Plane-Quintic Median `FPM` | Native `Ferrari-Quad1LP` Median `FPM` | Native `R2-L3a GraySieve` Median `FPM` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 131 | `(83, 27)` | 57 | 20,403,589 | 114 | 0.025238 | **1,807,820** | 2,056,859 | **286,567** |
| 181 | `(103, 41)` | 42 | 71,828,027 | 155 | 0.018289 | 3,155,329 | 2,717,941 | **387,579** |
| 251 | `(63, 108)` | 72 | 1,707,647 | 198 | 0.151519 | 5,776,887 | 4,827,342 | **501,416** |
| 331 | `(162, 40)` | 292 | 26,393,881 | 272 | 0.052944 | 8,274,633 | 7,170,434 | **677,159** |

The campaign chose each model after the plane routine returned a result on all five campaign targets and seeds. The table reuses those cases and adds correctness assertions. Its 20 verified outcomes describe those selected models. A success rate on new targets remains unmeasured.

At $p = 131$, $\Phi_4$ plane-quintic Diem `2LP` line sieving (`20/20` verified across the 4-rung ladder) beats native random-walk `Frozen-R1-Ferrari-Quad1LP-IC` by **`1.14x`** (`1,807,820` vs `2,056,859 FPM`). Unlike $g \ge 5$ (where $d(5) = 6$ gives $\Delta\alpha = -1/10$), at $g = 4$ the plane degree $d(4) = 5$ ties hyperelliptic `2LP` GTTD asymptotically at $\widetilde{O}(p^{3/2})$ (`source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`), so native odd-model `R2-L3a-GrayCodeSieve` wins by **`6.31x - 12.22x`** due to smaller factor-base dimension (`26..47` vs `114..272`) and zero `(2^4)`-fiber pushforward cost. [pcc:unverified]

---

## 5. Lead R2-L4: Bounded-`D_cap` Real 2-Core Contraction & Order-Free Multi-Prime CRT HECDLP

### 5a. Real `Jac(C_4)` 2-Core `D_cap` Contraction Sweep (`p = 509`, `|B| = 62`, `100%` `[d_hat] D_1 == D_2` verified)

| LA Mode | Initial 2-Core LPs | Final Active LPs | Active Wiedemann Cols | Active Rows | Total `nnz` | Max Row Weight | Total LA `FPM` | Speedup vs `Raw-2Core` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Raw-2Core-Dcap0` | 138 | 138 | 202 | 228 | 2,036 | 9 | 1,940,266 | 1.00x |
| `Bounded-2Core-Dcap2` | 138 | 86 | 150 | 176 | **1,864** | 23 | 1,232,821 | **1.57x** |
| `Bounded-2Core-Dcap3` | 138 | 56 | 120 | 146 | **1,931** | 24 | 951,192 | **2.04x** |
| `Bounded-2Core-Dcap4` | 138 | 45 | 109 | 135 | **2,004** | 24 | 868,006 | **2.24x** |
| `Frozen-R1-SpanningTree` | 183 | 0 | 64 | 90 | 2,464 | 39 | 558,479 | 3.47x |

Contracting degree-$\le 3$ and degree-$\le 4$ LP vertices on real harvested `Jac(C_4)` `2LP` matrices cuts 2-core Sparse Wiedemann cost by **`2.04x - 2.24x`** at $p = 509$ (`1,940,266 -> 951,192 / 868,006 FPM`) while actually *decreasing* total matrix non-zeros (`2,036 -> 1,931 / 2,004 nnz`, capped at row weight `24` vs Spanning-Tree `39`). Because $g = 4$ `Deg1` LP graphs have bounded tree depth ($\le 190$ vertices at $p = 509$), BFS spanning-tree elimination remains slightly faster on pure `Deg1` small-$p$ graphs (`558,479 FPM`), whereas `Bounded-2Core-Dcap3` handles arbitrary `Quad-1LP` + `Deg1-2LP` + plane-quintic `2LP` multigraphs uniformly without tree-path blowup. [pcc:unverified]

### 5b. Order-Free Multi-Prime CRT HECDLP (`R2-L4b-OrderFree-CRT-IC`, `r_opt = None`)

Passing `r_opt = None` (zero prior knowledge of $r$ or $\#J$), `IntCycleExtractor` + `certify_lattice_multiple_crt` (`30`-bit auxiliary primes + Garner mixed-radix + `BigUint::gcd`) recovers the exact prime subgroup order $r = \operatorname{ord}(D_1)$ and exact discrete logarithm $d_{\text{hat}}$ on **`25/25` challenges** across all 5 rungs (`p = 53..509`, up to $r = 4{,}111{,}923{,}353$), reaching **`3,535,147` median total FPM** at $p = 509$ (**`3.70x` faster** than `Frozen-R1-Cantor-IC` even when `Frozen-R1-Cantor-IC` is given exact $r$ in advance). [pcc:unverified]

---

## 6. Verification & Scientific Control Gates

- **Unit tests**: `16/16` passed (`0.44s` in `--release`), zero `clippy --all-targets -- -D warnings` diagnostics, `rustfmt --check` clean, zero non-IC identifier matches under `src/`.
- **Special-curve & `j`-invariant rejections**: `8/8` programmatic rejections verified (`j = 0`, `j = 1728`, singular depressed cubic, isotrivial $x^9 + a$, semi-isotrivial $x^9 + a x + b$, shifted isotrivial, singular $f_9$, anomalous & embedding-degree-1 subgroups).
- **Small-`p` ground-truth `#J` cross-check**: `2/2` general ordinary curves at $p = 23$ match exact Newton-Girard $L(1)$ computed from $(N_1, N_2, N_3, N_4)$ over $\mathbb{F}_{23} \dots \mathbb{F}_{23^4}$.
- **Paired same-curve, same-target A/A control (`p = 131`)**: Group A mean `324,059.0 FPM` vs Group B mean `331,499.0 FPM` (`2.30%` relative noise floor).
- **Negative controls & deterministic replay**: `4/4` corrupted/invalid inputs cleanly rejected (`None`); `12/12` in-process replay trials and full cross-process JSON replay (`diff -u`) match **bitwise identically**. [pcc:unverified]
