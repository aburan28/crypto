# Summation Polynomial Degree-of-Regularity (`d_reg`) Optimization Atlas (`2026-12-03`)

## 1. Executive Summary & Soundness Audit

This report documents the complete Summation Polynomial Solving-Degree (`d_reg` / $D_{\text{F4}}$ / $W_{\text{F4}}$) Optimization Campaign across prime-field algebraic towers, direct PKM Semaev decomposition trees, odd- and even-characteristic Weil-descent systems, safe-prime / diagonal-deflated / small-digit factor bases, and Phase 3 sparse weighted-F4 / high-arity / extension-field frontiers `[pcc:unverified]`.

Across all campaign tracks (**A–E, F1, F2**), **`3,417` machine-readable solver receipts** were executed, with **`1,267 / 1,267` (`100.0%`)** completed SAT runs replayed as exact elliptic-curve point sums $\sum_{i=1}^m s_i P_i = R$ on $E(\mathbb{F}_p)$, $E(\mathbb{F}_{p^n})$, or $E(\mathbb{F}_{2^n})$ (`unsound_or_corrupted_witnesses = 0`), **`452 / 452`** bit-exact leading-monomial matches against `msolve`, and bit-exact weighted Gröbner-basis matches against `libsingular:std` `[pcc:unverified]`.

| Track | Scope | Executed Receipts `[pcc:unverified]` | SAT Curve-Checked `[pcc:unverified]` | Peak RSS `[pcc:unverified]` | Receipt Digest (`SHA-256`) `[pcc:unverified]` |
| :--- | :--- | ---: | ---: | ---: | :--- |
| **A** | Prime-field RR towers (`Kummer`, `Dickson`, `Vélu`, $m \in \{2..7\}, t \in \{2..6\}$) | `851` | `318 / 318` | `9,446.0 MB` | `b55fd8b8b1a4b787db9a2b48b74ebd7ebb361878bb26c502aaaa26a5443e7934` |
| **B** | Direct PKM Semaev trees, special-$j$ closure, `RootSlopeQuad`, `r4_wp_full` | `835` (`403` B1 + `432` B2) | `273 / 273` (`452` `msolve` LM) | `6,716.9 MiB` | `fdae1d93a1a7c1b7e7a53c84d931c8e8080f2ffcfaa6f2a0abb72dcdb9398c0f` |
| **C** | Extension-field Gaudry / JV ($\mathbb{F}_{p^n}$) & binary Weil descent ($\mathbb{F}_{2^{m\ell}}$) | `299` (`64` C1 + `181` C2 + `54` C3) | `154 / 154` | `< 4,096 MiB` | `282b320ca90e4d29497f2007fc5e3cb5cc7f3a389d090ea045bcb582175ce05f` |
| **D** | Safe-prime preimage/pullback, diagonal deflation, small-digit bases | `696` (`258` D1 + `260` D2 + `178` D3) | `297 / 297` | `5,282.4 MiB` | `ea5133f381f415be05eaf3ce86439d53f7111e78a160a52794023b62df547b53` |
| **E** | High-$t$ ($t \le 12$) Laurent + Radix-4 + weighted pole-tower synthesis | `483` | `177 / 177` | `14,471.6 MB` | `1ca79c9e010b1c9147b4db274686dd2fb4967cacaf342c0929b0be12809f8f3b` |
| **F1** | Sparse-bitset + dead-basis GC weighted F4 (`t <= 14`, `(3,7)`, `(5,4)`) | `105` | `28 / 28` | `7,668.7 MiB` | `21b6124b429e43e3833a10239da4f172e72d9c92537f798e71d0e38c8de0aecf` |
| **F2** | Direct PKM (`(6,2)`, `(5,3)`, `(6,3)`, `(8,2)`) & `Gaudry n=5` / Binary $n \le 32$ | `148` (`90` PKM + `58` EXT) | `20 / 20` (`202` witnesses) | `7,824.2 MiB` | `a375a358858cd9c09c80bfe4c9f9ba80fef49a987b2df6b2f59b8c8f07f4080e` |
| **Total** | **Global Campaign Atlas (`A–E + F1 + F2`)** | **`3,417`** | **`1,267 / 1,267`** | `14,471.6 MB` | `all_laws_verified = true` `[pcc:unverified]` |

Upstream pure-Rust builders, solvers, and deterministic unit tests for the prime-field discoveries (including F1's 16-bit `u16` exponent lane + two-level `SparseAcc` + `pair_refcnt` dead-basis GC weighted F4 engine) live in `src/cryptanalysis/f4_fp_tower_rootslope.rs` and `src/cryptanalysis/rr_laurent_tower.rs` `[pcc:unverified]`.

---

## 2. Regime I — Prime-Field Kummer, Dickson, & Vélu Riemann–Roch Towers (Tracks A, E, & F1)

### 2.1 Exact Unweighted Solving-Degree Laws (`RR_Laurent_MitM`, `RR_Laurent_Radix4_MitM`, `RR_Cayley_Veluized`)

In the forward Riemann–Roch model (`RR_Pruned_Exact`), the divisor polynomial $\prod_{i=1}^m (X - x_i) = X^m - s_1 X^{m-1} + \dots + (-1)^m s_m$ has top elementary symmetric term $s_m = x_1 \cdots x_m$ of degree $m$, forcing unweighted $D_{\text{F4}} = 5$ at `(m = 4, t = 3)` and `(m = 5, t = 3)` `[pcc:unverified]`. Three exact algebraic constructions eliminate this bottleneck `[pcc:unverified]`:

1. **Laurent Meet-in-the-Middle (`RR_Laurent_MitM`)**: Splitting the $2^t$-degree tower relation into balanced positive/negative powers ($W(X) \equiv X^{-d_-} \pmod{M_c(X)}$, $\alpha^{2^t} W(X)^2 \equiv X^{d_+} \pmod{M_c(X)}$) eliminates the degree-$m$ product bottleneck so the unweighted solving degree at `(4, 3)` and `(5, 3)` drops **`5 -> 4`** (confirmed identically by `msolve`), and at `(2, 5)` and `(2, 6)` unweighted $D_{\text{F4}}$ stays pinned at **`3`** (vs `4` forward) `[pcc:unverified]`.
2. **Laurent + Radix-4 Hybrid (`RR_Laurent_Radix4_MitM`)**: Pairing two tower steps into quadratic Horner carry chain variables alongside the bidirectional Laurent split yields the first **strict `+1` unit-slope staircase** $D_{\text{F4}}(4, t) = 3, 4, 5$ across $t = 2, 3, 4$, and shifts the high-$t$ Radix-4 unweighted staircase down by `-1` at every step up to $t = 12$ (`|V| = 4{,}096`) on $p = 16{,}801{,}793$ `[pcc:unverified]`.
3. **Cayley Véluized Fractional-Linear Pullback (`RR_Cayley_Veluized`)**: Möbius conjugation ($z_\ell = (y_\ell + \beta_\ell)/(y_\ell - \beta_\ell)$ for Kummer, $z_\ell = (y_\ell + 2)/(y_\ell - 2)$ for Dickson) sends the rational 2-torsion / branch locus to $\infty$ without division by zero at $x_i = 0$, dropping **both Kummer and Dickson** `(4, 3)` and `(5, 3)` from **`5 -> 4`** `[pcc:unverified]`.
4. **2-Torsion Target Reduction ($y_R = 0$)**: When the target $R = (x_R, 0) \in E[2]$ has $y_R = 0$, the vertical/tangent Riemann–Roch section factors down to degree $m$, dropping even forward `RR_Pruned_Exact` from **`4 -> 3`** across $m = 2, t = 3..6$ `[pcc:unverified]`.

| Cell `(m, t)` | `|V| = 2^t` | `RR_Pruned_Exact` $D_{\text{F4}}$ `[pcc:unverified]` | `RR_Radix4_Quad` $D_{\text{F4}}$ `[pcc:unverified]` | `RR_Laurent_Radix4_MitM` $D_{\text{F4}}$ `[pcc:unverified]` | `RR_Cayley_Veluized` (Dickson) $D_{\text{F4}}$ `[pcc:unverified]` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `(2, 5..6)` | `32..64` | `4` (`3` if $y_R=0$) | `4..5` | **`3`** | `3` |
| `(2, 7..8)` | `128..256` | `5` | `6` | **`4`** | — |
| `(2, 9..10)` | `512..1024` | `6` | `7` | **`5`** | — |
| `(2, 11..12)` | `2048..4096` | — | `8` | **`6`** | — |
| `(3, 4)` | `16` | `4` | `4` | **`4`** (`2,653` vs `7,058` cols) | `4` |
| `(3, 5)` | `32` | `5` | `5` | **`4`** | `4` |
| `(4, 2)` | `4` | `4` | `4` | **`3`** | `4` |
| `(4, 3)` | `8` | `5` | `5` | **`4`** (`6,713` vs `13,805` cols) | **`4`** (`9,151` vs `25,388` cols) |
| `(4, 4)` | `16` | `6` | **`5`** | **`5`** (`35,442` vs `117,120` cols) | `5` |
| `(5, 3)` | `8` | `5` | `5` | **`4`** | **`4`** |
| `(6, 3)` / `(7, 3)` | `8` | **`5`** | `5` | `5` | `5` |

### 2.2 Weighted Pole-Tower Synthesis (`W_RR_PoleTower_Exact` & `W_Exp_12_Pow2`)

Assigning exact pole-order weights (`W_RR_PoleTower_Exact`: $w(c_j) = \text{pole}_j$, $w(m_r) = 2(m - r)$, $w(P^{(\ell)}_r) = 2^{\ell+1} - 2r$, $w(h_{j,d}) = 2^{j+1} - 2d$) and exponential tower weights (`W_Exp_12_Pow2`: $w(c)=1, w(m)=2, w(P^{(\ell)}, h_\ell)=2^\ell$) aligns the F4 staircase with the Kummer pole filtration `[pcc:unverified]`:

- **$m = 2$ Exact Closed-Form Linear-Width Law through $t = 14$ (`|V| = 16,384`)**: Under `RR_Radix4_Quad + W_RR_PoleTower_Exact`, productive degree stays locked at **`D_new = 3` (SAT) / `2` (UNSAT)** with exact matrix dimensions $\text{max\_cols}(2, t) = 4 \cdot 2^t + 7$, $\text{max\_rows}(2, t) = 2 \cdot 2^t + 10$ ($t \ge 11$), $\text{max\_free}(2, t) = 2 \cdot 2^t - 1$, and $\text{max\_pivot\_nnz}(2, t) = 4 \cdot 2^t - 3$, solving `(2, 12)` in **`3.47s`** (`145.7 MiB` RSS), `(2, 13)` in **`14.38s`** (`543.0 MiB` RSS), and `(2, 14)` (`|V| = 16,384`) in **`61.70s` SAT / `62.84s` UNSAT** (`2,086.1 MiB` RSS) with exact `4.00x`/step $O(|V_t|^2)$ field-operation scaling `[pcc:unverified]`.
- **$m = 3, 4, 5$ Weighted Frontier Compression**: With F1's sparse-bitset weighted F4 engine, `(3, 5)` solves in **`0.21s`** (`19.2 MiB` RSS), `(3, 6)` (`|V| = 64`) solves in **`5.48s`** (`58.2 MiB` RSS, `48,825 x 49,846`), `(3, 7)` (`|V| = 128`) solves in **`178.4s` SAT / `174.5s` UNSAT** (`321.0 MiB` RSS at flat `48,825 x 49,846`), `(4, 4)` compresses from `117,120` unweighted columns to **`3,339` columns** (`1.45–1.59s`), and `(5, 4)` (`|V| = 16`) solves in **`158.0–171.5s`** via `RR_Laurent_Radix4_MitM + W_Exp_12_Pow2` (`D_w = 22, D_new = 10`, `31,033 x 42,119`) `[pcc:unverified]`.

---

## 3. Regime II — Direct PKM Semaev Decomposition Trees (Tracks B & F2)

Full details of the `835`-receipt Track B special-$j$ closure appear in [`../special_j_solving_degree_20261202/CLOSURE_REPORT_20261203.md`](../special_j_solving_degree_20261202/CLOSURE_REPORT_20261203.md) and `src/cryptanalysis/f4_fp_tower_rootslope.rs`, extended by `90` high-arity receipts in Track F2 `[pcc:unverified]`:

- **Special-$j$ Closure (`KILL`) & $m = 2$ Tangent Law (`CONFIRMED`)**: The `7 -> 6` drop on $j = 0$ at `(4, 3)` under `CH` (`0.996x` UNSAT muladds) closes at `(4, 4)`, `(4, 5)`, `(5, 3)`, and `(6, 2)`, and generic `G0` is `5.26x` faster than `J0` at `(4, 4)` under `BAL + r4_wp_full` (`9.54s` vs `46.96s`) `[pcc:unverified]`. At $m = 2$, $3x_R^2 + a = 0$ annihilates $\det M = -2g^6(3x_R^2 + a)$, dropping `ffd: 4 -> 3` across $t = 2..8$ and `D: 5 -> 4` on `J0_Tangent` at `(2, 6)` (`2.58x–7.65x` fewer muladds) `[pcc:unverified]`.
- **`RootSlopeQuad` + Balanced PKM Topologies + `r4_wp_full`**: Replacing degree-4 root $S_3(u_L, u_R, x_R) = 0$ by shifted chord-slope quadratics $q_1 = \tilde{u}_L + \tilde{u}_R - \lambda^2 + 3x_R = 0$, $q_2 = \tilde{u}_L\tilde{u}_R - 2y_R\lambda - (3x_R^2 + a) = 0$ (`3` free variables) drops unweighted $D_{\text{F4}}$ by `-1` across `(3, 3)` (`6 -> 5`), `(4, 2)` (`6 -> 5`), `(4, 3)` (`7 -> 6`), `(5, 2)` (`7 -> 6`), and `(8, 2)` (`8 -> 7`), while `BAL` / `BAL_RootSlopeQuad + r4_wp_full` yields **`84.1x` UNSAT / `131.9x` SAT** speedup at `(4, 3)` (`0.18s`) and **`14.4x`** at `(4, 4)` (`9.54s`, `D_w: 20 -> 19`) `[pcc:unverified]`.
- **`(6, 2)` Leaf-Degree Theorem & `(8, 2)` Symmetric Spine Theorem (Track F2)**: On 3-leaf $S_4$ cherries at `(6, 2)`, Radix-2 `BAL_S4_3plus3_RootSlope + r2_dp` (`D = 10`, `3.60s` UNSAT / `34.31s` SAT, `19.11B` muladds) beats Radix-4 `r4_wp_full` (`D = 13`, `54.95s` UNSAT / `56.64s` SAT, `22.6x` more muladds) because $y_{i,0}^2 = y_{i,1}$ absorbs $S_4$'s individual degree-4 leaf powers $x_i^2, x_i^3$ to degree `2`, while `Vieta3 + r2_wp_full` quotients SAT roots **`10x` (`60 -> 6`)** and shrinks UNSAT width to `8,905–10,027` columns `[pcc:unverified]`. At `(8, 2)`, symmetric `(3+1)+(3+1)` `BAL_S4x2_4plus4_RootSlope` pairs each $S_4$ output with a tower-bounded leaf rather than another free variable, eliminating `max_dense` blowup across `120s` (`24,565 x 36,261` in `1.62 GiB` RSS) `[pcc:unverified]`.

---

## 4. Regime III — Extension-Field Weil Descent over $\mathbb{F}_{p^n}$ & $\mathbb{F}_{2^{m\ell}}$ (Tracks C & F2)

### 4.1 Odd-Characteristic Gaudry ($m = n$) & Joux–Vitse ($m = n - 1$) over $\mathbb{F}_{p^n}$

Across `245` Track C receipts plus `34` Track F2 odd-characteristic frontier receipts, optimal encoding bifurcates sharply by rational 2-torsion availability `[pcc:unverified]`:

1. **Generic Curves (No Rational 2-Torsion)**: Weil-restricting the Riemann–Roch pole-order basis (`RR_Elim`) slashes unweighted $D_{\text{F4}}$ on Gaudry $n = 4$ from `28..30` (`Classical_Coord`) down to **`13`** and on JV $n = 4$ from `7` to **`6`**, whereas `Classical_SymS` ($n$ symmetric variables vs $3n$ in `RR_Elim`) wins wall-clock at $n \ge 4$ (`1.0s` vs `29s` on Gaudry $n = 4$) `[pcc:unverified]`.
2. **Curves with Rational 2-Torsion (`2T_Dm` & `Klein_V4`)**: One rational 2-torsion point (`2T_Dm + w = (2, ..., 2, 1)`) accelerates Gaudry $n = 4$ by **`38x`** `[pcc:unverified]`. With full rational $E[2](\mathbb{F}_{p^n}) \cong V_4$ (`Klein_V4`) and intrinsic weights `w = (2, ..., 2, 1, 1)`, effective degree drops to **`D_eff = 6.5`** on Gaudry $n = 4$, **`D_eff = 4.0`** on JV $n = 5$, solves **JV $n = 6$ in `1.68s`**, and on **Gaudry $n = 5$** shrinks F4 matrices **`3.31x x 2.05x`** (`11,330 x 15,417 -> 3,428 x 7,514`), cuts exact `muladds` **`4.48x`** (`19.40B -> 4.33B`), and solves in **`2.75s` on 1 thread** (`3.80x` faster than unweighted F4) `[pcc:unverified]`.

### 4.2 Binary Extension Fields $\mathbb{F}_{2^{m\ell}}$ ($m \in \{3, 4\}, \ell \in \{3..8\}, n \le 32$)

Across `54` Track C receipts plus `24` Track F2 binary frontier receipts, characteristic-2 Frobenius linearity yields $\ell$-constant solving degree `[pcc:unverified]`:

1. **Direct Binary Tree Topology Inversion**: At $m = 4, \ell = 3$ ($n = 12$), left-comb `Bin_CH` is **`5.2x` faster** than `Bin_CAT_CHERRY` because binary $S_3(x_1, x_2, x_3) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 + x_1 x_2 x_3 + b_6$ has pure-Frobenius leading squares `[pcc:unverified]`.
2. **Torsion-Free `Bin_RR_Proj` / `Bin_RR_Elim` vs Artin–Schreier `Bin_2T_AS_Sym` up to $n = 32$**: `Bin_RR_Proj` holds **`D_F4 = 3`** through $n = 16$ (`7.5x` faster than `Bin_Mono_Sym`, `1,900x` faster than `Bin_CH` at $m = 3, \ell = 6, n = 18$), and upfront $\mathbb{F}_2$-Gaussian elimination (`Bin_RR_Elim`) discovers **$6\ell - 1$ free linear equations** (cutting `12\ell -> 6\ell + 1` variables via double-endpoint linearity at both $X_r \to \infty$ and $X_r = 0$, `1.15x–1.35x` faster at $n = 16, 20`) `[pcc:unverified]`. With an Artin–Schreier 2-torsion quotient, **`Bin_2T_AS_Sym` holds `D_F4 = 4` strictly constant across $\ell = 4..8$ ($n = 16 \to 32$)**, solving **$n = 24$ in `1.37–2.92s`**, **$n = 28$ in `6.39s`**, and **$n = 32$ ($E/\mathbb{F}_{2^{32}}$) in `11.31s` SAT / `11.67s` UNSAT** (`49,110 x 45,818`, `408 MiB` RSS) `[pcc:unverified]`.

---

## 5. Regime IV — Safe-Prime Pullback, Diagonal Deflation, & Small-Digit Bases (Track D)

Across `696` receipts (`258` D1 + `260` D2 + `178` D3, `297 / 297` SAT curve witnesses verified), Track D resolves three prime-field non-tower regimes `[pcc:unverified]`:

1. **Safe-Prime Compositional Preimage Towers vs Flat Vieta/RR (`D1`)**: Synthetic degree-2 rational pullbacks (`Pullback_PreimgDeg2_RR`) achieve minimum unweighted solving degree **`D_F4 = 3..4`** and `Comp_RR_PureQuad` achieves `D_F4 = 4..6`, whereas **`Flat_Vieta` ($m$ variables) and `Flat_RR` ($2m - 1$ variables) are `10x–100x` faster** in wall-clock and F4 muladds `[pcc:unverified]`.
2. **Diagonal Deflation & Cross-Diagonal Immunity (`D2`)**: `Rab_Guard` ($u(x_a - x_b) - 1 = 0$) inflates $D_{\text{F4}}$ by `+1..+3`; `SymPair_DivDiff` strips adjacent diagonals cleanly at $m = 2$ (`ffd: 4 -> 3` on tangent targets) while leaking cross-diagonals ($x_1 = x_3$) for $m \ge 3$; and **`Full_Vieta` / `S_RR`** give **zero cross-diagonal leakage at zero degree penalty** `[pcc:unverified]`.
3. **Small-Digit Prime Bases (`D3`, $s \in \{1, 2, 3\}, m \in \{3..8\}$)**: Monolithic Semaev satisfies **`D_F4^Mono(m, s) = m s + 1`** across all tested $(m, s)$; pairwise disjoint slot $x$-sets guarantee generic quotient dimension **`qdim = 1`**; sub-arity `RR_Digit` drops $s = 1$ binary-slot solving degree strictly below $m$ (`D(6, 1) = 5`, `D(7, 1) = 6`, `D(3, 3) = 5` vs `10`); `RR_Digit_SlotProdC` ($m - 1$ variables) runs **`5x–90x` faster** for $m \le 6$ (`1.30s` at `(4, 3)`), and balanced `Chain_BAL` at `(8, 1)` runs **`2.68x` faster** than `CH` `[pcc:unverified]`.

---

## 6. Phase 3 Frontier Breakthroughs (Tracks F1 & F2, `253` Receipts)

### 6.1 Track F1 — Sparse-Bitset `O(nnz)` + Dead-Basis GC Weighted F4 (`105` Receipts, `28 / 28` SAT Verified)

Upgrading the weighted F4 engine (`src/cryptanalysis/rr_laurent_tower.rs`) with `16-bit u16` exponent lanes (`< 65,536`), `u32` weighted/unweighted degrees, a two-level 64-bit `SparseAcc` `trailing_zeros()` accumulator, CSR sparse Schur-complement pivots (eliminating Track E's `90,000` `n_free` cap), and `CompactBasisPoly` + `pair_refcnt` dead-basis garbage collection accelerated Track E's weighted benchmarks by **`6.8x–7.8x`** while cutting peak RSS by **`31.6x–117x`** (`(2, 12)`: `4,612 -> 145.7 MiB`, `3.47s`; `(3, 6)`: `6,826 -> 58.2 MiB`, `5.48s`) and unlocked four previously unsolved prime-field RR frontier cells `[pcc:unverified]`:

| Frontier Cell `(m, t)` | Prime $p$ | Winning Formulation | `D_wF4 (D_new)` `[pcc:unverified]` | Peak Matrix (`rows x cols`) `[pcc:unverified]` | Schur `free` (`pnnz`) `[pcc:unverified]` | Wall (`SAT / UNSAT`) `[pcc:unverified]` | Peak RSS `[pcc:unverified]` |
| :--- | ---: | :--- | :---: | :---: | :---: | :---: | ---: |
| **`(2, 13)`** (`\|V\| = 8,192`) | `133,857,281` | `RR_Radix4_Quad + W_RR_PoleTower_Exact` | `16,384 (3/2)` | **`16,394 x 32,775`** (`4*2^13+7`) | `16,383` (`32,765`) | **`14.38s / 14.96s`** | `543.0 MiB` |
| **`(2, 14)`** (`\|V\| = 16,384`) | `133,857,281` | `RR_Radix4_Quad + W_RR_PoleTower_Exact` | `32,768 (3/2)` | **`32,778 x 65,543`** (`4*2^14+7`) | `32,767` (`65,533`) | **`61.70s / 62.84s`** | `2,086.1 MiB` |
| **`(3, 6)`** (`\|V\| = 64`) | `65,537` | `RR_Radix4_Quad + W_RR_PoleTower_Exact` | `128 (3/2)` | **`48,825 x 49,846`** | `4,154` (`16,303`) | **`5.48s / 5.45s`** | **`58.2 MiB`** |
| **`(3, 6)`** (`\|V\| = 64`) | `16,801,793` | `RR_Laurent_Radix4_MitM + W_RR_PoleTower_Exact` | `82 (3/2)` | `50,869 x 53,599` | `5,336` (`243,090`) | **`52.29s / 53.58s`** | `1,594.1 MiB` |
| **`(3, 7)`** (`\|V\| = 128`) | `16,801,793` | `RR_Radix4_Quad + W_RR_PoleTower_Exact` | `256 (3/2)` | **`48,825 x 49,846`** *(flat!)* | `16,506` (`65,391`) | **`178.36s / 174.47s`** | **`321.0 MiB`** |
| **`(5, 4)`** (`\|V\| = 16`) | `65,537` | **`RR_Laurent_Radix4_MitM + W_Exp_12_Pow2`** | **`22 (10/10)`** | **`31,033 x 42,119`** | `12,026` (`21.32M`) | **`166.45s / 163.72s`** | `7,142.9 MiB` |
| **`(5, 4)`** (`\|V\| = 16`) | `16,801,793` | **`RR_Laurent_Radix4_MitM + W_Exp_12_Pow2`** | **`22 (10/10)`** | **`31,033 x 42,119`** | `12,026` (`21.32M`) | **`157.96s / 171.52s`** | `7,078.5 MiB` |

At `(5, 4)`, forward `RR_Radix4_Quad + W_Exp_12_Pow2` requires `D_w >= 24` (`> 180s`), whereas bidirectional `RR_Laurent_Radix4_MitM + W_Exp_12_Pow2` caps weighted regularity at **`D_w = 22` (`D_new = 10`)** with integer-for-integer prime invariance across $p = 65{,}537$ and $p = 16{,}801{,}793$ `[pcc:unverified]`. Beyond `(5, 4)`, removing the `90,000`-column dense guard exposed exact Schur fill-in diagnostics (`350B–502B` sparse ops in `180s` under `< 7.7 GiB` RSS) at `(6, 4)` (`9,441 x 50,109`, `free = 47,834`), `(7, 4)` (`16,800 x 60,881` in `Laurent_MitM + W_Exp_12_Pow2`), and `(4, 5)` (`17,176 x 21,040` in `HornerQuad + PoleTower`, `free = 17,581`) `[pcc:unverified]`.

### 6.2 Track F2 — Direct PKM High-Arity & Extension/Binary Frontier (`148` Receipts, `202` Curve Witnesses Verified)

| Frontier Target | Winning Formulation | Degree (`D` / `D_eff`) `[pcc:unverified]` | Peak Matrix (`rows x cols`) `[pcc:unverified]` | Exact Ops / Density `[pcc:unverified]` | Wall (`SAT / UNSAT`) `[pcc:unverified]` | Key Structural Law `[pcc:unverified]` |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Binary $E/\mathbb{F}_{2^{28}}$** ($m=4, \ell=7$) | **`Bin_2T_AS_Sym`** (`28` vars) | **`D_F4 = 4`** | `29,559 x 27,024` | `7.95M` nnz | **`6.39s / 6.10s`** (`339 MiB`) | $\ell$-constant `D_F4 = 4` (`O(\ell^{4\omega})`) `[pcc:unverified]` |
| **Binary $E/\mathbb{F}_{2^{32}}$** ($m=4, \ell=8$) | **`Bin_2T_AS_Sym`** (`32` vars) | **`D_F4 = 4`** | **`49,110 x 45,818`** | `16.10M` nnz | **`11.31s / 11.67s`** (`408 MiB`) | Full 32-bit binary Weil-descent solve `[pcc:unverified]` |
| **Binary $E/\mathbb{F}_{2^{4\ell}}$** (torsion-free) | **`Bin_RR_Elim`** (`6\ell + 1` vars) | `D_F4 = 3..4` | `54,443 x 36,380` ($n=20$) | `6\ell - 1` lin eqs | `1.31s` ($n=16$), `31.2s` ($n=20$) | Double-endpoint Frobenius linearity ($X_r = \infty, 0$) `[pcc:unverified]` |
| **Odd-Char `Gaudry n = 5`** ($E/\mathbb{F}_{p^5}$) | **`Klein_V4 + w = (2,2,2,1,1)`** | **`D_w = 35` (`D_eff = 17.5`)** | **`3,428 x 7,514`** | **`4.33B` muladds** (`4.48x` cut) | **`2.75s / 2.85–3.16s`** *(1 thr)* | `3.31x x 2.05x` matrix & `3.61x` GB shrink `[pcc:unverified]` |
| **Direct PKM `(6, 2)`** ($p \approx 2^{31}$) | **`BAL_S4_3plus3_RootSlope + r2_dp`** | **`D = 10`** (vs `13` in `r4`) | `6,478 x 14,786` (UNSAT) | **`19.11B` / `21.95B`** muladds | **`34.31s` SAT / `3.60s` UNSAT** | $S_4$ degree-4 leaf $x_i^2 \mapsto y_{i,1}$ absorption `[pcc:unverified]` |
| **Direct PKM `(6, 2)` Quotient** | **`BAL_S4_3plus3_Vieta3_RootSlope + r2_wp`** | `D_w = 18` | **`6,453 x 8,905`** (`J0`) | `24.0B–24.6B` muladds | `74.25s` SAT / `29.41s` UNSAT | `10x` (`60 -> 6`) $S_3 \times S_3$ root quotient `[pcc:unverified]` |
| **Direct PKM `(8, 2)` Spine** | **`BAL_S4x2_4plus4_RootSlope + r2_dp`** | `D = 10` (in `120s`) | **`24,565 x 36,261`** | `304.8B`–`584.0B` muladds | `1.62 GiB` RSS (no `max_dense`!) | Symmetric `(3+1)+(3+1)` leaf-bounded spine `[pcc:unverified]` |

---

## 7. Global Practitioner Decision Table

| Operational Regime | Best Setting for **Minimum Unweighted $D_{\text{F4}}$** `[pcc:unverified]` | Best Setting for **Minimum Weighted Cost & Fastest Wall-Clock** `[pcc:unverified]` |
| :--- | :--- | :--- |
| **I. Prime-Field Towers** ($E/\mathbb{F}_p$, $\|V\| = 2^t$) | **`RR_Laurent_Radix4_MitM`** (`(2, t<=6): 3`, `(3, t<=5): 4`, `(4, t=2..4): 3,4,5`, `(5,3): 4`) / **`RR_Cayley_Veluized`** (Dickson `(4,3),(5,3): 4`) / **`RR_Pruned_Exact`** ($m=6,7$: `5`) | **`RR_Radix4_Quad + W_RR_PoleTower_Exact`** ($m=2, t\le 14$: `D_new=3`, exact `4\|V\|+7` cols, `(2,12)` `3.47s`, `(2,14)` `61.7s`; `(3,6)` `5.48s` / `58 MiB`, `(3,7)` `178.4s` / `321 MiB`); **`RR_Radix4_Quad + W_Exp_12_Pow2`** (`(4,4)` `1.45s`, `3,339` cols); **`RR_Laurent_Radix4_MitM + W_Exp_12_Pow2`** (`(5,4)` `158.0s`, `D_w=22`) |
| **II. Direct PKM Semaev Trees** ($E/\mathbb{F}_p$, $\pm P_i$ bundle) | **`BAL_RootSlopeQuad`** ($m=3,4,5,8$: `-1` drop, e.g. `(3,3),(4,2): 6->5`, `(4,3): 7->6`, `(8,2): 8->7`) + `J0_Tangent` at $m=2$ (`(2,6): 5->4`) | **$m=3,4$**: **`BAL` / `BAL_RootSlopeQuad + r4_wp_full`** (`(4,3)` `0.18s`; `(4,4)` `9.54s`, `D_w=19`). **$m=6$**: **`BAL_S4_3plus3_RootSlope + r2_dp`** (`(6,2)` `3.60s` UNSAT / `34.31s` SAT, `D=10`; `+ Vieta3 + r2_wp_full` `10x` root quotient, `8,905` cols). **$m=8$**: **`BAL_S4x2_4plus4_RootSlope`** (`24,565 x 36,261`, zero `max_dense` blowup) |
| **IIIa. Odd-Char Extension $\mathbb{F}_{p^n}$** (Gaudry / JV) | **No 2-torsion**: **`RR_Elim`** (`Gaudry n=4: 13`, `JV n=4: 6`). **1 2-torsion**: **`2T_Dm`** (`15` / `9`). **Full $E[2]$**: **`Klein_V4`** (`JV n=3: 1`, `Gaudry n=4: 7`, `JV n=5: 5`, `Gaudry n=5: 18`, `JV n=6: 11`) | **No 2-torsion ($n \ge 4$)**: `Classical_SymS` (`1.0s` vs `29s` `RR_Elim`). **1 2-torsion**: **`2T_Dm + w=(2,...,2,1)`** (`38x` faster at $n=4$). **Full $E[2]$**: **`Klein_V4 + w=(2,...,2,1,1)`** (`Gaudry n=5` **`2.75s` 1-thread**, `4.33B` muladds, `3,428 x 7,514`; `JV n=6` `1.68s`) |
| **IIIb. Binary Extension $\mathbb{F}_{2^{m\ell}}$** | **`Bin_RR_Proj` / `Bin_RR_Elim`** (`D_F4 = 3` through $n=16$; `4` at $n=20$, $6\ell-1$ free linear eqs) & **`Bin_2T_AS_Sym`** (`D_F4 = 3` at $m=3$; **`D_F4 = 4` constant across $\ell = 4..8$, $n = 16..32$**) | **No 2-torsion**: **`Bin_RR_Elim` / `Bin_RR_Proj`** (`1.27s` at $n=16$, `30.7s` at $n=20$; `1,900x` vs `Bin_CH` at $n=18$). **With 2-torsion**: **`Bin_2T_AS_Sym`** (`n=24` `1.37–2.92s`, **`n=28` `6.39s`**, **`n=32` `11.31s` in `408 MiB` RSS**) |
| **IV. Safe-Prime / Deflated / Small-Digit** | **Safe prime**: `Pullback_PreimgDeg2_RR` (`D=3..4`). **Deflation**: `S_RR` / `Full_Vieta` (`0` cross-diagonal leak). **Digits ($s\in\{1..3\}$)**: **`RR_Digit`** (`D(6,1)=5, D(7,1)=6`, `D(3,3)=5`) | **Safe prime**: **`Flat_Vieta` / `Flat_RR`** (`10x–100x` faster than preimage towers). **Digits**: **`RR_Digit_SlotProdC` ($m-1$ vars)** for $m \le 6$ (`5x–90x` faster, `1.30s` at `(4,3)`) & **`Chain_BAL`** at $s=1, m=7,8$ (`2.68x` faster than `CH`) |
