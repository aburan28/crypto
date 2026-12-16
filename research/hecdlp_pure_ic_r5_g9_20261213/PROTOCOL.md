# Round-5 Genus-9 Pure Index Calculus Frontier Protocol (`hecdlp_pure_ic_r5_g9_20261213`)

## 1. Scientific Scope & Mandatory Pure-IC Policy

This crate implements the Round-5 pure-Rust genus-9 ($g = 9$) Pure Index Calculus (Pure-IC) campaign on strictly ordinary, asymmetric, non-special curves over prime fields $\mathbb{F}_p$, advancing over frozen Round-1 (`PR #6931`), Round-2 (`PR #7423`), Round-3 (`PR #7593`), and Round-4 (`PR #8108`) Index Calculus baselines [pcc:unverified].

### Hard Policy Invariants (Enforced Programmatically)
1. **Strictly Ordinary Non-Special Curves Only**:
   - Hyperelliptic targets $C_9/\mathbb{F}_p: y^2 = f_{19}(x)$ must pass `HypCurve9::try_new_ordinary_asymmetric`: squarefree monic degree-19, non-isotrivial (`f(x) != x^{19} + c`, `f(x) != x^{19} + c x`), non-palindromic, asymmetric (`Aut(C_9) = {\pm 1}`), and full Cartier-Manin rank $9$ (`cartier_manin_rank_g9 == 9`, strictly ordinary) [pcc:unverified].
   - Non-hyperelliptic $\Phi_9$ plane-octic covers $D'_9/\mathbb{F}_p$ (`d(9) = \lceil 18/3 \rceil + 2 = 8`) must satisfy `validate_non_special_cubic_cover`: cubic cover $h(x) = x^3 + ax + b$ has $\Delta = -4a^3 - 27b^2 \not\equiv 0 \pmod p$ and elliptic $j$-invariant $j(h) \not\equiv 0, 1728 \pmod p$, plus ordinary Cartier-Manin rank $9$ on the isogenous hyperelliptic partner $C_9$ [pcc:unverified].
   - Subgroup orders must pass `validate_order_and_subgroup`: prime subgroup order $r > 3$, non-anomalous ($r \ne p$, $\#J \ne p^9$), embedding degree $k > 12$ ($p^m \not\equiv 1 \pmod r$ for $1 \le m \le 12$), and strict sub-square-root factor-base bound $4|\mathcal{B}|^2 < r$ (`|B|/sqrt(r) < 0.50`) [pcc:unverified].
2. **Pure Index Calculus Only (Zero Non-IC Subroutines)**:
   - Zero Pollard $\rho$, kangaroo ($\lambda$), Shanks BSGS, MITM, Pohlig-Hellman, or generic collision-walk algorithms anywhere in `src/` [pcc:unverified].
   - Every solver entry point (`solve`, `solve_standalone_fast_km_j_d9_dlp`, `solve_r4_order_free_multi_target_descent`) is strictly coordinate-only: it receives only public curve/divisor inputs and never receives or reads the planted secret scalar $d$, verifying $[\hat{d}] D_1 = D_2$ directly on `Jac(C_9)` or `FastKmJac9` (`J(D'_9)`) before returning [pcc:unverified].
3. **Zero-Dependency Pure Rust**:
   - `edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]` in `Cargo.toml`, zero Python/Sage/C/shell solver scripts [pcc:unverified].

## 2. Prior Art & Knowledge Base Provenance

- KB `catalog.sqlite`:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases and plane-model index calculus)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic curve index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree and summation-polynomial bounds)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Lab notes and prior rounds:
  - `crypto:src/cryptanalysis/genus_ladder.rs`
  - `workspace:docs/notes/higher-genus-20261121/README.md`
  - `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 plane-octic degree $d(9) = 8$, $\Delta\alpha = -1/9$)
  - Round-1 (`PR #6931`), Round-2 (`PR #7423`), Round-3 (`PR #7593`), and Round-4 (`PR #8108`) pure-IC genus-9 suites.

## 3. Round-5 Experimental Design

### Part A: `R5-L2` Pre-Factored Minimal-$d_0 = 19$ `FastKmJac9` & Multi-Prime Standalone `J(D'_9)(F_p)` DLP Ladder
- **Pre-Factored `FastKmJac9` (`src/fast_km_jac9.rs`)**: Constructs minimal-degree $d_0 = 2g + 1 = 19$ Khuri-Makdisi spaces (`dim(V_1, V_2, V_3) = (11, 30, 49)`) using compact `CompactRref` Sherman-Morrison pivot swaps on vanishing support columns (`O(m r f)` instead of dense `O(r^2 n)` re-factorization), sparse transposed basis tables (`v1_va_sp`, `v1_vb_sp`, `v2_eval_sp`, `v3_va_sp`, `v3_vb_sp`), incremental rank-stop echelon elimination, signed-flip scalar multiplication (`1` `add_flip` per doubling), and projective-slope `inv_table` upper-triangle bucket sieving (`1` `fp.mul` per pair) [pcc:unverified].
- **Group-Op Parity & Speedup**: Head-to-head comparison of `FastKmJac9` vs frozen Round-4 `KhuriMakdisiJac9` on identical `d_0 = 19` curve (`p = 59`, `curve_seed = 87`), checking exact group-class parity on `add`, `double`, and `scalar_mul(5)` [pcc:unverified].
- **2-Hit 12-Node Adjoint Quartic Bucketing**: Evaluates $H^0(\mathbb{P}^2, \mathcal{I}_\Sigma(4))$ (`dim = 3`) across `p in {59, 101, 151, 251}` (`64` anchors each), counting degree-5 (2-hit), degree-4 (3-hit), degree-$\le 3$ (4+-hit), and tetragonal degree-4 fiber buckets [pcc:unverified].
- **Multi-Prime Standalone `J(D'_9)(F_p)` DLP Ladder**: Live coordinate-only `[d_hat] W_D1 == W_D2` solves directly on `FastKmJac9` across 4 primes `p in {59, 73, 101, 139}` (up to `65`-bit `#J` and `50`-bit prime `r`), including true Order-Free (`r = None`) prime-order recovery at `p = 59` via unimodular $\mathbb{Z}$-SGE + CRT Wiedemann determinant GCD, with zero `C_9` fallback and zero fake gauge rows [pcc:unverified].

### Part B: `R5-L3 / R5-L4` 6-Rung Hyperelliptic Scaling Ladder (`p = 19..53`) & `D_cap = 4` Ablation
- **Sign-Split `+-1` Zero-Mul CSR Delayed-Reduction `b = 8` Block Wiedemann (`src/signsplit_bw8.rs`)**: Splits `+1`, `-1`, and heavy coefficients in both CSR and transpose-CSR (`0` modular multiplications on unit entries), uses sparse `{+1, -1}` Coppersmith left projections (`0 la_mul`), caches Pass-1 Krylov vectors to eliminate Pass-2 `SpMV` recomputation, applies `16 x 16` Beckermann-Labahn right $\sigma$-basis (`b = 8`, adaptive `b = 4` for `N < 64`), and raises unimodular `+-1` Markowitz SGE to `(weight <= 10, fill <= 10, merged <= 34)` [pcc:unverified].
- **6-Rung Head-to-Head Ladder**: Compares `Frozen-R3-OddPencilSieve-IC`, `Frozen-R4-BiGray-MarkowitzSGE-BW8-IC`, and `R5-L3-BiGray-SGE-SignSplitBW8-IC` across `p in {19, 23, 29, 37, 47, 53}` (extending to `52`-bit `#Jac` / `45`-bit prime `r` at `p = 53`), fitting 6-rung OLS log-log exponents vs $p$ and vs $\#J$ [pcc:unverified].
- **Identical-Matrix `D_cap = 4` Ablation**: Compares `R5-L4-SignSplit-BW8-Dcap4-IC` vs `Frozen-R4-BiGray-SGE-BW8-Dcap4-IC` on identical active-column matrices across `p in {19, 23, 29, 37}` [pcc:unverified].

### Part C: `R5-L4` Order-Free (`r = None`) Unimodular-SGE Multi-Target CRT (`K = 1, 4, 16, 32`)
- Disjoint target slices `[0..1]`, `[1..5]`, `[5..21]`, `[21..53]` (`53` disjoint targets) at `p = 19` (`r = 5,337,377`), certifying exact subgroup order recovery and multi-target amortization [pcc:unverified].

### Part D: Controls, Negative Tests & Determinism
- Paired independent-seed A/A control at `p = 19` (`seeds 101..=102` vs `201..=202`), deterministic replay (`seed = 307`), `3/3` negative solver controls (`off-curve`, `composite r`, `non-subgroup`), `5/5` policy guard rejections (`j = 0`, `j = 1728`, `isotrivial`, `anomalous`, `4|B|^2 >= r`), and full cross-process bitwise `--out` JSON replay (`0`-byte diff) [pcc:unverified].

## 4. Exact Cost Accounting

All operations are counted deterministically via `OpCounter`:
`FPM = fmul + fsqr + 10 * finv + la_mul + 10 * la_inv`,
where multi-limb `U256` linear-algebra operations are weighted by `(ceil(bits(r)/64))^2` [pcc:unverified]. Every disjoint DLP solve in the campaign is accounted once in top-level `solve_accounting` (`disjoint_known_order_solves + disjoint_order_free_solves + disjoint_control_solves == total_disjoint_dlp_solves`), separate from `non_dlp_benchmark_runs` [pcc:unverified].
