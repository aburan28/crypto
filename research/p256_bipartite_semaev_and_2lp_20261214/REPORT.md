# NIST P-256 Round-5 Pure Index Calculus: 24-Theorem Lean 4.36.0 Bipartite Semaev & Signed 2-LP Proofs, Direct-Leaf & Streamed Multi-Prime NTT Resultants (`|V| = 32, 56` on P-256; `|V| = 64` on M31), & `28..29`-Bit Cold Solves

**Module:** `src/cryptanalysis/bipartite_2lp_directleaf_streamed_ic.rs` [pcc:unverified]
**Formal Package:** `research/p256_bipartite_semaev_and_2lp_20261214/lean/` (`P256BipartiteSemaevAnd2LP`, `leanprover/lean4:v4.36.0`, zero external dependencies, `24` primary exported theorems / `4` zero-axiom `[]` theorems / `206` kernel-audited declarations, `0` `sorryAx` `[lean-checked: 0 sorryAx]`; `123` primary / `805` audited cumulative across Rounds 1–5) [pcc:unverified]
**Research Directory:** `research/p256_bipartite_semaev_and_2lp_20261214/` [pcc:unverified]

---

## 1. Scope & Mandatory Ordinary Non-Special Pure-IC Enforcement

Every target curve $E/\mathbb{F}_p$ and every scaled prime-field (`16..29`-bit and Mersenne-31) or 256-bit NIST P-256 (`secp256r1`) instance in `cryptanalysis::bipartite_2lp_directleaf_streamed_ic` enforces strict ordinary non-special curve invariants (`j != 0, 1728`) and pure algebraic Index Calculus rules programmatically before execution [pcc:unverified]:

1. **Programmatic Ordinary Non-Special Curve Gates (`DirectLeafCurveFp::new_ordinary_checked`, `CurveFp::new_checked`, & `CurveP256::nist_p256_checked`):**
   - Rejects singular curves ($\Delta(E) \equiv 0 \pmod p$) and special CM invariants $j(E) \equiv 0 \pmod p$ or $j(E) \equiv 1728 \pmod p$ [pcc:unverified].
   - Rejects curves 2- or 3-isogenous over $\mathbb{F}_p$ to $j \in \{0, 1728\}$ via factored classical modular polynomials $\Phi_2(j, \{0, 1728\}) \not\equiv 0 \pmod p$ and $\Phi_3(j, \{0, 1728\}) \not\equiv 0 \pmod p$, and rejects all-degree $\mathbb{F}_p$-isogenous instances via Tate's Frobenius discriminant test $4p - t_E^2 \notin \square \cup 3\square$ [pcc:unverified].
   - Rejects supersingular ($t_E \equiv 0 \pmod p$), anomalous ($\#E(\mathbb{F}_p) = p$), composite-order, and low-embedding-degree MOV ($p^k \equiv 1 \pmod n$ for $1 \le k \le 64$) curves, counting small-prime group orders up to `29` bits via `O(p)` finite-difference quadratic-residue bitsets (`QrBitsetTable`) [pcc:unverified].
   - Enforces the strict sub-square-root algebraic factor-base bound $|\mathcal{B}^{\pm}| < 0.45\sqrt{n} = o(n^{1/2})$ (including $|\mathcal{B}^{\pm} \cup \mathcal{L}^{\pm}| < 0.45\sqrt{n}$ on 2-LP runs) on every Pure-IC solve [pcc:unverified].
2. **100% Pure Index Calculus Architecture (`[x]G = Q` Verified, `#![forbid(unsafe_code)]`):**
   - Point decomposition uses strictly algebraic elimination (`DirectLeafResultantEngine` with `FrozenR4NttHalfGcd`, `DirectLeafUncappedNtt`, and `DirectLeafModCappedNtt`; `StreamedMultiRadixResultantEngine` with `StreamedChunkDirectLeafNtt`; and `BiSym_RR_Bipartite` pole-weighted F4 + `CSE_CompressedConeSLP` Constructive Nullstellensatz replay), and linear algebra + blinded target descent execute over prime $\mathbb{F}_n$ via signed `2`-core cycle elimination (`reduce_signed_2lp_graph_mod_n`) + Preconditioned Sparse Scalar Wiedemann + Berlekamp–Massey (`sparse_wiedemann_solve_mod_n`) using pure algebraic index calculus throughout [pcc:unverified].

---

## 2. Track 1 (`R5_3`): Zero-Dependency 24-Theorem Lean 4.36.0 Package (`P256BipartiteSemaevAnd2LP`)

Audited via `AxiomAudit.lean`, `leanchecker --fresh P256BipartiteSemaevAnd2LP`, and `tools/lean/AuditAxioms.lean` (`206` kernel-audited declarations, `3,953` lines, `0` `sorry`/`admit`/`native_decide`/custom axioms; `4` primary theorems depend on `[]` zero foundational axioms `[lean-checked: 0 sorryAx]`) [pcc:unverified]:

1. **`P256BipartiteSemaevAnd2LP/ExplicitSemaevAndHomomorphicResultant.lean` (`8` primary theorems):**
   - `semaev_s3_full_symmetry_and_biquadratic_degree`: full $S_3$ permutation symmetry of $S_3(X_1, X_2, X_3)$ and exact quadratic expansion in $X_3$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `semaev_s3_chord_product_universal_identity`: universal `CommRing` factorization of $(X_1 - X_2)^2 S_3(X_1, X_2, X_3)$ into conjugate Weierstrass chord numerators whenever $y_i^2 = x_i^3 + A x_i + B$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `semaev_s3_iff_signed_chord_addition_integral_domain`: over any `IntegralDomain`, for distinct $x_1 \neq x_2$ on $E$, $S_3(x_1, x_2, x_3) = 0$ iff $x_3$ equals the chord addition abscissa for $(y_1, y_2)$ or $(y_1, -y_2)$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `semaev_s3_unconditional_dilation_nondeg_a_ne_zero`: univariate dilation polynomial $P(u) = S_3(u^2 x_1, u^2 x_2, u^2 x_3)$ satisfies $P(0) = A^2 \neq 0$ and $\deg P \le 12$, unconditionally discharging $m = 3, A \neq 0$ `DilationNondeg` ($\le 12$ bad dilations) without $\overline{\mathbb{F}_p(u)}$ hypotheses `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `semaev_s4_sylvester_resultant_soundness_and_symmetry`: constructive $2 \times 2$ Sylvester determinant $S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_U(S_3(x_1, x_2, U), S_3(x_3, x_4, U))$ vanishing under a shared intermediate abscissa $u$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `homomorphic_leaf_zero_scan_iff_common_factor`: $(\exists \ell, C_L(\sigma_\ell) = 0) \iff \neg\operatorname{IsCoprime}(M_L, C_L)$ with exact root-locus equality $\{\ell \mid c_\ell = 0\} = \{\ell \mid (S_L - \sigma_\ell) \mid C_L\}$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `chunked_product_remainder_multiplicativity`: $((\prod_b P_b) \bmod M_L) = ((\prod_b (P_b \bmod M_L)) \bmod M_L)$ and multiplicative leaf evaluation across streamed chunks `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `modulus_capped_top_fold_preserves_leaf_remainders`: replacing $(G_0 G_1)$ by $((G_0 \bmod M_L)(G_1 \bmod M_L) \bmod M_L)$ preserves every leaf remainder modulo $(S_L - \sigma_\ell)$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
2. **`P256BipartiteSemaevAnd2LP/BipartiteMultiRadixAnd2LPCycleSoundness.lean` (`8` primary theorems):**
   - `bipartite_disjoint_fiber_dedup_strict_gain`: disjoint bipartite $V_L, V_R$ ($|V_L| = |V_R| = v$) eliminate cross-half duplicates with $2\binom{v}{3}^2 > \binom{2v}{6}$ for $v \ge 7$ (`320/231` at $v = 7$, `1568/1001` at $v = 8$) `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `bipartite_equal_budget_subtree_degree_collapse`: $\binom{2v}{2} > 2\binom{v}{2}$ and $\binom{2v}{3} > 4\binom{v}{3}$ for $v \ge 2$ (`> 8x` subtree modulus degree reduction) `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `asymmetric_odd_arity_3_2_p256_balance_and_gain`: `[]`-axiom certificate of $(14, 28)$ and $(16, 32)$ asymmetric $3 + 2$ degree balance (`364` vs `378`; `137,592 > 2,002`) `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `bipartite_signed_rows_no_parity_hyperplane_mod_odd_prime`: elliptic point negation destroys bipartite $(1, \dots, 1; -1, \dots, -1)$ kernel parity degeneracy modulo odd prime $n$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `two_lp_left_kernel_eliminates_large_primes_soundness`: left annihilator $w^T A_L \equiv 0 \pmod n$ projects $A_B s_B + A_L s_L \equiv c$ onto $(w^T A_B) s_B \equiv w^T c \pmod n$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `signed_two_edge_and_even_cycle_elimination_constructive`: explicit weights eliminating parallel 2-LP collisions and arbitrary even signed cycles `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `signed_odd_cycle_two_invertible_anchor_elimination`: two odd signed cycles connected by a path eliminate all $\mathcal{L}$-coordinates when $2$ is invertible `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `two_core_peeling_preserves_l_kernel_and_backsub`: degree-1 $\mathcal{L}$-leaf peeling preserves $\mathcal{L}$-elimination rank and uniquely back-substitutes peeled $s_L$ unknowns `[lean-checked: 0 sorryAx]` [pcc:unverified].
3. **`P256BipartiteSemaevAnd2LP/DenseResultantExponentBarrierAnd28BitGuards.lean` (`8` primary theorems):**
   - `dense_even_arity_resultant_pure_ic_exponent_law`, `dense_even_arity_strictly_decreasing_yet_above_half`, and `sublinear_eliminant_necessary_for_subhalf_and_cuberoot`: exact $\mathbb{Q}$-arithmetic proofs that dense $\tilde{O}(|V|^k)$ even-arity $m = 2k$ resultants balance at $|V| = n^{1/(2k-1)}$ with Pure-IC exponent $k/(2k-1) = 1/2 + 1/(4k-2) > 1/2$ (`2/3, 3/5, 4/7, 5/9`), requiring sublinear per-query eliminant exponent $\gamma < k - 1$ for $< 1/2$ and $\gamma \le (k - 2)/2$ ($m \ge 6$) for $\le 1/3$ `[lean-checked: 0 sorryAx]` [pcc:unverified].
   - `asymmetric_odd_arity_2lp_wiedemann_dimension_reduction`, `p256_v32_v56_v112_bipartite_and_streamed_guards` (`[]`), `m31_depth6_v64_ordinary_and_fb_gate_guard` (`[]`), `p256_congruence_28bit_pure_ic_gate_margin` (`[]`), and `round5_unified_pure_ic_formal_synthesis` `[lean-checked: 0 sorryAx]` [pcc:unverified].

---

## 3. Tracks 2 & 3 (`R5_1` & `R5_2`): Two-Pass Direct-Leaf & Streamed NTT Resultants (`|V| = 32, 56` on P-256; `|V| = 64` on M31), `28..29`-Bit Cold Pure-IC, & `BiSym_RR_Bipartite` Certifications

Across `390` Round-5 receipts (`209` in `R5_1` + `181` in `R5_2`; `73 / 73` primary + `14 / 14` paired baseline = `87 / 87` completed cold `[x]G = Q` solves; `529 / 529` cumulative primary solves across Rounds 1–5) [pcc:unverified]:

| Domain & Configuration | $(\deg M_L, \deg G_R)$ | `StreamedChunk_DirectLeaf` (`peak_ntt / buf`) | `DirectLeaf_Uncapped` / `ModCapped` | `Frozen_R4` / `CSE_Cone` Baseline | Key Ratio |
| :--- | :---: | ---: | ---: | ---: | :---: |
| `Real P-256 V=32 Radix_(4,8), m=6` | `(4,960, 39,680)` | `653.60 ms` (`32,768 / 5.94 MiB`) | `474.78 ms` | `1,175.37 ms` (`12.30 s` SAT) | `2.48x` UNSAT / `25.1x` SAT [pcc:unverified] |
| `Real P-256 V=56 Radix_(8,7), m=6` | `(27,720, 221,760)` | `3.951 s` (`131,072 / 26.0 MiB`) | `2.810 s` (`51.2 MiB`) | `> 25.0 s` Stage-0 cap | `2.0x` smaller NTT workspace [pcc:unverified] |
| `Real P-256 Bipartite 28+28, m=6` | `(3,276, 26,208)` | `341.78 ms` (`16,384 / 3.20 MiB`) | `249.17 ms` | `609.79 ms` (`914.78 ms` SAT) | `11.6x` limb-ops < single `V=56` [pcc:unverified] |
| `Real P-256 Bipartite 32+32, m=6` | `(4,960, 39,680)` | `653.08 ms` (`32,768 / 5.94 MiB`) | `472.42 ms` | `1,169.67 ms` (`1.77 s` SAT) | `128` signed P-256 lifts [pcc:unverified] |
| `M31 V=64 (t=6, m=6)` | `(41,664, 333,312)` | `1,100.17 ms` (`262,144 / 11.0 MiB`) | `776.09 ms` (`21.7 MiB`) | unreached (`t=5` in R4) | `q(5->6) = 11.97x` (`alpha=3.582`) [pcc:unverified] |
| `Cold Pure-IC 28b 16+16, m=6` | `p = 268,433,983` | — | `3.104 s` (`2.519B` `eq_muls`) | `4.979 s` (`16B+32L, m=5`) | `[x]G = Q` (`|B^+-|=64 < 7373`) [pcc:unverified] |
| `Cold Pure-IC 29b 16+16, m=6` | `p = 536,866,399` | — | `4.551 s` (`3.696B` `eq_muls`) | `13.166 s` (`14B+56L, m=5`) | `[x]G = Q` (`|B^+-|=64 < 10427`) [pcc:unverified] |
| `Real P-256 8+8, m=4 Head-to-Head` | `(28, 112)` | `0.3494 ms` (`15,152` `limb_eq256`) | — | `6,379.63 ms` (`245.40M` `BiSym_Cone`) | `16,196x` limb-ops / `18,259x` wall [pcc:unverified] |

---

## 4. Reproduction Commands

```bash
CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2 cargo test --release --lib \
  cryptanalysis::bipartite_2lp_directleaf_streamed_ic
(cd research/p256_bipartite_semaev_and_2lp_20261214/lean && \
  lake build && lake env lean AxiomAudit.lean && \
  lake env leanchecker --fresh P256BipartiteSemaevAnd2LP && \
  lake env lean --run ../../../tools/lean/AuditAxioms.lean -- P256BipartiteSemaevAnd2LP && \
  rm -rf .lake lake-manifest.json)
```
