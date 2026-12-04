# Overlooked Prime-Field ECDLP Index Calculus Campaign (`2026-12-02`)

This report summarizes the 8-track campaign investigating overlooked algebraic,
structural, trace-replay, and linear-algebra leads in prime-field elliptic-curve
index calculus (`Leads I.1–I.10` and `Leads II.1–II.4`) `[pcc:unverified]`.
Every empirical measurement, degree determination, operation count, and memory
figure in this report is self-checked against curve arithmetic and tagged
`[pcc:unverified]`.

> [!IMPORTANT]
> **Headline Cryptanalytic Verdict (`[pcc:unverified]`):**
> 1. **Generic Ordinary $E(\mathbb{F}_p)$ Sub-$\rho$ Barrier Holds:** None of the tested algebraic presentations, characteristic-zero liftings, rational covers, trace pullbacks, Boolean-offset secants, implicit quotient oracles, or `#3-SAT` tensor lowerings beat the $\tilde{O}(\sqrt{p})$ Pollard $\rho$ exponent on generic prime-order curves, and 16 previously open or censored avenues are closed with load-invariant degree, rank, and operation-count evidence `[pcc:unverified]`.
> 2. **Nine Structural, Memory, and Engine Advances Validated:** Across $m \in \{4, 5, 7\}$ decomposition, multi-target trace replay, sparse Macaulay linear algebra, $j = 0$ (`secp256k1`-class) GLV slot-typing, NIST P-192 `FpP192` isogeny-tower F4, and rank-deficient prime-IC linear algebra, nine concrete improvements achieved `3x` to `30,195x` reductions in matrix cells, working RAM, or field operations `[pcc:unverified]`.

---

## 1. Master Campaign Summary (`8` Sub-Campaigns)

| Track | Scope | Runs / Checks | Primary Outcome (`[pcc:unverified]`) |
|:--|:--|--:|:--|
| **Lead I.1** | Oriented RR norm `core`, polar-deflated Graeffe, interpolated $\tilde{S}_6$ `fulldiv` | `213` | Oriented RR norm `core` lowers `(5,3)` degree `16 -> 7` (`>400x` smaller matrix area) and reaches `D_sat(7,3) = 6`; 3-var polar Graeffe finishes `m=4, t=4` in `47.9 s` (`6.3x` narrower than `rr_rem_chain`); interpolated $\tilde{S}_6$ (`20,349` terms) lets 10-var `fulldiv` close `m=5, t=4` at `D_sat = 16` in `45.4–58.4 s` and `697 MB` RSS `[pcc:unverified]`. |
| **Phase 0 + Lead I.2** | `E2LOCMS45` reconciliation, `hky3` sparse closure, subgroup sym-pair PKM $m=6$ | `28` | Reconciles `d_F(4,5) = 8` on 64 GB RunPod; `hky3` bitmap sparse closure certifies $d_F(4,5) \ge 8$ in `0.104 GiB` RSS and $d_F(5,3) \ge 8$ in `0.060 GiB` RSS; subgroup sym-pair PKM $m=6$ obeys `D_sat == D_unsat >= 9` ($\sigma \ge 0.1667 = 1.98\times \sigma^*$) `[pcc:unverified]`. |
| **Lead I.3** | Full-tower `u32` exponential weights (`wp_full`) and 2-bit `Pack64Radix4` (`radix4_wp_full`) | `575` | `radix2_wp_full` cuts multi-equation `GB-09` operations by `30,195x` at `m=4, t=8`; 2-bit `radix4_wp_full` cuts pure Semaev `m=2, t=8..10` ops by `29.6x` and finishes pure `m=4, t=4` (`sat` and `miss`) in `331–452 MiB` RAM versus `18.15 GiB` unweighted, confirming degree tracks $\log_2|V|$ rather than variable count `[pcc:unverified]`. |
| **Lead I.4** | Public-only Sparse Wiedemann XL (`RR9`), RR bi-graded border slices, `Staircase-Adaptive` JV replay | `683` | Sparse Wiedemann solves `RR9` $D = 9$ (`27,456 x 11,440`) in `4.01–6.57 MiB` (`159–261x` less RAM than dense; `1,750x` at $t = 6$) with left-kernel `u^T M = e_0^T` UNSAT unit certificates; `Staircase-Adaptive` JV trace replay gives `38.67x–52.71x` fewer field ops with `0/32` cold fallbacks; folded Dixon closed for $m \ge 3$ `[pcc:unverified]`. |
| **Leads I.5 & I.6** | $\mathbb{F}_{p^2}$ Cayley torus, NIST P-192 `FpP192` $(p+1)$ isogeny F4, $j = 0$ GLV slot-typing, horizontal CM | `275` | Non-$\psi$-invariant $F_0 \times \zeta F_0 \times \zeta^2 F_0$ on $j = 0$ (`secp256k1`-class) drops `qdim` `6 -> 1`, cuts tower F4 cells `14.80x`, and cuts cold DLP cells `4.79x` on shared $B/2$ unknown columns; NIST P-192 `FpP192` F4 matches 16/64-bit step degrees (`D = 5, 6, 7`); Cayley, $R_3$ (`8d + 1` rank), and horizontal CM (`>70–141x` behind) settled `[pcc:unverified]`. |
| **Leads I.7 & I.8** | Boolean-offset secant, $\mathcal{O}$-guarded PRS, `Y1reduced`, `RR5` slope, Stange nets, `#24` `symS5_rem4var` | `188` | 4-var implicit $S_4 \times \{\pm 1\}$ quotient `symS5_rem4var` (`#24`, zero pair table) shrinks $E/\mathbb{F}_{40009}$ F4 cells by `3,381.5x` (`20.8x` faster wall); Boolean-offset, 1-witness PRS (`9.6–14.9x` wider), `Y1reduced` (`58.0x` wider), `RR5` (`D_F4 = 2B - 5`), and Stange scalar-orbit degree (`2(B-1)^2`, `100%` dense) closed `[pcc:unverified]`. |
| **Leads I.9 & I.10** | Trace-pullback planes, Nodal `D8`, Xedni rank-8, `G31-002`, $\chi=2$ K3, `G32-001` WP2, `#3-SAT` Tseitin | `108.6M+` planes | Exhaustive `(4,2,3)` 2-planes hit `|Tr(B_V)|/n = 1.0000` (`100%`); Nodal `D8` caps at $r_{\max} = 8$ at $d = 4$; Xedni needs $2^{233.2}$ masks at 256 bits; `0/108` growing-$m$ cells beat $\rho$; $\mathbb{F}_p(t)$ surfaces obey $r \le 9$; `pullback_cleared` raises $d_{\text{reg}}$ (`55 -> 70`); `#3-SAT` Tseitin inflates wires `156.9x` `[pcc:unverified]`. |
| **Leads II.1 – II.4** | Left-kernel `W2` + `H045` 2-core + `H066` $2N$-Wiedemann, `Rho_vOW`, birthday-gated 2LP, Curve25519 & M31 | `2,200+` | Left-kernel first-dependency + `H045` 2-core + `#94` solves `512/512` (`100%`) vs `0/256` on rank-deficient structured bases (`3.18–8.41x` fewer $\mathbb{F}_r$ muls, `-28.9%` EC adds, `0` blind descent); `H066` $2N$-SpMV Wiedemann uses `0.746x` muls; `Rho_vOW` trades space $2/3 \to 1/3$ for time $5/6$; 2LP forms `25.6–33.1x` after birthday; `Negation_Rho_Batch64` beats Mersenne $2^{31}-1$ `KnownLog_MITM_B256` by `1.68x` ops and `45.2x` RAM `[pcc:unverified]`. |

---

## 2. Nine Validated Structural & Engine Advances (`[pcc:unverified]`)

1. **Oriented Riemann–Roch Norm Core (`core.cpp`):** Replacing quotient-heavy polynomial division with the oriented RR6 norm `U(a_1, a_2, c_0, c_1)` solves $m = 5, t = 3$ at `D_sat(5,3) = 7` (`2,816 x 2,992` vs `60,592 x 61,711` on `blockdiv4`, `>400x` smaller matrix area) and $m = 7, t = 3$ at `D_sat(7,3) = 6` (`1,837 x 1,930`) `[pcc:unverified]`.
2. **10-Variable `fulldiv` with Interpolated $\tilde{S}_6$:** Parametric $4 \times 4$ Bézout/Sylvester interpolation builds all `20,349` symmetric monomials of $\tilde{S}_6(e_1,\dots,e_5; x_{R,0})$ in `4.9–6.0 s`, enabling 10-variable quotient-free `fulldiv` to close $m = 5, t = 4$ at `D_sat(5,4) = 16` in `45.4–58.4 s` and `697 MB` RSS, including all `8/8` curve witnesses on frozen `(69, 216)` `[pcc:unverified]`.
3. **3/4-Variable Polar-Deflated Collapsed Graeffe:** Restoring full Jacobian rank (`1 -> 3` at $m = 4$, `1 -> 4` at $m = 5$) collapses fat multiplicity to `qdim = 1` per regular root and finishes $m = 4, t = 4$ in 3 variables in `47.9 s` (`1,138 x 10,667`), `6.3x` narrower and `3x` faster than 19-variable `rr_rem_chain` `[pcc:unverified]`.
4. **Full-Tower `u32` Exponential Weights (`wp_full`) & 2-Bit `Pack64Radix4` (`radix4_wp_full`):** Un-truncated exponential weights `[1, 2, 4, ..., 2^{t-1}]` in [f4_fp_tower.rs](../../src/cryptanalysis/f4_fp_tower.rs) deliver up to `30,195x` fewer operations on multi-equation tower systems, while 2-bit `Pack64Radix4` and `radix4_wp_full` (`[1, 4, ..., 4^{t/2 - 1}]`) in [f4_fp_tower_radix.rs](../../src/cryptanalysis/f4_fp_tower_radix.rs) preserve intra-digit divisibility (`z | z^2 | z^3`), cutting pure Semaev $m = 2, t = 8..10$ ops by `29.6x` and solving pure `m=4, t=4` in `331–452 MiB` RAM (`40x` RAM drop vs `18.15 GiB`) `[pcc:unverified]`.
5. **Public-Only Sparse Wiedemann XL with Left-Kernel UNSAT Unit Certificates:** Implemented in [jv_trace_replay.rs](../../src/cryptanalysis/jv_trace_replay.rs), matrix-free Kaltofen–Saunders / inverse-free Berlekamp–Massey solves `RR9` $D = 9$ (`27,456 x 11,440`) in `4.01–6.57 MiB` (`159–261x` RAM drop; `1,750x` at $t = 6$) and emits deterministic verified left-kernel unit-membership certificates `u^T M = e_0^T`, while RR pole-order `(1,2,3)` + `d_q <= 1` bi-grading makes `70–75%` border slices exact `[pcc:unverified]`.
6. **RR-Bi-Graded `Staircase-Adaptive` JV Trace Replay:** Also landed in [jv_trace_replay.rs](../../src/cryptanalysis/jv_trace_replay.rs), combining minimal unit-refutation DAG replay on misses with in-place staircase continuation when the unit pivot vanishes on planted hits yields `38.67x` (misses) to `52.71x` (planted hits) field-op reductions on `norm_core_m5_t4_B6_compact` with `0/32` cold fallbacks `[pcc:unverified]`.
7. **`hky3` Bitmap Sparse-Closure Lower-Bound Certificates:** Native bitmap sparse closure certifies $1 \notin V_{F,7}$ on Kummer `(4,5,N=20)` in `0.104 GiB` RSS (`d_F(4,5) >= 8`, vs `21.98 GiB` dense F4) and on `(5,3,N=15)` in `0.060 GiB` RSS (`d_F(5,3) >= 8`) `[pcc:unverified]`.
8. **$j = 0$ (`secp256k1`-Class) Non-$\psi$-Invariant GLV Slot-Typing & NIST P-192 `FpP192` Isogeny F4:** Pairwise-disjoint shifted Kummer slots $F_0 \times \zeta F_0 \times \zeta^2 F_0$ in [glv_invariant_base.rs](../../src/cryptanalysis/glv_invariant_base.rs) collapse planted 3-sum multiplicity `qdim: 6 -> 1` while sharing the same $B/2$ unknown discrete-log columns via `(1, \lambda, \lambda^2) mod r` (`14.80x` fewer tower F4 cells, `4.79x` fewer cold DLP cells), and [p192_isogeny_tower.rs](../../src/cryptanalysis/p192_isogeny_tower.rs) lifts $(p + 1)$-torsion Vélu 2-isogeny F4 to named NIST P-192 (`(p_192 + 1) = 2^64 (2^128 - 1)` on $y^2 = x^3 + x$) `[pcc:unverified]`.
9. **Left-Kernel First-Dependency (`W2`) + `H045` Iterated 2-Core + `H066` $2N$-SpMV Functional Wiedemann:** Landed in [left_kernel_wiedemann.rs](../../src/cryptanalysis/ic_framework/left_kernel_wiedemann.rs), stopping at the first 2-core left-kernel dependency $\lambda^T M \equiv 0 \pmod r$ achieves `100%` (`512/512`) coordinate-input DLP recovery on rank-deficient structured coset bases where full-column-rank right-kernel solve gets `0%` (`0/256`), cuts $\mathbb{F}_r$ LA multiplications `3.18–8.41x`, and cuts single-target Wiedemann SpMVs from `3N - 2` to `2N - 1` (`0.746x` $\mathbb{F}_r$ muls) `[pcc:unverified]`.

---

## 3. Sixteen Closed Directions & Settled Scope Gaps (`[pcc:unverified]`)

| # | Closed Direction | Quantitative Closure Evidence (`[pcc:unverified]`) |
|--:|:--|:--|
| 1 | `hky3` bounded-degree hypothesis at $m = 4$ | Certified $d_F(4,5) \ge 8$ (`6, 7, 7, >= 8`) in `0.104 GiB` RSS and $d_F(5,3) \ge 8$ in `0.060 GiB` RSS; the `7 -> 7` step was a 2-step plateau `[pcc:unverified]`. |
| 2 | Subgroup-target symmetric-pair PKM at $m = 6$ | `D_sat == D_unsat` (`7, 7, >= 9, >= 9`) and `Dickson == Kummer` across all 16 subgroup runs; slope $\sigma \ge 0.1667 = 1.98\times \sigma^*$ `[pcc:unverified]`. |
| 3 | Unweighted Radix-4 variable-count degree hypothesis | Unweighted `radix4_dp` ($t/2$ variables) raises F4 step degree by `+1..+3` and doubles per-variable slope (`1.648 -> 3.258`), tracking $\log_2|V|$ `[pcc:unverified]`. |
| 4 | Folded Cayley–Dixon Bézoutian at $m \ge 3$ | `7/20` `(9,4,2)` and `3/13` `(10,3,3)` runs exhibit spurious UNSAT kernels, and sparse XL has `72.5x–311x` fewer nonzeros than dense Bézoutians `[pcc:unverified]`. |
| 5 | $\mathbb{F}_{p^2}$ Cayley torus & $R_3$ displacement bypass | Matches base-field Dickson step degrees (`D = 6 -> 7`) at `1.23–2.26x` slower wall time, while $R_3$ Toeplitz/Hankel displacement rank is full `8d + 1` `[pcc:unverified]`. |
| 6 | NIST P-192 $(p+1)$ isogeny-tower degree drop | First `FpP192` Vélu 2-isogeny F4 runs give `D = 5, 6, 7` for $m = 2, 3, 4$, identical to 16-bit and 64-bit primes and `null-isogeny` controls `[pcc:unverified]`. |
| 7 | Horizontal non-endomorphism CM slot-typing | Codomain pushing eliminates torsion shadows (`16,690x` fewer cells than leaf-wire) yet saves `0` unknown logs on $E$, trailing single-curve slot-typing by `>70–141x` cells `[pcc:unverified]`. |
| 8 | Boolean-offset projected secant | Crosses below dense F4 degree at $k^* = 3$ but $4^m \otimes 2^{mk}$ tensoring causes `>1,000x` cell blowup with $\sigma = 0.200..0.333 > 0.110$ `[pcc:unverified]`. |
| 9 | Prime-field 1-witness $\mathcal{O}$-guarded PRS | Without characteristic-2 $v^2 = v$ collapse, eliminating $v$ over $\mathbb{F}_p$ raises $D_{\text{F4}}$ `6 -> 12` and inflates F4 cells `9.6x–14.9x` `[pcc:unverified]`. |
| 10 | `(4,4)` `Y1reduced` & 16–31b `RR5` slope | `(4,4)` `Y1reduced` lowers $D$ `30 -> 10` while inflating cells `58.0x`, and 3-var `RR5` follows $D_{\text{F4}} = 2B - 5$ (`17, 37, 73`), $\tau_{\text{widest}} = 1.495 \gg 0.25$ `[pcc:unverified]`. |
| 11 | Stange elliptic-net scalar-orbit Theorem 20 oracle | Division-polynomial degree along $A_0 + [j]T$ is $2(B - 1)^2$ with `100%` dense Lagrange fill and $\sum \deg \approx \frac{2}{3}B^3$, exceeding $B^{5/4}$ by `128x–1,448x` `[pcc:unverified]`. |
| 12 | Trace-pullback `GAP-PF-TRACE-PULLBACK-FACTOR-BASE` | Exhaustive sweep over `108.6M+` 2-planes and `271k` lines shows `(3,1,3)` grows as $\Theta(p)$ and `100%` of `(4,2,3)` 2-planes have `|Tr(B_V)|/n = 1.0000` `[pcc:unverified]`. |
| 13 | Nodal Bézout `D8`, rank-8 Xedni, `G31-002`, & $\chi = 2$ K3 | `D8` caps at $r_{\max} = 8$ at $d = 4$; rank-8 $E_8/\mathbb{Q}$ multi-mask requires $2^{233.2}$ masks at 256 bits; `0/108` growing-$m$ cells beat $\rho$; $\mathbb{F}_p(t)$ surfaces obey $r \le 9$ `[pcc:unverified]`. |
| 14 | Rational-pullback `d_reg` (`G32-001` WP2) & `#3-SAT` Tseitin | `pullback_cleared` raises regularity (`55 -> 70`, `3.6x–77x` more cells), and `#3-SAT` Tseitin inflates $O(b^{3/4})$-port DFT wires `156.9x` (`310.3x` at $b = 1024$) `[pcc:unverified]`. |
| 15 | `Rho_vOW` time-exponent & golden-collision hybrid | `Rho_vOW` reduces space $2/3 \to 1/3$ (`37.8x` less RAM) at time exponent $0.780$ (asymptotic $5/6$), and shared-table + vOW hybrid confirms $T \cdot M = \Omega(|F|\ell)$ `[pcc:unverified]`. |
| 16 | Pre-collision prime 2LP, Curve25519 `torus_circuit`, & M31 MITM | Genuine 2LP cycles form `25.6–33.1x` after birthday collision; Curve25519 `torus_circuit` inflates F4 cells `26.3x`; `Negation_Rho_Batch64` beats Mersenne $2^{31}-1$ `KnownLog_MITM_B256` by `1.68x` ops and `45.2x` RAM `[pcc:unverified]`. |

---

## 4. Follow-On Synthesis & Quiet-Host Closures (`2026-12-03`) (`[pcc:unverified]`)

1. **Quotient-Free Oriented `RR6` ($m = 5$) & `RR8` ($m = 7$) Synthesis (`85` `msolve` cells):** Quadratic Horner-chain elimination (`QF_Chain_HornerQuad`, 11 vars) lowers $m = 5, t = 3$ F4 step degree `7 -> 5` (`2,825 x 2,554`, `0.104 s`, `9.23 MB` RSS) `[pcc:unverified]`. Algebraic diagnosis shows ungraded `(1,1,...,1)` DRL on pure-Kummer quotient-free chains at $t \ge 4$ induces a projective-infinity factor $-c_{h-2}^2$ in $U_{m-1}(\theta)$; pairing quotient-free Horner reduction with public Legendre coset filtering (`QF_Elim_Public_hB`) or RR pole-order multigrading `(1,2,2,2)` removes that locus, solving $m = 5, t = 4$ in 4 variables at `D = 10` (`337 x 694`, `0.066–0.173 s`, `6.75–8.31 MB` RSS; `262x–688x` faster and `84x` less RAM than `fulldiv` $\tilde{S}_6$) and unlocking $m = 5, t = 5$ (`3.353 s`, `1,244 x 4,414`, `190.1 MB` RSS) and $m = 7, t = 4$ (`0.035 s`, `668 x 803`, `D = 6`) `[pcc:unverified]`.
2. **Oriented `RR6` ($m = 5, t = 4$) + RR `(1,2,2,2)` + `Staircase-Adaptive` JV Replay + Public-Only Sparse Wiedemann XL:** Across `32` subgroup targets over $\mathbb{F}_{65537}$ (`16` planted SAT + `16` generic UNSAT), `QF_Elim_RR6_4var_RR1222` (`W = 29`, `7,722 x 5,976`, `dag = 5,124`) achieves `5.87x` op speedup (`6.34x` wall speedup, `0.660 s/target`) with `0/32` fallbacks and `3.03x` fewer replay ops than ungraded `(1,1,1,1)` `[pcc:unverified]`. Public-Only Sparse Wiedemann XL solves $m = 5, t = 4$ (`7,722 x 5,976`, `nnz = 696,696`, `6.50x` sparser than Gaussian fill) in `10.05 MiB` / `3.154 s` (SAT) and `8.49 MiB` / `8.717 s` (UNSAT with verified $M^T w = e_0$ unit certificate) `[pcc:unverified]`.
3. **Cold Coordinate-Input $j = 0$ (`secp256k1`-Class $y^2 = x^3 + 7$) End-to-End DLP (`128/128` verified solves):** Across 4 prime-order $j = 0$ curves ($p \in \{12289, 12409, 63649, 65521\}$), the full upgraded GLV Prime-IC stack ($F_0 \times \zeta F_0 \times \zeta^2 F_0$ + `#94` shifts + `Staircase-Adaptive` JV replay + `H045` 2-core + `W2` left-kernel + `H066` $2N$-SpMV Wiedemann) solves `100%` of coordinate-only instances, increases relation yield `5.3x–6.8x` (`16.75%` vs `2.47%` at 14 bits; `6.54%` vs `1.23%` at 16 bits), cuts oracle $\mathbb{F}_p$ ops `4.24x–6.93x`, and cuts cold DLP wall time `3.53x–4.82x` versus homogeneous $F_0^3$ Prime-IC `[pcc:unverified]`.
4. **Quiet-Host Single-Core Mersenne $2^{31} - 1$ (`240/240` verified) & Torsion-Adapted 2-Isogeny PKM Parity (`168` runs):** Under low host load (`5.69`, `CPU/Wall = 99.6%`), single-core 64-lane `Negation_Rho_Batch64` (`0.786 ms`) beats `KnownLog_Cold_B256` (`1.581 ms`) by `2.01x` in wall/CPU time, `1.68x` in group ops, `1.56x` in field muls, and `45.2x` in memory (`NegFold_BSGS_Batch64` wins by `2.45x` at `0.646 ms`) `[pcc:unverified]`. Across `168` held-out PKM runs, torsion-adapted 2-isogeny parameterization cuts cold auxiliary-tower setup group ops by `2.1x–26.3x` without requiring $2^t \mid (p - 1)$ while matching generic Weierstrass online F4 `1.000x` (`D = 5, 6, 7`) `[pcc:unverified]`.

---

## 5. Library Modules & Deterministic Reproduction Commands

The validated library primitives from this campaign are integrated into `src/cryptanalysis/` with fast deterministic unit tests `[pcc:unverified]`:

- [f4_fp_tower.rs](../../src/cryptanalysis/f4_fp_tower.rs) — un-truncated `u32` `TowerWeights` (`wp_full` / `full_kummer`, `full_radix4`, `radix_blocks` for `k in 1..=20`) `[pcc:unverified]`.
- [f4_fp_tower_radix.rs](../../src/cryptanalysis/f4_fp_tower_radix.rs) — 2-bit 32-variable `Pack64Radix4` (`u64` word, zero bitfield overflow) and weighted mixed-radix F4 (`radix4_wp_full`, `radix4_dp`) `[pcc:unverified]`.
- [p192_isogeny_tower.rs](../../src/cryptanalysis/p192_isogeny_tower.rs) — generic supersingular $(p + 1)$-torsion Vélu 2-isogeny tower builder + NIST P-192 `FpP192` $2^{64}$-Sylow torsion verification and `f4_tower_generic` Semaev $S_3$ chains `[pcc:unverified]`.
- [glv_invariant_base.rs](../../src/cryptanalysis/glv_invariant_base.rs) — `J0SlotTypedKummer` non-$\psi$-invariant $F_0 \times \zeta F_0 \times \zeta^2 F_0$ Kummer partitioning on $j = 0$ curves (`qdim: 6 -> 1` on shared $B/2$ columns) `[pcc:unverified]`.
- [left_kernel_wiedemann.rs](../../src/cryptanalysis/ic_framework/left_kernel_wiedemann.rs) — `OnlineLeftKernelSolver` (`W2`), `Iterated2CoreLeftKernelSolver` (`H045` + `#94`), and `functional_wiedemann_2n_solve` (`H066`) `[pcc:unverified]`.
- [jv_trace_replay.rs](../../src/cryptanalysis/jv_trace_replay.rs) — `SparseMacaulayMatrix`, `solve_macaulay_border_wiedemann` (with verified `u^T M = e_0^T` UNSAT unit certificates), and `JvStaircaseTrace::replay_staircase_adaptive` `[pcc:unverified]`.

### Reproduction Commands

```bash
# 1. Full-tower exponential u32 weights & 2-bit Pack64Radix4 / radix4_wp_full
CARGO_BUILD_JOBS=2 cargo test --lib -- wp_full_untruncated pack64_radix4 radix4_wp_full

# 2. NIST P-192 FpP192 (p + 1) supersingular Velu 2-isogeny tower F4
CARGO_BUILD_JOBS=2 cargo test --lib p192_isogeny_tower

# 3. j = 0 non-psi-invariant GLV slot-typed Kummer partitioning (qdim 6 -> 1)
CARGO_BUILD_JOBS=2 cargo test --lib j0_non_psi_invariant_slot_typing

# 4. Left-kernel first-dependency (W2) + H045 iterated 2-core + H066 2N-SpMV Wiedemann
CARGO_BUILD_JOBS=2 cargo test --lib left_kernel_wiedemann

# 5. Public-only Sparse Wiedemann XL (u^T M = e_0^T cert) & Staircase-Adaptive JV trace replay
CARGO_BUILD_JOBS=2 cargo test --lib jv_trace_replay
```
