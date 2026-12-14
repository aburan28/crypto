# Round-5 Pure Index Calculus Genus-3 Protocol (`hecdlp_pure_ic_r5_g3_20261213`)

## 1. Scientific Scope & Mandatory Pure-IC Invariants

This Round-5 genus-3 (`g = 3`) protocol governs standalone zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) pure Index Calculus (IC) HECDLP benchmarks on strictly **general ordinary non-special curves** over prime fields $\mathbb{F}_p$ [pcc:unverified]:

1. **Curve Eligibility Guards (enforced programmatically before every solve):**
   - **Hyperelliptic odd-model septics `C_3: y^2 = f_7(x)`** and **split-even octics `C_3': Y^2 = F_8(X)`**:
     - Smooth (`disc(f) != 0 mod p`), non-isotrivial (`f_7(x) != x^7 + a`), non-bielliptic (rejects even-power symmetry `f_7(x) = x(a_6 x^6 + a_4 x^4 + a_2 x^2 + a_0)` and affine involution `x -> c - x`), trivial reduced automorphism group `Aut(C_3) = {+-1}` (`j != 0, 1728` analog for genus 3).
     - Exact `3 x 3` Cartier–Manin / Hasse–Witt matrix `W` with `det(W) != 0 mod p` (`p`-rank `3`, strictly ordinary) and trace cross-check `tr(W) == (p + 1 - #C_3(F_p)) mod p`.
     - Non-anomalous (`#J != p^3`, `r != p`), MOV embedding degree `k > 12`, and factor-base bound `|B| / sqrt(r) < 0.50`.
   - **Non-hyperelliptic smooth plane quartics `Q_4(X, Y, Z) = 0`**:
     - Smooth across all `P^2(F_p)` (`grad Q_4 != (0, 0, 0)`), asymmetric (`Aut(Q_4) = {id}`), exact `3 x 3` Hasse–Witt matrix `W` via `Q_4(x, y, 1)^{(p-1)/2}` using exact 2-prime NTTs up to length `2^25` (`NTT_P3 = 469_762_049`, `NTT_P4 = 167_772_161`) verifying `det(W) != 0 mod p` and `tr(W) == (p + 1 - #Q_4(F_p)) mod p`, non-anomalous `r != p`, MOV `k > 12`, and `|B| / sqrt(r) < 0.50`.
2. **Strictly Pure Index Calculus & Zero-Walk Target Descent:**
   - Zero generic collision walks, zero BSGS, zero kangaroo, zero Pohlig–Hellman, and zero random/sequential group-walk steps in relation harvesting or target descent (`0` walk group ops in all Round-5 arms) [pcc:unverified].
   - Hyperelliptic target descent uses pure algebraic divisor decomposition (`decompose_pair_zero_walk_pub`) over the resolved factor base + `1LP` tree.
   - Non-hyperelliptic `Q_4` target descent uses pure algebraic 2D-pencil slope bucketing on `W_Q = H^0(2 D_0 - D_Q)` (`dim 6`, `0` Jacobian group ops).
3. **Coordinate-Only API & Explicit On-Jacobian Verification:**
   - Every solver accepts strictly public coordinates `(d1, d2, r)` (or `r = None` for order-free mode), never reads the planted scalar `d`, and verifies `[d_hat] D_1 == D_2` directly on `Jac(C_3)(F_p)` or `CompactQuarticJac3` (`Jac(Q_4)(F_p)`) [pcc:unverified].

## 2. Frozen Round-4 Baselines & Three Round-5 Advances

All comparisons are pure IC-vs-IC against frozen Round-4 (`PR #8102`, `research/hecdlp_pure_ic_r4_g3_20261210/`) implementations carried verbatim in the crate:

- **Frozen Baselines**:
  - `Frozen-R4-L3b-OddGray-MarkowitzSGE-Scalar`: Round-4 winning `K = 1` scalar Wiedemann arm on `Jac(C_3)`.
  - `Frozen-R4-L4a-OddGray-SGE-BW-b8`: Round-4 delayed-reduction `b = 8` Block Wiedemann arm on `Jac(C_3)`.
  - `Frozen-R4-L3a-BiGraySplitEven-GTTD`: Round-4 2D Bi-Gray split-even `Y^2 = F_8(X)` sieve + GTTD arm.
  - `Frozen-R4-L2a-QuarticJac3`: Round-4 Khuri–Makdisi `QuarticJacobian3` live `Jac(Q_4)` DLP baseline (`p <= 521`).
- **Round-5 Breakthroughs**:
  1. **`CompactQuarticJac3` (`src/compact_quartic_jac.rs`)**: Pre-factored Lagrange-RREF `V_2 = [I_14 | M_2]`, Lagrange-RREF `V_3 * bpf_0` with `I_8` Schur-complement block elimination (`8 x 14` instead of `16 x 22`), zero-eval Lagrange ratio shortcut on the first `22` points (`1 / bpf_0[k]` cancels identically in `r_0[k] = sv_0[k] / s_0[k]`), truncated `CKM_N_V4 = 33` support, and signed-`addflip` NAF `scalar_mul` (`w = 2` for `< 24`-bit scalars, `w = 3` for `>= 24`-bit scalars; `0` `neg` calls inside the main loop) [pcc:unverified].
  2. **6-Rung Live Non-Hyperelliptic `Jac(Q_4)(F_p)` Scaling Ladder (`src/r5_quartic_solver.rs`, `p in {73, 127, 257, 521, 1031, 2053}`)**:
     - `R5-L2a-PointedLine-CompactJac3-LiveDLP`: pointed-line `deg 4 -> deg 3` + 2-column gauge (`pin0 = 0`, `pin1 = 1`) + SGE + BW + zero-walk 2D-pencil descent + `CompactQuarticJac3` verification.
     - `R5-L2b-Conic2Hit-SlopeBucket-LiveDLP`: 2-hit 3-anchor+tangent conic slope-bucketing (`deg 8 -> 4 -> 2` zero-Frobenius Pellet `quad_pellet_jacobi` + distinct-x uniqueness guard) + pointed-line completion.
  3. **Sign-Split `+1 / -1 / +2 / -2 / gen` Zero-Mul CSR Delayed-Reduction Adaptive `b = 4 / b = 8` Block Wiedemann (`src/r5_bw_signsplit.rs`) + Unimodular `Z`-SGE Order-Free `K = 32`**:
     - `R5-L3a-OddGray-SignSplitCSR-BW-b4`, `R5-L3b-OddGray-SignSplitCSR-BW-b8`, and `R5-L3c-BiGraySplitEven-SignSplitCSR-BW-b8` evaluated across `p in {127, 257, 521, 1031, 2053, 4099}` (3 trials/rung), plus order-free unimodular `Z`-SGE multi-target `K in {1, 4, 16, 32}` across `p in {127, 257, 521}` (2 trials/rung).

## 3. Cost Model, Disjoint Solve Accounting & Verification Gates

- **Primary Metric**: `FPM = fmul + fsqr + 10 * finv`, with sensitivity columns `fpm_add015 = fmul + fsqr + 0.15 * fadd + 10 * finv` and `fpm_inv30 = fmul + fsqr + 30 * finv`. Every field operation in setup, harvesting, linear algebra, descent, and verification is counted explicitly via `OpCount` [pcc:unverified].
- **Disjoint Accounting**: `solve_accounting` separates `disjoint_known_order_solves`, `disjoint_order_free_solves`, `disjoint_control_solves`, and `non_dlp_benchmark_runs` with zero double counting.
- **Required Controls & Gates**:
  - `11` programmatic curve-rejection guards (`j = 0, 1728`, supersingular, anomalous, low-MOV, isotrivial, bielliptic, non-ordinary, singular quartic, symmetric quartic).
  - Paired independent-seed A/A control (`3` instances), negative-control rejections (`wrong r`, `non-curve / corrupted divisor`, `zero generator`, `|B| >= 0.5*sqrt(r)`), and `0`-byte bitwise `--out` JSON replay verification.
  - `rustfmt --edition 2021 --check`, `cargo clippy --all-targets -- -D warnings`, `cargo test --release`, non-IC `grep`, and `tools/pcc/pcc.py lint-prose` (`0` findings).

## 4. Prior Art & KB Receipts

- `source:2d3669196affd19d5c651097061df1a6` (Isogenies & DLP in Genus 3)
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases for hyperelliptic and non-hyperelliptic genus 3)
- `source:7941c3f458dce0001ddcd14423fa8e84` (HEC index calculus with endomorphisms)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree & polynomial sieving)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Prior genus-3 campaign lineage: `PR #6925` (Round 1), `PR #7417` (Round 2), `PR #7587` (Round 3), `PR #8102` (Round 4).
