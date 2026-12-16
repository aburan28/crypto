# Preregistered Protocol: Round-5 Pure Index Calculus Genus-6 Frontier (`g = 6`)

Date: 2026-12-13
Worktree / Branch: `codex/hecdlp-pure-ic-r5-g6-20261213`
Scope: Strictly pure index-calculus (IC-vs-IC) research, solvers, and high-prime asymptotic scaling benchmarks on general asymmetric ordinary non-special genus-6 hyperelliptic Jacobians `Jac(C_6)` and non-special polynomial-cubic `(2^6)`-isogeny 4-nodal plane sextics `Phi_6 : Jac(C_6) -> J(D'_6)` (`d(6) = 6`), evaluated head-to-head against frozen Round-4 champions (`PR #8105`, `research/hecdlp_pure_ic_r4_g6_20261210/`). All empirical claims carry standing `[pcc:unverified]` until independently verified. [pcc:unverified]

## 1. Mandatory Non-Special Curve & Pure-IC Rules

1. **Pure Zero-Dependency Rust (`#![forbid(unsafe_code)]`, `edition = "2021"`, empty `[dependencies]`)**: Zero Python, Sage, C, or shell solver scripts.
2. **Strictly General Ordinary Non-Special Curves Only**: Every hyperelliptic curve `C_6 : y^2 = f_{13}(x)` programmatically asserts squarefreeness, asymmetric interior terms across even and odd degrees (`Aut(C_6) = {+-1}`, excluding `y^2 = x^{13} + a`, `y^2 = x^{13} + a x`, and extra-automorphism families), ordinary Cartier-Manin `6 x 6` Hasse-Witt rank `6`, non-anomalous order (`#J != p^6`, `r != p`), MOV embedding degree `k > 12`, and `|FB| / sqrt(r) < 0.50` (`4 * |FB|^2 < r`). Every `Phi_6` cubic cover `h(x) = x^3 + a x + b` programmatically asserts `4 a^3 + 27 b^2 != 0`, `a != 0` (`j != 0`), and `b != 0` (`j != 1728`).
3. **Strictly Pure Index Calculus & Zero-Walk Algebraic Target Decomposition**: Zero BSGS, Pollard `rho`, Kangaroo, DP/collision walks, MITM, or Pohlig-Hellman (`0` grep hits in `src/`). Every Round-5 solver takes only public coordinates `(curve, d1, d2_or_targets, r_or_none, seed)`, enforces `descent_group_ops == 0`, verifies `[d_hat] D_1 == D_2` directly on `Jac(C_6)`, and reports cold `FPM = fmul + fsqr + 10 * finv`, `fmul`, `fsqr`, `fadd`, `finv`, `group_ops` (`JOPS`), `la_fmul`, `la_mods`, and `spmv_passes`. [pcc:unverified]

### Cited KB and Prior-Round Lineage

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding order-inflation floor.
- Prior merged Genus-6 rounds: Round 1 (`PR #6928`), Round 2 (`PR #7420`), Round 3 (`PR #7590`), Round 4 (`PR #8105`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 plane-sextic `d(6) = 6`, predicting `O(p^{3/2})` vs `O(p^{5/3})`, `Delta alpha = -1/6`). [pcc:unverified]

## 2. Round-5 Genus-6 Research Advances vs Frozen Round-4 (`PR #8105`)

1. **`R5-L2` (2-Hit 4-Node Conic Slope Bucketing `deg 6 -> deg 4 -> deg 2` Zero-Frobenius Pellet Splitting + 6-Rung High-Prime Asymptotic Crossover Ladder `p in {251, 509, 733, 997, 1277, 1543}`)**:
   - On the universal Riemann-Hurwitz 4-node conic pencil `C_0 + t C_1 = 0` (`N_x = gcd(D_y, D_y')`, `deg N_x = 4`, precomputed reduced resultant `R(x; t) = Res_y(C_0 + t C_1, F) / N_x^2` of `deg_x <= 4`), evaluate `t_i = -C_0(P_i) / C_1(P_i)` across all smooth FB points in ONE Montgomery `fp_batch_invert` (`1 finv` total) and bucket by slope `t`.
   - `>= 4`-hit buckets yield immediate weight-4 relations; `2`-hit and `3`-hit buckets `{P_a, P_b}` divide `R(x; t)` by `(x - x_a)(x - x_b)` to obtain a **`deg 2` quadratic residual** decided in `0` Frobenius powers by Pellet-Stickelberger (`disc = b_1^2 - 4 b_0`, `jacobi_u64 == 1`, `1/2` split rate vs Round 4's `1/6`, `3x` higher yield), while `1`-hit buckets yield `deg 3` cubics filtered by Pellet `deg 3`.
   - Coupled with Cavallar-Markowitz SGE, **`R5-L4` Sign-Split `+-1` Zero-Mul CSR `U256Acc` Delayed-Reduction `b = 8` / `b = 16` Block Wiedemann**, and zero-walk `S_Phi` descent (`descent_group_ops == 0`), benchmarked across 6 primes `p in {251, 509, 733, 997, 1277, 1543}` (up to `~64`-bit `#J`) against `Frozen-R4-Phi6` and hyperelliptic `Frozen-R4-OddGray`, fitting exact log-log asymptotic FPM exponents `beta_{Phi_6, R5}`, `beta_{Phi_6, R4}`, and `beta_{Hyp}` (`R^2`, `Delta_beta = beta_{Hyp} - beta_{Phi_6, R5}`). [pcc:unverified]
2. **`R5-L3` & `R5-L4` (Sign-Split `+-1` Zero-Mul CSR `U256Acc` Delayed-Reduction `b = 8` / `b = 16` BW + 2D Bi-Gray Hyperelliptic Ladder + Unimodular `+-1` `Z`-SGE `K = 32` Order-Free CRT)**:
   - Partition every CSR row and transpose column into `+1` (`pos_cols`, `0 fmul`), `-1` (`neg_cols`, `0 fmul`, separate `U256Acc` subtracted once modulo `r` per row/lane), and general `|c| >= 2` (`gen_cols`) segments, eliminating `100%` of `SpMV` multiplications on `+-1` matrix entries across const-generic `b = 4` (`8 x 8`), `b = 8` (`16 x 16`), and `b = 16` (`32 x 32`) Beckermann-Labahn Matrix Berlekamp-Massey (`0` dense fallback).
   - Run 6-way identical-matrix LA ablation (`Scalar b=1`, `R4-Del b=4`, `R4-Del b=8`, `R5-SignSplit b=4`, `R5-SignSplit b=8`, `R5-SignSplit b=16`, `100%` nullvector proportionality), end-to-end 2D Bi-Gray hyperelliptic ladder across `p in {73, 131, 251}` vs `Frozen-R4-BiGray` and `Frozen-R2-OddGray`, and Order-Free (`r = None`) Unimodular `+-1` `Z`-SGE `K in {1, 4, 16, 32}` multi-target across `p in {29, 31, 37}`. [pcc:unverified]

## 3. Disjoint Solve Accounting & Scientific Controls

- Top-level `"solve_accounting"` in `receipts/r5_genus6_campaign.json` partitions every run into strictly disjoint categories (`disjoint_known_order_solves`, `disjoint_order_free_solves`, `disjoint_control_solves`, `total_disjoint_dlp_solves`, `non_dlp_benchmark_runs`) with zero double counting. [pcc:unverified]
- Controls: independent-seed paired A/A ratio, negative controls (off-curve / out-of-subgroup rejections), special-curve rejections (`j = 0, 1728`, `x^{13}+a`, `x^{13}+ax`), `100%` 2-hit `deg 2` quadratic resultant exactness & 6-way LA proportionality, and `0`-byte bitwise `--out` JSON replay. [pcc:unverified]
