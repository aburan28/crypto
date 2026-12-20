# Round-5 Genus-2 Pure Index Calculus Protocol (`hecdlp_pure_ic_r5_g2_20261213`)

## 1. Objective & Scope
This crate extends the Round-4 Pure Index Calculus genus-2 lane (`research/hecdlp_pure_ic_r4_g2_20261210/`, PR `#8101`, building on PR `#7586`, PR `#7416`, and PR `#6923`) across an **8-rung prime-field scaling ladder up to `p = 32771`** (`31`-bit prime subgroup order `r = 1,084,907,867`, cofactor `1`), evaluating four Round-5 Pure-IC advances against frozen Round-4 champions under strictly matched, coordinate-only, zero-walk Pure Index Calculus gates. [pcc:unverified]

### Prior Art & KB Receipts
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding floor)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree)
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases)
- `source:7941c3f458dce0001ddcd14423fa8e84` (HEC IC with endomorphisms)
- `source:3e0e246fd084f8419d409c84ac303f01` (genus-2 elliptic differentials)
- Lab references: `PR #6923` (Round 1), `PR #7416` (Round 2), `PR #7586` (Round 3), `PR #8101` (Round 4), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 2: `M_2 = H_2`, genus-2 asymptotic exponent class).

## 2. Hard Invariants & Exclusion Gates
1. **Pure Zero-Dependency Rust (`#![forbid(unsafe_code)]`, `edition = "2021"`, empty `[dependencies]`)**: All curve arithmetic, invariants, relation harvesting, linear algebra, descent, and JSON receipt emission run in native Rust with zero external libraries or scripting helpers.
2. **General Ordinary Non-Special Curves Only**: Every curve `C_2 / F_p : y^2 = f_5(x)` passes programmatic assertions in `src/invariants.rs` prior to solving:
   - Smooth quintic (`disc(f_5) != 0 mod p`), `j`-invariant / Igusa non-speciality (`I_2, I_4, I_6, I_{10}` checked), trivial reduced automorphism group `Aut(C_2) = {+-1}` (excluding `y^2 = x^5 + a`, `j = 0`, `j = 1728`, and bielliptic involution curves),
   - Full Cartier-Manin / Hasse-Witt rank `2` (`det(HW) != 0 mod p`, ordinary),
   - Non-anomalous (`#J(C_2)(F_p) != p` and `r != p`),
   - MOV embedding degree `k > 12` (`p^k != 1 mod r` for `1 <= k <= 12`).
3. **Pure Index Calculus Only**: Zero BSGS, Pollard-rho, kangaroo, distinguished-point walk, MITM, or Pohlig-Hellman routines anywhere in `src/`. Every solve enforces `|B| / sqrt(r) < 0.50` and `group_steps == 0` across relation harvesting and target descent.
4. **Coordinate-Only API & Exact Verification**: `solve(curve, d1, d2, r, seed)` and `solve_multi_target(curve, d1, targets, r, seed)` accept only divisor coordinates (never secret scalars) and verify `[d_hat] D_1 == Q_k` on `Jac(C_2)(F_p)` using explicit affine Harley scalar multiplication.
5. **Exact Cost Accounting**: Every `F_p` and `Z/rZ` field operation is charged via `FPM = fmul + fsqr + 10 * finv` across `setup_fpm`, `rel_fpm`, `la_fpm`, `verify_fpm`, and `total_fpm`.

## 3. Round-5 Leads & Frozen Baselines
- **Frozen Round-4 Baselines (`PR #8101`)**:
  - `Frozen-R4-BiGray-SGE-DelayedB4-IC`: 2D Bi-Gray Split-Even sieve + Markowitz SGE + `b = 4` CSR delayed-reduction Block Wiedemann + 2-level algebraic tree descent.
  - `Frozen-R4-BiGray-SGE-DelayedB8-IC`: Identical pipeline with `b = 8` CSR delayed-reduction Block Wiedemann (`16x16` Beckermann-Labahn Matrix BM).
- **Round-5 Advances**:
  - `Lead-R5-L2-2Hit1LP-Contract-SignSplitB4-IC`: **2-Hit `1LP` Collision-Graph Unimodular Pre-Contraction** (`0 fmul` pre-SGE elimination of colliding `1LP`s with `100%` reverse back-substitution) + Unit-Preferring Markowitz SGE (`+-1` pivots prioritized) + **Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 4` Block Wiedemann**.
  - `Lead-R5-L1L3-2Hit1LP-SignSplit-BW8-IC`: Same `R5-L2` reduction + Sign-Split `+-1` CSR delayed-reduction `b = 8` Block Wiedemann (`16x16` Matrix BM, adaptive `b = 4` when `ncols < 64`).
  - `Lead-R5-L1L3-2Hit1LP-SignSplit-BW16-IC`: Same `R5-L2` reduction + Sign-Split `+-1` CSR delayed-reduction `b = 16` Block Wiedemann (`32x32` `[0^{16}, 1^{16}]`-shifted Beckermann-Labahn Matrix BM when `ncols >= 128`, adaptive `b = 8` for `64 <= ncols < 128`, `b = 4` for `ncols < 64`).
  - `Lead-R5-L4-OrderFree-2Hit1LP-UnimodSGE-U1024-IC`: Order-free (`r = None`) `2-Hit 1LP` contraction + Unimodular `+-1` `Z`-SGE + dynamic `U1024`/`U2048` multi-prime CRT rational reconstruction (`up to 60` 30-bit CRT primes, scaling to `31`-bit prime `r` at `p = 32771`).

## 4. Benchmark Design, Controls & Disjoint Solve Accounting
- **8-Rung Scaling Ladder**: `p in {251, 521, 1031, 2081, 4099, 8209, 16411, 32771}` (`4` seeds/arm at `p <= 4099`, `3` at `p in {8209, 16411}`, `2` at `p = 32771` with `1` Order-Free seed at `p = 32771`), plus **OLS log-log empirical FPM exponent fits** (`beta_vs_p`, `beta_vs_r`, `R^2`, 95% Student-`t` CI).
- **Identical-Matrix 5-Way LA & Sign-Split `SpMV` Ablation**: Compares `Frozen-R3-Dcap3+ScalarB1`, `Frozen-R4-SGE+DelayedB4`, `Frozen-R4-SGE+DelayedB8`, `R5-2Hit1LP-SGE+SignSplitB4`, and `R5-2Hit1LP-SGE+SignSplitB16` on the exact same harvested relation matrix per rung, plus `SignSplitCsrMatrix` vs generic `SpMV` `b = 16` parity and `fmul` reduction.
- **Multi-Target `K in {1, 4, 16, 32}` Amortization**: Both Known-Order and Order-Free (`r = None`) at `p in {2081, 8209, 16411}`.
- **Controls & Replay**: Paired A/A (`p in {1031, 4099, 16411}`, `4` pairs each), `9` negative control rejections (singular/supersingular/non-subgroup/tampered inputs), deterministic `0`-byte bitwise `--out` JSON replay, and explicit disjoint `solve_accounting` separating DLP recoveries from non-DLP benchmark runs.
