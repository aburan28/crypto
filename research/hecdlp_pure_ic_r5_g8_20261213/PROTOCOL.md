# Protocol: Round-5 Pure Index-Calculus Genus-8 (`g = 8`) Frontier

## 1. Scientific Scope & Hard Rules

This standalone zero-dependency pure-Rust crate (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) implements and benchmarks Round-5 pure index-calculus (IC) advances at genus `g = 8` strictly IC-vs-IC against Frozen Round-4 champions (`PR #8107`, `research/hecdlp_pure_ic_r4_g8_20261210/`), building on Round-1 (`#6930`), Round-2 (`#7422`), Round-3 (`#7592`), and Round-4 (`#8107`).

### Prior Art & Knowledge-Base Citations
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry & Diem factor-base and double-large-prime index calculus on algebraic curves)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus and endomorphism caveats)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree analysis)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor and plane-model gonality)

### Mandatory Exclusions & Invariants
1. **Strictly General Ordinary Non-Special Curves**: Every hyperelliptic curve `C_8: y^2 = f_{17}(x)` over `F_p` programmatically asserts `disc(f_{17}) != 0 mod p`, `j != 0, 1728` on elliptic comparison checks, `Aut(C_8) = {+-1}`, Cartier-Manin rank `8`, non-anomalous `#J(C_8)(F_p) != p^8` and `r != p`, MOV embedding degree `k > 12`, and `|B| / sqrt(r) < 0.50` (`4 * |B|^2 < r`). Every 13-nodal Brill-Noether plane octic `D'_8` over `F_p` certifies `extra_singularities_over_fbar == 0`.
2. **Strictly Pure Index Calculus (Zero Non-IC Algorithms)**: Zero BSGS, zero Pollard `rho`, zero Kangaroo, zero MITM/birthday/Wagner `k`-tree, zero Pohlig-Hellman, and zero random or sequential `D_1` group-walk steps in harvesting or algebraic target descent.
3. **Coordinate-Only API**: Every solver (`solve_r5_jacobian_logarithm`, `solve_phi8_r5_dlp`, `solve_r4_order_free_multi_target`) accepts only public coordinates `(d1, d2)` (zero access to planted secret `d`) and confirms `[d_hat] D_1 == D_2` directly on `Jac(C_8)(F_p)` or `FastKmOctic8` `J(D'_8)(F_p)`.
4. **Honest Cold-Stage Cost Model**: `FPM = fmul + fsqr + 10 * finv`, charging every field multiply, square, inversion, delayed row reduction (`1 fmul + 1 fadd` per active row per lane), Matrix BM step, and Horner step 1-for-1.

## 2. Round-5 Mechanisms

1. **`R5-L2a` Minimal-Degree (`d_0 = 2g + 1 = 17`) Pre-Factored Kamal-Khuri-Makdisi `FastKmOctic8` (`src/fast_km_octic_r5.rs`)**:
   - Imposes 5 fixed smooth vanishing points `F_1..F_5` disjoint from `eval_pts` (`n_eval = 71 > 4 * 17 = 68`) and the factor base on the 15-dim adjoint sextic system `O(6) - sum_{i=1}^{13} N_i`, yielding minimal very-ample normally-generated degree `d_0 = 17` with `dim(V_1, V_2, V_3) = (10, 27, 44)` (vs Round-4 `d_0 = 22`, `(15, 37, 59)`, `n_eval = 95`).
   - Pre-factors the static sparse RREF annihilator `H_{V_3}` (`27` rows of `44 + 1` non-zeros) and the `10 x 10 x 27` `V_1 x V_1 -> V_2` tensor once at `build()`, eliminating per-call `V_3` RREF from `addflip` and running `is_zero` strictly inside `F_p^{27}`.
   - Uses a negation-free 1-bit sign-tracked `addflip`-chain scalar multiplier `mul_u256`, cutting `addflip` calls per scalar multiplication in half (`2.0x`).
2. **`R5-L2b` 2-Hit 13-Node Adjoint Quartic & Node-Line Slope Bucketing (`deg 8 -> deg 6 -> deg 4`) + Resultant-Free `s`-Parameterized Nodal Cubics (`src/fast_km_octic_r5.rs`)**:
   - Single-`batch_inv` slope bucketing across the 13-node adjoint quartic `g^1_6` pencil (`Q_0 + t Q_1 = 0`) and all 13 node-anchored `deg 6` line pencils flags `>= 2`-hit buckets (`deg 4` residual, `1/24` split rate, `5x` above Round-4's `deg 5` anchor) alongside 5-node rational conics and closed-form univariate `s`-parameterized rational nodal cubics (`0` bivariate resultants).
3. **`R5-L3/L4` Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction Adaptive `b = 1 / 4 / 8 / 16` Block Wiedemann (`src/sign_split_bw_r5.rs`)**:
   - Pre-partitions every integer sparse row into contiguous `+1`, `-1` (`0 fmul`), and `|coeff| >= 2` CSR slices with one delayed modular reduction (`u128` for `r < 2^62`, exact 320-bit `U320` for `r >= 2^62`) per row per lane, zero-multiply Coppersmith `+-1` left projection `X`, and adaptive block-size dispatch (`b = 1` for `N < 24`, `b = 4` for `24 <= N < 48`, `b = 8` for `48 <= N < 180`, `b = 16` [`32x32` Beckermann-Labahn Matrix BM] for `N >= 180`), resolving Round-4's `p = 31` `0.177x` small-matrix overhead.

## 3. 6-Track Campaign & Deterministic Replay

Running `r5_g8_campaign --out receipts/r5_genus8_campaign.json` executes 6 tracks with fixed deterministic seeds and zero timestamps, emitting explicit top-level disjoint `solve_accounting`:
- **Track 1**: 6-rung hyperelliptic ladder `p in {23, 31, 43, 59, 71, 79}` (3 seeds x 4 arms = 72 known-order instances) + OLS log-log FPM exponent fits.
- **Track 2**: `FastKmOctic8` (`d_0 = 17`) vs Frozen Round-4 `KhuriMakdisiOctic` (`d_0 = 22`) microbenchmark & group-homomorphism check across `p in {73, 101, 127, 199, 251}`.
- **Track 3**: 8-prime 2-hit `deg 4` adjoint quartic / node-line / conic / nodal cubic census across `p in {73, 101, 127, 151, 199, 251, 307, 401}`.
- **Track 4**: 8-prime live coordinate-only `FastKmOctic8` `J(D'_8)(F_p)` DLP ladder (`p in {73, 101, 127, 151, 199, 251, 307, 401}`, 8 Known-Order + 1 paired Frozen-R4 E2E at `p = 73` + 2 Order-Free at `p in {73, 101}`) + OLS log-log exponent fit `beta_{Phi_8}`.
- **Track 5A & 5B**: Identical-matrix LA shootout across all 6 hyperelliptic rungs + `N = 200` `b = 16` vs `b = 8` pass reduction + Order-Free (`r = None`) `K in {1, 4, 16, 32}` multi-target amortization (`127` targets).
- **Track 6**: Paired independent-seed A/A (`5` pairs = `10` instances), deterministic replay (`4` pairs = `8` instances), `12` negative controls, and `7` exclusion guards.
