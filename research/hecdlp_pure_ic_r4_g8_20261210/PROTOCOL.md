# Round-4 Pure Index-Calculus Genus-8 (`g = 8`) Experimental Protocol

## 1. Scope & Mandatory Constraints

1. **Strictly General Ordinary Non-Special Curves (`j != 0, 1728`)**:
   - Hyperelliptic ladder (`p in {23, 31, 43, 59, 71}`, `p in {257, 1009, 2053, 4099, 8209}` for splitting/NTT crossover): `C_8: y^2 = f_{17}(x)` with `Delta(f) != 0`, `>= 4` non-zero interior coefficients, trivial automorphism group `Aut(C_8) = {+/- 1}` (excluding `y^2 = x^{17} + a` and `y^2 = x^{17} + a x`), full ordinary Cartier-Manin rank `8` certified via Kedlaya `p`-adic Monsky-Washnitzer cohomology, non-anomalous (`#J != p^8`, `r != p`), MOV embedding degree `k > 12`, and `|B| / sqrt(r) < 0.50` asserted prior to every DLP solve.
   - Brill-Noether nodal plane octic ladder (`p in {73, 101, 127, 151, 199, 251, 509}`): `D'_8: F_8(X, Y, Z) = 0` in `P^2(F_p)` vanishing to order `>= 2` at `13` general rational ordinary double points (`45 - 39 = 6`-dim system), unconditionally certified geometric genus `g = C(7, 2) - 13 = 8` over `F_p_bar` (`0` extra singularities via interpolated Sylvester resultants `gcd(Res_y(F, F_x), Res_y(F, F_y))`).
   - Elliptic/cubic cover guard `validate_non_special_elliptic_j` programmatically rejects singular, `j = 0`, and `j = 1728` curves.

2. **Strictly Pure Index Calculus (`0` Generic Collision / Walk Algorithms)**:
   - Zero BSGS, Pollard `rho`, Pollard kangaroo, distinguished-point walks, Pohlig-Hellman, or MITM subroutines anywhere in `src/`.
   - Pure algebraic factor bases (`deg 1` + structured `Quad-1LP`/`Quad-2LP` gain graph), algebraic sieving / multi-node adjoint pencils, sparse linear algebra (`Unimodular +-1 Markowitz SGE` + `Delayed-Reduction b = 8 / b = 4 Block Wiedemann` with Beckermann-Labahn Matrix Berlekamp-Massey), and zero-walk algebraic tree / Riemann-Roch target decomposition.
   - Coordinate-only solver APIs (`secret d` never passed into any solver) are checked end-to-end by `[d_hat] D_1 == D_2` on `Jac(C_8)` (`mul_u256_rtl`) and `J(D'_8)` (`KhuriMakdisiOctic::equiv`) [pcc:unverified].

3. **Honest Cold-Stage Cost Model**:
   - `FPM = fmul + fsqr + 10 * finv` across all cold stages (`setup + relation + LA + descent + verify`), plus explicit Jacobian group operations (`JOPS` / `group_ops`) and sequential `SpMV` passes.
   - Every auxiliary-prime NTT butterfly multiplication, precomputed twiddle multiplication, inverse-length scaling multiplication, Garner CRT multiplication, SGE row operation, delayed row-end modular reduction (`1 fmul` per row per lane), and Matrix Berlekamp-Massey operation is charged 1-for-1 into `Fp::ops`.

## 2. Frozen Baselines & Round-4 Frontier Leads

- **Frozen Round-3 Baselines (`PR #7592`)**:
  - `Frozen-R3-OddGray-BW4-Dcap3` (Round-3 hyperelliptic champion on `p in {43, 59, 71}`)
  - `Frozen-R3-EvenGray-BW4-Dcap3` (Round-3 hyperelliptic champion on `p = 23`)
  - `Frozen-R3-Schoolbook-RemTree`, `Frozen-R3-Karatsuba-RemTree`, `Frozen-R3-NTT-RemTree`
- **Round-4 Frontier Leads**:
  - **`R4-L1` (`src/pellet_ntt.rs`)**: Division-free (`0 finv`) pseudo-remainder subresultant Pellet-Stickelberger discriminant-parity prefilter (`(disc(u) / p) == (-1)^{d - r}`) + symmetric-squaring addition-chain Frobenius + scaled 2/3-prime cyclic NTT remainder tree (`|B| in {982, 2004, 3999}`, `M in {256, 512, 1024}`) with Bernstein-Harvey cyclic wraparound `(B * Q) mod (x^L - 1)` at `L = next_pow2(deg B)`.
  - **`R4-L2` (`src/phi8_adjoint_r4.rs`)**: Brill-Noether optimal 13-node + 1-FB-point Adjoint Quartic Pencil (`deg 8 -> deg 6 -> deg 5` theoretical gonality floor) + `C(13, 5) = 1,287` 5-node rational conics (`deg 6`) + `13 * C(12, 6) = 12,012` rational nodal cubics with closed-form univariate `s`-parameterization (`0` bivariate resultants) + scaled live coordinate-only `KhuriMakdisiOctic` `J(D'_8)(F_p)` DLPs across `p in {73, 101, 127, 151, 199, 251}` (both Known-Order and Order-Free `r = None`).
  - **`R4-L3` (`src/bi_gray_sge.rs`)**: 2D Bi-Gray Split-Even (`Y^2 = F_{18}(X)`) Padé Norm Sieve (`256` Gray sign steps x `p` `U_8`-cancelled slopes in `0 fmul` per step, sieving `t = 0` `deg <= 8` and `t != 0` `deg = 9` simultaneously with Pellet degree-4 cofactor abort) + Exact Unimodular (`pivot in {+1, -1}`) Markowitz SGE over both `Z` and `Z/rZ`.
  - **`R4-L4` (`src/block_wiedemann_r4.rs`, `src/solvers.rs`)**: Row-wise Delayed-Reduction (`u128` / `U320`) `b = 8` Block Wiedemann (`16x16` Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{8x8}[x]`, adaptive `b = 4` when `N_core < 48`) + Zero-Walk Algebraic Tree Target Descent + Unimodular-SGE Order-Free (`r = None`) Multi-Target CRT (`K in {1, 4, 16, 32}`).

## 3. Disjoint Solve Accounting & Verification Gates

- Top-level `"solve_accounting"` in `receipts/r4_genus8_campaign.json` partitions all live coordinate-only DLP recoveries into three strictly disjoint buckets (`disjoint_known_order_solves`, `disjoint_order_free_solves`, `disjoint_control_solves`) plus `non_dlp_benchmark_runs` [pcc:unverified].
- Mandatory gates: `12/12` `cargo test --release`, `0` `cargo clippy --all-targets -- -D warnings`, `rustfmt --edition 2021 --check`, `0` non-IC grep matches in `src/`, `0` `pcc.py lint-prose` findings, and `0`-byte bitwise `--out` JSON replay diff [pcc:unverified].
