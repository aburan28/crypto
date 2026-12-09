# Round-2 Genus-9 (`g = 9`) Pure Index Calculus Experimental Protocol

## 1. Scientific Scope & Mandatory Policy Gates

This crate (`hecdlp_pure_ic_r2_g9_20261208`) benchmarks **strictly Pure Index Calculus (IC)** algorithms for the hyperelliptic curve discrete logarithm problem (HECDLP) on **genus-9 (`g = 9`) Jacobians `Jac(C_9)(F_p)`** over prime fields `F_p`.

Every curve, divisor, subgroup order, and solver arm satisfies the following programmatic invariants enforced at construction and solve time (`src/jacobian.rs`, `src/solver.rs`):

1. **Strictly Ordinary Asymmetric Non-Special Curves Only**:
   - Odd-model curves `C_9 : y^2 = f_{19}(x)` must be monic of exact degree `19`, nonsingular (`gcd(f, f') = 1`), non-isotrivial (`>= 4` nonzero interior coefficients including both even and odd degrees, excluding `y^2 = x^{19} + a`, `y^2 = x^{19} + a x`, and nontrivial cyclic automorphisms), and strictly **ordinary** (`9 x 9` Cartier–Manin / Hasse–Witt matrix rank `== 9`).
   - All polynomial-cubic covers `h(x) = x^3 + a x + b` in the `Phi_9 : J(C_9) -> J(D'_9)` plane-octic construction must satisfy `4 a^3 + 27 b^2 != 0 (mod p)` and elliptic `j`-invariant `j != 0, 1728 (mod p)`.
   - Subgroup orders `r` must be odd primes satisfying `#Jac != p^9`, `r != p` (non-anomalous), `p^k != 1 (mod r)` for `1 <= k <= 12` (high embedding degree), and strict sub-square-root factor-base admissibility `|B| < 0.5 * sqrt(r)` (`4 * |B|^2 < r`).
2. **100% Pure Index Calculus (`ZERO` Non-IC Subroutines)**:
   - No generic group collision walks, baby-step/giant-step tables, kangaroo walks, meet-in-the-middle searches, or subgroup decomposition attacks exist anywhere in `src/` — not as primary solvers, not as baselines, and not as order finders.
   - Exact `#Jac(C_9)(F_p)` and degree-18 Weil `L`-polynomials `L_C(T) in Z[T]` are certified purely algebraically via `p`-adic Monsky–Washnitzer (Kedlaya) cohomology (`src/order.rs`), cross-checked by `#C(F_p)`, the functional equation `c_{18-k} = p^{9-k} c_k`, and `[#Jac] D = 0` on independent Jacobian divisors.
   - Integer cofactor factorization uses deterministic trial division + Shanks SQUFOF (`src/u256.rs`).
3. **Coordinate-Only Interface & Cold Cost Accounting**:
   - The public entry point `solve(curve, d1, d2, r_opt, config, seed)` receives only Mumford coordinates `(d1, d2)` (zero access to any planted scalar `d`) and checks `[d_hat] d1 == d2` on `Jac(C_9)(F_p)` before returning `Ok(PureIcReceipt)`.
   - When `config.arm == PureIcArm::R2L4OrderFreeCrtWiedemann`, `r_opt` is `None`: the solver recovers the exact subgroup order `r` and discrete logarithm `d_hat` solely from integer relations over `Z` using Multi-Prime CRT Sparse Wiedemann determinants.
   - Every finite-field operation across setup, relation harvesting, linear algebra, and verification is charged cold in `OpCounter`:
     `FPM = fmul + fsqr + 10 * finv`, plus `jacobian_ops` and limb-weighted linear-algebra `la_fpm`.

## 2. Frozen Round-1 Baselines vs Round-2 Pure-IC Arms

All IC-vs-IC comparisons run head-to-head on identical `(curve, d1, d2, r, seed)` instances across `p in {19, 23, 29, 37, 47}` (`5` seeds per rung):

- **Frozen Round-1 Pure-IC Baselines** (ported verbatim from `crypto#7208..#7314`):
  - `Frozen-R1-B1-IC`: Degree-1 Pellet discriminant + `x^p mod u` + Cantor–Zassenhaus (`1/9! = 1/362,880` splitting wall; capped at `10,000` trials to demonstrate starvation).
  - `Frozen-R1-EngeGaudry-B2-IC`: Frobenius composition chain (`I_9 = 2,620 / 362,880`) + Implicit 2-Core Sparse Wiedemann (`D_cap = 1`).
  - `Frozen-R1-OddPencilSieve-IC`: Odd-model degree-10 function-pencil sieve `R_t(x) = (f_{19} - (v + t u)^2)/u` + collision-bucket synthetic division + Implicit 2-Core Sparse Wiedemann (`D_cap = 1`).
- **Round-2 Pure-IC Candidate Leads**:
  - **R2-L1 (`R2-L1-EvenPade-Deg9-IC`)**: Birational split even-degree model `Y^2 = F_{20}(X)` (`x = x_0 + 1/X`, `y = y_0 Y / X^{10}`) with truncated square-root series `Y_inf(X)` (`deg(F_{20} - Y_inf^2) <= 9`), Half-GCD Padé convergents `(B, r)` (`deg B = k <= 4`, `deg r <= 8 - k`) yielding residual norms `R_Pade(X)` of exact degree `<= 9`, fast even-coordinate `B=2` pre-filtering, and exact regulator column `D_inf = [inf_+] - [inf_-] = 2[P_0 - inf_odd]` (`reg_p0_coeff = 2k + 11 - d_R`).
  - **R2-L2 (`R2-L2-RemainderTree-Batch-IC` + Part B Crossover Sweep)**: Bernstein subproduct / remainder-tree batch smoothness oracle `P_B(x) mod T_U` with cold `P_B(x)` setup charged, swept across `M in {1, 4, 16, 64, 256}` at `p in {29, 47, 101}` (`1,024` candidates each) against `Frozen-R1-Quad2LP-IC` and `Frozen-R1-EngeGaudry-B2-IC`.
  - **R2-L3 (`R2-L3-GrayCode-PadeSieve-IC` + Part C `Phi_9` Plane-Octic `d(9) = 8`)**:
    1. Rank-1 Gray-code sliding-window Padé sieve advancing `t_1(t_2 + 1) = t_1(t_2) + delta_t1` with `0 fmul` and `<= 1 fadd` per factor-base element per step (after one shared Montgomery `batch_inv` per hub divisor).
    2. First end-to-end non-special `Phi_9 : J(C_9) -> J(D'_9)` Brill–Noether plane-octic (`d(9) = 8`, `45` ternary monomials, `Delta alpha = -1/9`) live `2LP` line-section campaign (`p in {199, 257, 401, 521}`) and coordinate-only coupled `(D'_9, C_9)` Sparse Wiedemann DLP (`p = 59`, `5` seeds).
  - **R2-L4 (`R2-L4-BoundedContract-Dcap{2,3,4}-IC` + Part D `R2-L4-OrderFree-CRT-Wiedemann-IC`)**:
    1. Bounded-degree `D_cap in {2, 3, 4}` LP vertex contraction (`max_row_weight <= 40`) prior to Implicit Sparse Wiedemann (`S = M^T W M` + Berlekamp–Massey over `U256`), measured head-to-head against pure 2-core (`D_cap = 1`) on identical harvested relation sets.
    2. Order-free HECDLP (`r_opt = None`) extracting exact `|det(A_j)|` via Multi-Prime CRT (`61`-bit Miller–Rabin-certified primes exceeding `2 * Hadamard(A_j)`) + Sparse Wiedemann, computing `N = gcd(|det(A_j)|)`, stripping cofactor primes via `[N/q] D_1 = 0`, and solving `[d_hat] D_1 = D_2` (`p in {19, 23}`, `5` seeds each).

## 3. Prior Art & Knowledge-Base Citations

- Gaudry / Diem factor bases and index calculus complexity: `source:4b5890d7ce9410cf4c1f9a5b264e617d`.
- Hyperelliptic index calculus with endomorphisms and factor-base structure: `source:7941c3f458dce0001ddcd14423fa8e84`.
- Nagao fall degree and algebraic point decomposition analysis: `source:4daa0de1a067796c4272d7d48ddb30f4`.
- Poincaré embedding degree floor: `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Round-1 higher-genus point-splitting campaign & genus ladder: `crypto#7208..#7314`, `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 predicting `d(9) = ceil(18/3) + 2 = 8`).

## 4. Mandatory Controls & Verification Gates

1. **Same-curve paired-seed A/A control**: `R2-L1` on `p = 23` across disjoint seed blocks `{1..5}` vs `{101..105}`.
2. **Negative controls**: Rejection of off-curve mutated divisors, composite/even orders, and divisors outside the prime-`r` subgroup.
3. **Deterministic replay**: Bitwise-identical `(d_hat, trials, FPM, active_cols)` across repeated runs.
4. **Programmatic policy rejection audit**: Explicit unit and campaign assertions rejecting `j = 0`, `j = 1728`, singular cubics, isotrivial `y^2 = x^{19} + a`, odd-only `f_{19}`, singular `f_{19}`, non-ordinary `Cartier-Manin rank < 9`, anomalous `#Jac = p^9`, low embedding degree (`k <= 12`), and `4 * |B|^2 >= r`.
5. **Reproducibility**: Pure Rust (`edition = "2021"`, zero external crates in `[dependencies]`), `cargo test --release`, `cargo clippy --all-targets -- -D warnings`, `rustfmt --edition 2021 --check`, and `tools/pcc/pcc.py lint-prose`.
