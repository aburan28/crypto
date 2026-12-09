# Round-2 Pure Index-Calculus Genus-8 Divisor Splitting & HECDLP Protocol

## 1. Research Scope & Strict Compliance Rules

This Round-2 study implements and benchmarks four next-generation **pure index-calculus** divisor-splitting and discrete-logarithm architectures for **Genus 8 (`g = 8`)** strictly on **general ordinary non-special curves** — both general asymmetric hyperelliptic curves `C_8: y^2 = f_{17}(x)` and Brill-Noether nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `delta = 13` ordinary nodes, geometric genus `g = C(7, 2) - 13 = 8`). All code is written in standalone zero-dependency pure Rust (`edition = "2021"`, empty `[dependencies]`).

Mandatory rules enforced programmatically before every run:
1. **Strictly General Ordinary Non-Special Curves**:
   - Every hyperelliptic curve `C_8: y^2 = f_{17}(x)` asserts squarefreeness `Delta(f) != 0 (mod p)`, at least 4 non-zero interior coefficients, absence of scaling or reflection automorphism symmetries (`Aut(C_8) = {+/- 1}` — explicitly excluding isotrivial `y^2 = x^{17} + a`, `y^2 = x^{17} + a x`, and CM/cyclic folding), and full ordinary Hasse-Witt / Cartier-Manin matrix rank `rank(M_CM) = 8` (`src/curve.rs`).
   - Every elliptic/cubic cover parameter guard `validate_non_special_elliptic_j(p, a, b)` explicitly rejects singular (`Delta = 0`), `j = 0`, and `j = 1728` curves.
   - Every prime subgroup order `r | #J` asserts primality, non-anomalousness (`#J != p^8` and `r != p`), high embedding degree (`p^k != 1 mod r` for `1 <= k <= 12`), and sub-birthday factor-base ratio `|FB| < 0.5 * sqrt(r)`.
2. **Pure Index Calculus Only (Zero Generic Collision Subroutines)**:
   - Zero generic collision-walk, random-walk, or subgroup-splitting routines appear anywhere in the crate — not even for Jacobian order certification or integer factorization.
   - Exact `#J(C_8)(F_p)` on general hyperelliptic curves (`p >= 19 > 2g + 1 = 17`) is certified purely algebraically via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`) and factored via trial division + Shanks's SQUFOF continued fractions (`src/bigint.rs`).
   - Exact prime subgroup orders on non-hyperelliptic nodal plane octics `J(D'_8)(F_p)` are certified purely via relation-lattice Multi-Prime CRT Sparse Wiedemann (`src/phi8_octic.rs`).
   - All Round-2 leads are evaluated strictly **IC-vs-IC** against frozen Round-1 Pure-IC baselines ported without any generic collision-walk baseline.

Prior art, KB receipts, and Round-1 lineage cited in this protocol:
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry, Diem, and Enge-Gaudry hyperelliptic factor bases)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus and automorphism structure)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Round-1 genus-2..9 Pure-IC baselines (`isogeny-labs/crypto#7208` through `isogeny-labs/crypto#7314`, including Round-1 genus-8 `PR #6930` / `research/hecdlp_point_splitting_g8_20261204/`) and lab theory note `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (`Phi_8` plane octic `d(8) = 8`, `Delta alpha = -1/12`).

## 2. Coordinate-Only Solver Contract & Cold-Stage Cost Model

Every hyperelliptic solver enters exclusively through:

```rust
solve_jacobian_logarithm(curve, d1, d2, r_opt, method, seed)
```

- Inputs consist strictly of the curve `f_{17}`, Mumford divisor coordinates `(d1, d2)`, optional subgroup order `r_opt` (`None` for Order-Free CRT), method tag, and PRNG seed. Zero secret scalar information is passed to any solver.
- Every solver validates `is_valid(d1)`, `is_valid(d2)`, `d1 != O`, subgroup membership when `r_opt = Some(r)`, and `|FB| < 0.5 * sqrt(r)`.
- Before returning any recovered scalar `d_hat`, the solver certifies `[d_hat] d1 == d2` via independent right-to-left scalar multiplication `mul_u256_rtl` on `Jac(C_8)` (and via canonical Khuri-Makdisi divisor-class equivalence `km.equiv` on `J(D'_8)`).
- Every field operation is counted in `FPM = fmul + fsqr + 10 * finv` across all cold stages: `setup_ops` (model change, factor base, Bernstein product tree), `relation_ops`, `la_ops` (2-core peeling, `D_cap` contraction, `U256` or Multi-Prime CRT Sparse Wiedemann), `descent_ops`, and `verify_ops`.

## 3. Experimental Arms (IC-vs-IC)

### Frozen Round-1 Pure-IC Baselines
1. **`Frozen-R1-Quad2LP-IC`**: Cantor walk + Frobenius modular composition `Quad-2LP` + 2-core sparse Wiedemann (`D_cap = 0`).
2. **`Frozen-R1-OddPencilSieve-IC`**: Degree-9 odd-model function-pencil sieve `R_t(x) = (f_{17} - (v + t*u)^2)/u` + batch inversion + walk target descent (`D_cap = 0`).
3. **`Frozen-R1-CollisionTarget-IC`**: Round-1 general-curve champion pairing the degree-9 odd-model pencil sieve with collision-pencil (`t_j == t_k`) target splitting (`D_cap = 0`).

### Round-2 Pure-IC Leads
4. **`R2-L1-SplitEvenPade`**: Birational map of `y^2 = f_{17}(x)` via a rational non-Weierstrass point `P_0 = (x_0, y_0)` to a monic split even-degree model `Y^2 = F_{18}(X)` (`infty_+, infty_- in C(F_p)`) with truncated infinity series `Y_inf(X) = X^9 + ... + c_0` (`deg(F_{18} - Y_inf^2) <= 8`). Half-GCD / Padé convergents `r_k == B_k (V - Y_inf) (mod U)` (`deg B_k = k <= 4`, `deg r_k <= 7 - k`) yield residual norms `R_Pade(X) = ((B_k Y_inf + r_k)^2 - B_k^2 F_{18})/U` of degree `<= 8 = g` (one full degree below Round 1's degree-9 odd pencil), tracking the regulator divisor `D_inf = [infty_+] - [W_0]` as 1 dedicated sparse column.
5. **`R2-L2-BernsteinTree`**: Cold-setup product polynomial `P_B(x) = prod_{x_i in B} (x - x_i)` propagated down a binary subproduct / remainder tree `T_U` of `M` candidate polynomials to batch-classify `0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, and `Quad-2LP` cofactors without per-candidate Frobenius exponentiation on rejected candidates. Benchmarked across batch sizes `M in {1, 4, 8, 16, 32, 64, 128, 256}` and end-to-end on Padé degree-8 residuals.
6. **`R2-L3-GraySieve-Collision`**: Rank-1 binary reflected Gray-code sign-flip sieve over `2^7 = 128` sign patterns sharing a single 8-point Mumford base `U_8(x)` — updating all `2|FB|` pencil slopes in `0 fmul`, `0 finv`, `2 fadd` per Gray step (`< 1 fmul` amortized per FB update including fused batch-inversion setup) — paired with split-even Padé degree-8 and collision-pencil target descent.
7. **`R2-L3-Phi8-PlaneOctic`**: Construction and unconditional algebraic certification over `F_p_bar` (13 ordinary double points with non-zero Hessians, squarefree infinity section, zero extra singularities via interpolated Sylvester resultant GCD) of Brill-Noether nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `g = 8`, `Delta alpha = -1/12`), exact Khuri-Makdisi Jacobian arithmetic on `J(D'_8)(F_p)` (`dim V_1 = 15, V_2 = 37, V_3 = 59`), exhaustive Diem `2LP` line-section threshold census (`p in {101, 127, 251, 509, 1009}`), and live coordinate-only canonical adjoint quintic (`dim K = 8`, `deg 14`) index calculus + algebraic Khuri-Makdisi target descent + sparse Wiedemann DLP solving on `J(D'_8)`.
8. **`R2-L4-Dcap-Contracted` & `R2-L4-OrderFree-CRT`**: Bounded-degree `D_cap in {0, 2, 3, 4}` Markowitz LP pivot contraction (with reverse back-substitution for target descent) compressing active Wiedemann dimension toward `|FB|` without dense fill-in, plus strictly **Order-Free HECDLP** (`r_opt = None`) recovering both unknown exact prime order `r` and `d_hat` via Multi-Prime CRT Sparse Wiedemann + Wang Rational Reconstruction across independent full-rank square submatrices.

## 4. Benchmark Tracks & Mandatory Controls

- **Track 1**: Multi-rung general ordinary hyperelliptic IC-vs-IC ladder (`p in {19, 23, 31, 43, 59, 71}`, 5 seeds per rung, identical curves & challenges across all arms).
- **Track 2**: R2-L1 Split Even-Model Padé degree-`<= 8` vs Odd-Model degree-9 smoothness & `FPM/rel` microbenchmark (`p in {23, 31, 43, 59, 71, 101}`).
- **Track 3**: R2-L2 Bernstein subproduct/remainder-tree batch crossover sweep (`M in {1, 4, 8, 16, 32, 64, 128, 256}`, `p in {23, 31, 43, 59, 71, 101}`).
- **Track 4**: R2-L3 `Phi_8` nodal plane-octic Diem line census (`p in {101, 127, 251, 509, 1009}`) + live coordinate-only DLP solves on `J(D'_8)` (`p in {101, 127}`, including live Order-Free CRT on `J(D'_8)(F_{101})`).
- **Track 5**: R2-L4 `D_cap in {0, 2, 3, 4}` contraction ablation on identical frozen relation matrices (`p in {23, 31, 43, 59, 71}`).
- **Track 6 Controls**: A/A paired-seed control (5 pairs at `p = 43`), 12 solver negative controls + 7 curve/subgroup exclusion assertions, and 4 bitwise deterministic replay checks [pcc:unverified].
