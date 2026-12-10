# Round-3 Pure Index-Calculus Genus-8 Frontier Protocol

## 1. Research Scope & Strict Compliance Rules

This Round-3 study implements and benchmarks four frontier **pure index-calculus** divisor-splitting and discrete-logarithm architectures for **Genus 8 (`g = 8`)** strictly on **general ordinary non-special curves** — general asymmetric hyperelliptic curves `C_8: y^2 = f_{17}(x)` (`Aut(C_8) = {+/- 1}`, Cartier-Manin rank `8`) and Brill-Noether 13-nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `delta = 13` ordinary double points, geometric genus `g = C(7, 2) - 13 = 8`). All code is written in standalone zero-dependency pure Rust (`edition = "2021"`, empty `[dependencies]`).

Mandatory rules enforced programmatically before every run:
1. **Strictly General Ordinary Non-Special Curves**:
   - Every hyperelliptic curve `C_8: y^2 = f_{17}(x)` asserts squarefreeness `Delta(f) != 0 (mod p)`, at least 4 non-zero interior coefficients, absence of scaling or reflection symmetries (`Aut(C_8) = {+/- 1}`, excluding isotrivial `y^2 = x^{17} + a`, `y^2 = x^{17} + a x`, and cyclic/CM folding), and full ordinary Cartier-Manin matrix rank `rank(M_CM) = 8` (`src/curve.rs`).
   - Elliptic/cubic cover guards `validate_non_special_elliptic_j(p, a, b)` explicitly reject singular (`Delta = 0`), `j = 0`, and `j = 1728` curves.
   - Every prime subgroup `r | #J` asserts primality, non-anomalousness (`#J != p^8` and `r != p`), embedding degree `> 12` (`p^k != 1 mod r` for `1 <= k <= 12`), and sub-birthday factor-base size `|FB| < 0.5 * sqrt(r)`.
2. **Strictly Pure Index Calculus (Zero Generic Collision Subroutines)**:
   - Zero generic collision-walk, random-walk, or subgroup-splitting routines appear anywhere in `src/` — not even for Jacobian order certification or integer factorization.
   - Exact `#J(C_8)(F_p)` (`p >= 19`) is certified purely algebraically via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`) and factored via trial division + Shanks's SQUFOF (`src/bigint.rs`); exact prime subgroups on `J(D'_8)(F_p)` are certified via relation-lattice Multi-Prime CRT Sparse Wiedemann (`src/phi8_octic.rs`).
   - All Round-3 leads are evaluated strictly **IC-vs-IC** against frozen Round-2 Pure-IC champions.

Prior art, KB receipts, and Round-1 / Round-2 lineage cited in this protocol:
- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry, Diem, and Enge-Gaudry hyperelliptic factor bases)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with endomorphisms)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Round-1 genus-2..9 baselines (`isogeny-labs/crypto#7208`..`#7314`, `PR #6930`), Round-2 genus-2..9 Pure-IC champions (`isogeny-labs/crypto#7436`..`#7443`, `PR #7422`, `workspace#481` `RES-hecdlp-pure-ic-round2-g2-g9-20261208`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## 2. Coordinate-Only Solver Contract & Honest Cold-Stage Cost Model

Every hyperelliptic solver enters exclusively through `solve_r3_jacobian_logarithm(curve, d1, d2, r, method, seed)` or `solve_order_free_multi_target(curve, d1, targets, d_cap, seed)` (with `r` unknown), and every plane-octic solver enters through `solve_phi8_node_enhanced_dlp(octic, km, d1, d2, r_opt, d_cap, seed)`:
- Inputs consist strictly of public curve coefficients, divisor coordinates `(d1, target(s))`, optional subgroup order `r_opt`, method tag, and PRNG seed — zero secret scalar leakage.
- Every recovered scalar `d_hat` is certified via independent right-to-left scalar multiplication `[d_hat] d1 == d2` on `Jac(C_8)` (`mul_u256_rtl`) or canonical Khuri-Makdisi divisor-class equivalence `km.equiv` on `J(D'_8)`.
- All cold stages (setup, model map, factor base, product tree, relation collection, 2-core / `D_cap` contraction, linear algebra, target descent, verification) are charged in `FPM = fmul + fsqr + 10 * finv`, with **all NTT butterfly multiplications, inverse scalings, and Garner CRT multiplications charged honestly 1-for-1 as `fmul`**.

## 3. Experimental Arms (Strictly IC-vs-IC vs Frozen Round-2 Champions)

### Frozen Round-2 Pure-IC Baselines
1. **`Frozen-R2-SplitEvenPade-IC`**: Unsieved split-even `Y^2 = F_{18}(X)` Half-GCD/Padé degree-`<= 8` solver + scalar Wiedemann (`D_cap = 0`).
2. **`Frozen-R2-OddGraySieve-IC`**: Odd-model degree-9 rank-1 Gray-code sieve (`128` Gray steps/tuple) + scalar Wiedemann (`D_cap = 0`).
3. **`Frozen-R2-OddGray-Dcap3-IC`**: Round-2 overall genus-8 champion pairing the odd-model degree-9 Gray-code sieve with `D_cap = 3` contraction + scalar Wiedemann.
4. **`Frozen-R2-Schoolbook-RemTree` & `Frozen-R2-Frobenius-Quad2LP`**: Round-2 Bernstein remainder tree and per-candidate Frobenius `Quad-2LP` baselines for Track 2.

### Round-3 Pure-IC Frontier Leads
5. **`R3-L1-NTT-RemainderTree`** (`src/ntt_tree.rs`): Zero-dependency 2-prime NTT (`P1 = 998_244_353`, `P2 = 1_004_535_809`, Garner CRT in `u128 -> mod p`) + Newton power-series reciprocal division (`rev(B)^{-1} mod x^k`) for `O(M log^2 M)` subproduct and remainder trees, benchmarked across `p in {71, 151, 307, 607, 1009}` (`|FB| = 41..510+`) and `M in {16, 64, 256, 512}` with `100%` classification parity verification.
6. **`R3-L2-EvenGray-Dcap{0,3}`** (`src/even_gray_sieve.rs`): Fused split-even (`Y^2 = F_{18}(X)`) degree-`<= 8` Gray-code Padé norm sieve. Because `Y_inf(X) = X^9 + ... + c_0` breaks global negation symmetry, every 8-point affine tuple `U_8` sweeps **all `2^8 = 256` distinct binary-reflected Gray-code sign patterns**, updating all non-base evaluations `A_sigma(X_k)` in **`0 fmul`, `0 finv`, `1 fadd`** per FB point, screening linear hits directly in `0 fmul`, and applying the exact zero-root parity/degree cutoff to every degree-`<= 8` residual while tracking regulator `D_inf = [P_0] - [infty_odd]`.
7. **`R3-L3-Phi8-NodePencil`** (`src/phi8_node_pencil.rs`): Rotating line pencils `L_{nu, t}` through each of the 13 certified ordinary double points of `D'_8 subset P^2` (`d(8) = 8, delta = 13, g = 8`) drops smooth residual intersection degree from `8` to `6` (**`56x` smoothness jump from `1/8!` to `1/6!`**), complemented by the 2-dimensional 13-node adjoint quartic `g^1_6` pencil (`4*8 - 13*2 = 6`). Verified via explicit Khuri-Makdisi algebraic correspondence homomorphism certificates and multi-rung live coordinate-only DLP solves on `J(D'_8)` across `p in {73, 101, 127, 151}` (including Order-Free `r_opt = None` at `p = 101`).
8. **`R3-L4-BlockWiedemann-BW4` & `R3-L4-OrderFree-MultiTarget`** (`src/block_wiedemann.rs`, `src/solvers.rs`): Pure-Rust **Block Wiedemann (`b = 4`)** with Beckermann-Labahn iterative Matrix Berlekamp-Massey over `F_r^{4x4}[x]` cutting sequential `SpMV` passes by `~4x` on `D_cap`-contracted matrices (`R3-L4-OddGray-BW4-Dcap3` and `R3-L4-EvenGray-BW4-Dcap3`), plus **Order-Free (`r_opt = None`) Full-Kernel Multi-Target HECDLP** recovering `K in {1, 4, 16}` independent targets from a single cold relation + CRT order certification + `BW4` kernel build [pcc:unverified].

## 4. Benchmark Tracks & Mandatory Controls

- **Track 1**: Multi-rung general ordinary hyperelliptic IC-vs-IC ladder (`p in {23, 31, 43, 59, 71}`, 5 seeds/rung).
- **Track 2**: R3-L1 Multi-Prime NTT Remainder Tree vs Frozen-R2 Remainder Tree & Frobenius (`p in {71, 151, 307, 607, 1009}`, `M in {16, 64, 256, 512}`, `100%` parity).
- **Track 3**: R3-L2 Fused Split-Even Gray Sieve (`deg <= 8`) vs Frozen-R2 Odd Gray Sieve (`deg 9`) microbenchmark (`p in {23, 31, 43, 59, 71, 101}`).
- **Track 4**: R3-L3 `Phi_8` Node-Anchored (`deg 6`) + Adjoint Quartic vs Diem (`deg 8`) census (`p in {73, 101, 127, 151, 251, 509, 1009}`), explicit correspondence homomorphism certificates, and live `J(D'_8)` DLP solves (`p in {73, 101, 127, 151}`).
- **Track 5**: R3-L4 Block Wiedemann (`b = 4`) vs Scalar Wiedemann SpMV pass ablation (`p in {23..71}`) + Order-Free (`r = None`) Multi-Target (`K in {1, 4, 16}`) amortization (`p in {23, 31, 43}`).
- **Track 6 Controls**: A/A paired-seed control (5 pairs at `p = 43`), `12/12` negative solver controls, `7/7` curve/subgroup exclusion guards, and `4/4` bitwise deterministic replays [pcc:unverified].
