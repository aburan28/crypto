# Protocol: Genus-9 (`g = 9`) Divisor Splitting and Hyperelliptic Curve Index Calculus

**Date:** 2026-12-05
**Worktree / Branch:** `codex/hecdlp-point-splitting-g9-20261204` (tracking draft PR `isogeny-labs/crypto#6931`)
**Implementation:** 100% pure Rust (`edition = "2021"`, empty `[dependencies]`), crate `hecdlp_point_splitting_g9_20261204`.

## 1. Scientific Scope and Prior-Art Provenance

At genus `g = 9`, a smooth imaginary hyperelliptic curve `C_9 : y^2 = f_{19}(x)` over `F_p` has Jacobian cardinality `#Jac(C_9)(F_p) ~ p^9`. Generic random-walk index calculus over degree-1 places (`B = 1`) encounters the `1 / 9! = 1 / 362,880` (`0.000276%`) complete-splitting wall, while generic collision search scales as `O~(p^{4.5})`.

Prior art and internal lab provenance audited before execution:
- KB `catalog.sqlite`:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry and Diem factor-base structure and hyperelliptic/non-hyperelliptic index calculus).
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic curve index calculus with endomorphisms / automorphisms).
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree analysis and polynomial-pencil sieving).
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor).
- Internal lab notes:
  - `crypto:src/cryptanalysis/genus_ladder.rs` (capped at `MAX_GENUS = 5`).
  - `workspace:docs/notes/higher-genus-20261121/README.md` (contained no genus-9 benchmark runs; genus-11 over `F_{139}` exhausted its trial budget).
  - `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 predicts that the genus-9 polynomial-cubic `(2^9)`-isogeny `Phi_9 : J(C_9) -> J(D'_9)` maps onto an irreducible Brill-Noether plane octic of exact degree `d(9) = ceil(18/3) + 2 = 8`, reducing the asymptotic 2LP exponent from `16/9` to `5/3`, `Delta alpha = -1/9`).

## 2. Coordinate-Only Interface and Exact Accounting Contract

1. **Zero Secret Leakage:** The solver entry point `solver::solve(curve, d1, d2, r, config, seed)` receives strictly the curve polynomial `f_{19}(x)`, Mumford divisor coordinates `(d1, d2)` in `Jac(C_9)(F_p)`, odd prime subgroup order `r` (`U256`), algorithm configuration, and deterministic PRNG seed. No planted scalar witness is passed into `solver.rs`.
2. **Exact Group-Order Certification (Algebraic Only):**
   - Cyclic curves `y^2 = x^{19} + a` over `p == 1 mod 38` (`p in {191, 229, 419, 457}`): exact cyclotomic Jacobi-sum norm `#Jac(C_9)(F_p) = N_{Q(zeta_{19})/Q}(1 - pi_1)` in `Z[zeta_{19}]`, checked by `[#Jac] D == 0` on 5 independent random divisors.
   - General monic curves `y^2 = f_{19}(x)` over `p in {19, 23, 29, 37, 47}`: exact `p`-adic Monsky-Washnitzer (Kedlaya) Frobenius matrix and degree-18 Weil `L`-polynomial `L_C(T) in Z[T]`, cross-checked against `#C_9(F_p)`, the functional equation `c_{18-k} == p^{9-k} c_k`, and `[#Jac] D == 0` on 5 random divisors.
3. **Unified Operation Counter (`OpCounter`):** Every prime-field multiplication (`fmul`), squaring (`fsqr`), addition/subtraction/negation (`fadd`), and inversion (`finv`) across prefilters, failed smoothness trials, root finding, sieve updates, linear algebra (`ModR` weighted by squared `64`-bit limb width), target bridging, and final scalar verification is charged into `FPM = fmul + fsqr + 10 * finv`.
4. **Verification Gate:** Before returning `Ok(SolveReceipt)`, every arm validates `curve.is_valid_divisor`, `[r] d1 == 0`, `[r] d2 == 0`, and `[d_hat] d1 == d2` directly on `Jac(C_9)(F_p)` [pcc:unverified].

## 3. Investigated Genus-9 Leads and Matched Baselines

- **Baseline-IC-B1:** Random Cantor walk + Pellet-Stickelberger discriminant parity prefilter + `x^p mod u` + Cantor-Zassenhaus over degree-1 places (`1 / 362,880` splitting rate), demonstrating starvation at `g = 9`.
- **Baseline-Rho:** Distinguished-point negation-map (+ optional `zeta_{19}` automorphism) Pollard rho on `Jac(C_9)(F_p)`, calibrated end-to-end on matched small prime subgroups and budget-capped on large subgroups.
- **Lead G9-L1 (`Quad-1LP`, `Quad-2LP`, `Enge-Gaudry B=2`, & `B=3` Frobenius Composition Chain):** Squarefree decomposition + `h_1 = x^p mod w`, `g_1 = gcd(h_1 - x, w)`, modular composition `h_2 = h_1(h_1) mod (w/g_1)`, `g_2 = gcd(h_2 - x, w/g_1)`, and optional `h_3 = h_1(h_2) mod w_rem`. Every extracted quadratic `Q_2(x)` is explicitly checked for irreducibility (`deg Q_2 == 2`, Legendre symbol `-1`) and canonicalized to `+-V_0(x)` with `V_0^2 == f_{19} mod Q_2`.
- **Lead G9-L2 (Degree-10 Function-Pencil Sieve + 10-Tuple Single-Step Reduction + Collision-Pencil Target Splitter):** Zero-group-op function pencil `R_t(x) = (f_{19} - (v + t u)^2)/u` over 9-tuple smooth hubs with Montgomery batch inversion (`1 finv` per hub), Enge-Gaudry 10-tuple smooth-input single-step reduction (`deg 10 -> deg <= 9`), and `m >= 2` collision-bucket target splitting (`residual deg 10 -> 10 - m <= 8, 7, 6`).
- **Lead G9-L3 (Polynomial-Cubic `(2^9)`-Isogeny `Phi_9 : J(C_9) -> J(D'_9)` & Brill-Noether Plane-Octic `d(9) = 8`):** Constructs smooth `C_9 : y^2 = T(h(x))/W(x)` (`deg W = 10, deg F = 20`) and odd model `Y^2 = f_{19}(X)`, evaluates canonical trace differentials `Pi_9 = [psi_0 : psi_1 : psi_2]`, checks nullities at degrees `1..8` (`d(9) = 8`, 45 ternary monomials), checks `Phi_9_hat(Phi_9(P)) == [2] P` and additive homomorphism on `Jac(C_9)`, checks 8-point plane-octic line-section pullbacks, and measures degree-6 line-section `Quad-2LP` smoothness rate.
- **Lead G9-L4 (`Zeta_{19}` Automorphism-Equivariant Orbit Folding + Implicit 2-Core Unmaterialized Sparse Wiedemann):** Folds both degree-1 and irreducible-quadratic prime divisors by `19x` under `phi_zeta(x, y) = (zeta x, y)` using the publicly computed eigenvalue `lambda` (`phi_zeta(d1) == [lambda] d1`), paired with iterative 2-core pruning and unmaterialized `S = M^T W M` Berlekamp-Massey Sparse Wiedemann over `U256` (`ModR`), plus a head-to-head `2LP-Tree` vs `Implicit-2Core` fill audit.

## 4. Preregistered Ladders and Mandatory Controls

1. **Part A (`S_9` Splitting Census):** `5,000` random squarefree degree-9 polynomials over `F_{191}`.
2. **Part B (General Monic Ladder):** `p in {19, 23, 29, 37, 47}`, `5` independent seeds per rung (`25` instances).
3. **Part C (High-Bit Cyclic `Zeta_{19}` Ladder):** `y^2 = x^{19} + 1` at `p in {191, 229}` (`#Jac` `68..71` bits, `5` seeds per rung) plus exact Jacobi-sum certificates at `p in {419, 457}` (`78..80` bits).
4. **Part D (Matched Small-Subgroup Calibration):** `p in {19, 23, 29}` with odd prime subgroup `r in [300, 30_000]`, `5` seeds per rung, cross-validating identical scalar outputs between `Baseline-Rho` and `Lead-G9-L2-PencilSieve`.
5. **Part E (`Phi_9` Plane-Octic Suite):** `p in {199, 257, 521}`.
6. **Part F (Controls):** Paired independent-seed A/A check on `p = 191` (`5` pairs), negative controls (`10` mutated off-curve and cofactor-shifted non-subgroup inputs cleanly rejected), and bitwise deterministic replay (`5/5` exact matches across `d_hat`, `trials`, and `OpCounter`).
