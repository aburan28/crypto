# Genus-3 Hyperelliptic Divisor Splitting & Index Calculus Protocol

## 1. Objective & Mathematical Scope

This study evaluates four algorithmic leads for the discrete logarithm problem in degree-0 divisor class groups `Jac(C_3)(F_p)` of smooth imaginary genus-3 hyperelliptic curves `C_3: y^2 = f_7(x)` (monic squarefree septics) over odd prime fields `F_p`, together with cyclic curves `C_{3,a}: y^2 = x^7 + a` over primes `p = 1 (mod 14)` whose exact Jacobian group orders are certified in `u128` via `Z[zeta_7]` Jacobi sums. All measurements use pure Rust (`edition = "2021"`, zero external dependencies) and identical op-counting rules across every arm.

## 2. Coordinate-Only Solver Contract

Every solver entrypoint conforms to:

```rust
pub fn solve(
    curve: &Genus3Curve,
    d1: &MumfordDiv3,
    d2: &MumfordDiv3,
    r: u128,
    seed: u64,
    method: SolverMethod,
) -> SolveReceipt
```

- Inputs are strictly public Mumford coordinates `(d1, d2)` on `Jac(C_3)(F_p)`, curve coefficients `f_7`, prime subgroup order `r`, PRNG seed, and arm configuration. No planted scalar witness `d` or cofactor `h` is passed to `solve`.
- Before accepting any recovered scalar `d_hat`, `solve` checks `is_valid_divisor(d1)`, `is_valid_divisor(d2)`, `[r] d1 == 0`, `[r] d2 == 0`, and `[d_hat] d1 == d2` in `Jac(C_3)(F_p)`, charging every group operation to `verify_ops`.

## 3. Exact Cost Accounting

Every arm charges all field operations in `F_p` and scalar modular operations in `F_r` across six disjoint phases: `setup_ops`, `walk_ops`, `split_ops`, `ind_ops`, `la_ops`, and `verify_ops`.

- Base counters: `fmul` (field/scalar multiplications), `fsqr` (field squarings), `fadd` (modular additions/subtractions, sieve counter updates, and graph/peel bookkeeping), and `finv` (field/scalar modular inversions).
- Primary cost unit: `FPM = fmul + fsqr + 10 * finv`.
- Sensitivity band: `priced(w) = FPM + w * fadd` reported at `w in {0.0, 0.1, 1.0}`.
- All rejected splitting trials, prefilter evaluations, root-extraction operations, sieve hits and clears, graph reductions, peeling passes, Wiedemann matrix-vector products, Berlekamp-Massey steps, and final scalar-witness checks are fully charged.

## 4. Arms & Leads

1. **Baselines**:
   - `Baseline-IC-Full`: Standard Cantor composition/reduction, Pellet-Stickelberger parity prefilter `chi(disc u) = +1`, schoolbook `x^p mod u`, randomized Cantor-Zassenhaus root extraction, full degree-1 factor base, and sparse Wiedemann mod `r`.
   - `Baseline-IC-2LP-Tree`: Standard Cantor + Pellet + schoolbook `x^p mod u` + randomized CZ over GTTD factor base `|FB| = ceil(c_base * p^{2/3})` with rooted BFS spanning-tree 2LP elimination (`2LP-Tree`).
   - `Baseline-Rho`: Distinguished-point negation-class Pollard rho over `{D, -D}` on `Jac(C_3)(F_p)` using the exact same `(curve, d1, d2, r, seed)` challenges.
2. **Lead G3-L1 (Cubic `(3)`-Cycle Elimination, Zero-CZ Vieta Root Extraction & `Quad-1LP`)**:
   - `G3-L1-UnrolledFrob`: Unrolled register degree-3 Frobenius `x^p mod u` + deterministic linear-factor shift + Vieta quadratic completion.
   - `G3-L1-ZeroCZ`: Depressed-cubic discriminant + Lucas/scalar cubicity screen eliminating `(3)`-cycle false positives in `1.5-2 FPM/bit` + deterministic Adleman-Manders-Miller 3-Sylow cube-root extraction (valid for all `p > 3`, including `3 | (p - (-3|p))/3`) + Vieta quadratic completion.
   - `G3-L1-Quad1LP`: Harvests both `(1,1,1)` splits and `(1,2)` divisors (`chi(disc u) = -1`, `3x` more frequent than `(1,1,1)`), canonicalizing irreducible quadratic divisors `[Q_2(x), +-V_0(x)]` (`deg Q_2 = 2`, `chi(disc Q_2) = -1`) as signed 1LP vertices.
3. **Lead G3-L2 (Unrolled Degree-3 Projective Addition + `W`-Lane Batched Montgomery Walk)**:
   - Unrolled single-inversion projective degree-3 composition/reduction (exploiting monic `f_7` so Reduction 2 uses zero inversions) run across `W = 32` parallel walk lanes sharing `1 finv` per step via Montgomery simultaneous inversion.
4. **Lead G3-L3 (Nagao Quartic-Residual Pencil Sieve)**:
   - Zero-group-operation relation sieve over `R_t(x) = (f_7 - (v + t u)^2)/u` (`deg R_t = 4`) from 1-inversion 3-point Lagrange families, batched FB inversion, algebraic elementary-symmetric-sum (`e_1, e_2`) extraction of `0LP`/`1LP`/`2LP` cofactors, and two-row generator/target individual-logarithm descent.
5. **Lead G3-L4 (Shortest-Cycle BFS & Implicit 2-Core Unmaterialized Wiedemann + `c_base` Tuning)**:
   - Head-to-head comparison of `2LP-Tree` (`SpanningTreeGttd`), `2LP-ShortCycleBFS` (LP 2-core peel + online gain-graph shortest-cycle BFS + odd-gain cycle pinning), and `2LP-Implicit2Core` (joint FB+LP 2-core peel + zero-fill unmaterialized `[A_FB | B_LP | c_t]` coordinate Wiedemann) across `c_base in {0.8, 1.0, 1.5}`.

## 5. Preregistered Rung Ladder & Controls

- **General monic septic ladder**: `p in {127, 257, 521, 1031, 2053}`, `6` deterministic independent curve/target seeds per rung (`30` instances total), certified via exact Cartier-Manin / Hasse-Witt `det(I_3 - T W) mod p` + Weil-interval lift + 24-divisor annihilation checks.
- **Cyclic Jacobi-sum ladder**: `y^2 = x^7 + a` over `p in {127, 281, 547, 1009, 2017}` (`p = 1 mod 14`), `6` seeds per rung, certified via exact `Z[zeta_7]` Jacobi-sum norms in `u128`.
- **Controls**:
  - **A/A control**: Paired disjoint solver seed streams on identical `p = 521` targets (`6` instances).
  - **Negative controls**: Mutated off-curve target divisor, non-subgroup target divisor (`[r] d2 != 0`), and identity base divisor must all return `recovered_d = None` with explicit rejection reasons.
  - **Deterministic replay**: Identical seed re-execution must match bitwise on `recovered_d`, `total_ops`, and `matrix_nnz`.
