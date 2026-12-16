# Protocol: Binary Koblitz Curve Pure Index Calculus (`koblitz_pure_ic_20261213`)

## 1. Curve & Algorithm Scope (Fail-Closed Programmatic Guards)

- **Target family:** Strictly ordinary binary Koblitz curves
  `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1` (`a in {0, 1}`, `b = 1`, `n` odd prime),
  which satisfy `Delta = 1 != 0` and `j(E_a) = 1 != 0, 1728 (mod 2)` (ordinary, non-supersingular).
- **Mandatory guards (`src/koblitz.rs`, `src/solver.rs`):**
  1. Reject singular (`b = 0`), supersingular (`a_1 = 0`, `j = 0`), anomalous (`#E_a = 2^n` or `r = 2`), and low-MOV (`k <= 12`, e.g., `E_0 / F_{2^11}` `k = 1` and `E_1 / F_{2^13}` `k = 3`).
  2. Enforce `4 * |B_pts|^2 < r` even on the unfolded point factor-base size `|B_pts| = 2 * n * K` (`|B_pts| / sqrt(r) < 0.50`).
  3. **100% Pure Index Calculus (`IC-vs-IC` only):** Zero BSGS, zero group-walk / collision-walk / MITM / subgroup subroutines anywhere; `descent_walk_steps == 0` strictly enforced on every solve; secret scalar `d` is never passed to any solver API; every recovery is independently checked via `[d_hat] G == Q` on `E_a(F_{2^n})`.

## 2. Five Measured Research Tracks (`K1..K5`)

1. **Track K1 (Chain-Free Symmetrized `S_4 / S_5` vs Chained-`S_3`):** Evaluates our exact `E_2`-free characteristic-2 identity `S_4(E_1, E_3, E_4) = (E_3^2 + E_1^2)^2 + (E_3^2 + E_1^2 * E_4) * (E_4 + 1)` and exact 5-summand `S_5` resultant across `n in {11, 13, 17}`, comparing Chained-`S_3`, direct-`x` `S_4`, and elementary-symmetric `(e_1, e_2, e_3)` `S_4` under our bit-packed `F_2` Macaulay / MutantXL solver (reporting FFD, `d_solv`, `max_cols`, and `u64` word-XOR ops).
2. **Track K2 (`2E`-Coset Trace-Bit Confinement `Tr(x) = a`):** Measures exact `S_3` root coset retention on `V_tr = { x : Tr(x) = a }` vs unaligned prefix `V` across `n in {13, 17, 19, 23, 37, 41}`.
3. **Track K3 (Type-II ONB vs Polynomial Basis + `ECC2K-130` `n = 131` Density Audit):** Constructs exact Type-II ONB (`p = 2n + 1` prime, `2n - 1` complexity, `0`-gate cyclic shift squaring) for `n in {11, 23, 29, 41, 53, 131}`, comparing Weil-descent FFD / `d_solv` / XOR ops on isomorphic subspaces and Frobenius-contiguous cyclotomic windows plus exact quadratic density at `n = 131` (`ell in {16, 24, 33, 44, 65}`).
4. **Track K4 (Target-Free Precomputed Relative Macaulay Reuse & Fixed-`n` Surplus Separation):** Measures online and cold XOR work reduction from precomputing the reduced basis of `S_3(x_1, x_2, u) = 0` once across `16` unseen targets (`n in {11, 13, 17}`), plus fixed-`n` hybrid-guess separation (`n in {19, 23}`, `guess_bits in {0, 1, 2}`) `[pcc:unverified]`.
5. **Track K5 (Cold End-to-End Zero-Walk Koblitz Pure-IC Ladder & Order-Free CRT):** Benchmarks `Baseline-Prefix-Unfolded-ScalarBW1`, `Prefix-OrbitFolded-ScalarBW1`, `Trace2E-OrbitFolded-ScalarBW1`, and `Trace2E-OrbitFolded-SGE-DelayedBW{4,8}` across `n in {19, 23, 31, 37}` (up to `28`-bit `r = 230,603,167`), plus Order-Free (`r = None`) Unimodular `Z`-SGE CRT (`K in {1, 4, 16, 32}`), paired A/A controls, negative controls, and the ePrint 2026/384 `delta`-census.

## 3. Claim Boundary

All empirical metrics are `[pcc:unverified]` public known-answer measurements in `receipts/koblitz_pure_ic_campaign.json` (zero-byte bitwise `--out` replay). No sub-generic asymptotic breakthrough or production key-recovery claim is made.
