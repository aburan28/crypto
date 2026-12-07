# Protocol: Genus-4 Mumford Divisor Splitting and Jacobian Index Calculus

## 1. Objective and Scope

This protocol freezes the mathematical definitions, operation-counting rules, seed panels, and validation controls for evaluating four Genus-4 (`g = 4`) Mumford divisor-splitting and Jacobian index-calculus (`HECDLP`) leads over prime fields `F_p` in pure Rust (`edition = "2021"`, zero external crate dependencies) `[pcc:unverified]`.

All experiments run on public synthetic curves `C_4 : y^2 = f_9(x)` (`deg f_9 = 9`, monic and squarefree) across two complementary five-rung ladders:
1. **Cyclic Jacobi-Sum Ladder** (`C_4 : y^2 = x^9 + a` over `p in {109, 199, 397, 739, 1459}`, `p == 1 mod 18`, `5` independent seeds per rung): exact `u128` Jacobian cardinality `#J(C_4)(F_p) = N_prim * N_sub` certified via cyclotomic Jacobi sums in `Z[zeta_9]` and checked on 16 random divisors `[pcc:unverified]`.
2. **General Monic Nonic Ladder** (`C_4 : y^2 = f_9(x)` irreducible dense monic nonics over `p in {83, 127, 251, 509, 1021}`, `5` independent seeds per rung): exact `u128` Jacobian cardinality `#J(C_4)(F_p)` certified via `N_1, N_2`, the `4 x 4` Hasse-Witt / Cartier-Manin matrix `det(I_4 - T M) == L(T) (mod p)`, parity narrowing (`#J == 1 mod 2` for irreducible `f_9`), and multi-divisor annihilation checks `[pcc:unverified]`.

## 2. Prior Art and Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry / Gaudry-Thome-Theriault-Diem (GTTD) double-large-prime (`2LP`) factor-base sizing `|FB| = Theta(p^{1 - 1/g}) = Theta(p^{3/4})` giving `O~(p^{3/2})` complexity at `g = 4` vs `O~(p^2)` generic square-root algorithms.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus with endomorphisms and cyclic automorphisms (`log(zeta P) == lambda log(P) mod r`).
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao residual-function pencils and degree-fall divisor decomposition.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare-factor embedding floor and abelian subvariety decomposition.
- `source:2d3669196affd19d5c651097061df1a6`: Higher-genus (`g = 3, 4`) explicit algebraic curve correspondences and isogenies.
- `crypto:src/cryptanalysis/genus_ladder.rs`: Baseline Pellet-Stickelberger discriminant parity prefilter (`chi(disc u) = +1`), which at `g = 4` passes `(1, 3)` (`8/24`) and `(2, 2)` (`3/24`) alongside `(1, 1, 1, 1)` (`1/24`), incurring a `91.7%` (`11/12`) false-positive rate.
- `crypto:src/cryptanalysis/genus_ladder_sieve.rs`: Line 53 `REL_FB = 5` structural cap that restricted `g = 4` function-pencil sieving to `1LP` because `2g - 1 = 7 > 5`.
- `workspace:docs/notes/hyperelliptic-ic-20261122/README.md`: Documentation that `3LP` structured Gaussian elimination degrades at `g = 4` while low-fill `2LP` kernel solvers remain open.
- `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/REPORT.md`: Prior `Phi_4` quintic transfer study; the present protocol focuses strictly on general and cyclic native `Jac(C_4)` divisor splitting and HECDLP.

## 3. Leads Under Evaluation

1. **Lead G4-L1 (`G4-L1a-Ferrari-Full`, `G4-L1a-Ferrari-2LP`, `G4-L1b-Quad1LP`)**:
   - **(a) Depressed Euler-Ferrari Cubic Resolvent + Deterministic Zero-CZ Quartic Splitting**: Depresses `u(x)` to `y^4 + P y^2 + Q y + R`, forms Euler's resolvent `E(W) = W^3 + 2P W^2 + (P^2 - 4R) W - Q^2` (`disc(E) == disc(u)`), screens `(1, 3)` in `O(log p)` field multiplications via Cardano `F_p` cube-root (`p == 1 mod 3`) or Lucas `V_m` (`p == 2 mod 3`, `2 FPM/bit`), screens `(2, 2)` via three quadratic-character lookups on `(W_1, W_2, W_3)`, and extracts all four `F_p` roots deterministically without randomized Cantor-Zassenhaus loops `[pcc:unverified]`.
   - **(b) `Quad-1LP` (`(1, 1, 2)` Cycle Type)**: On `chi(disc u) = -1` (`(1, 1, 2)` vs `(4)`), runs one Frobenius `h_1(x) = x^p mod u(x)` and one `g_1(x) = gcd(h_1(x) - x, u(x))`; when `deg g_1 == 2`, certifies irreducibility of `q_rem = u / g_1` (`chi(disc q_rem) == -1`) and canonicalizes `[q_rem, +-v mod q_rem]` as a signed prime-divisor large-prime vertex (`6x` higher raw yield than `(1, 1, 1, 1)`).
2. **Lead G4-L2 (`G4-L2-Sieve-2LP`)**:
   - Unrestricted Genus-4 quintic-residual pencil sieve `R_t(x) = (f_9(x) - (v(x) + t u(x))^2) / u(x)` (`deg R_t = 5`, up to `2g + 1 = 9` places per relation), removing the `REL_FB = 5` limit of `genus_ladder_sieve.rs` `[pcc:unverified]`.
   - Performs zero Jacobian group operations during relation collection, uses Montgomery simultaneous inversion over `u(x_c)` across the factor base, extracts `0LP`, `1LP`, and `2LP` cofactors algebraically from Vieta symmetric sums `(e_1, e_2)`, and recovers target discrete logarithms via core-aware two-row bridging (`[alpha] D_1` anchor rows and `D_2 + [beta] D_1` target rows) `[pcc:unverified]`.
3. **Lead G4-L3 (`G4-L3-BatchWied-2Core`)**:
   - Combines `W = 32`-lane simultaneous batched-inversion Cantor addition (`6` batch inversions shared across `32` parallel walk lanes, bitwise equivalent to scalar Cantor) with an implicit 2-core unmaterialized `[A_FB | B_LP]` sparse operator, `nnz`-nonincreasing degree-2 LP splicing, and single-pass coordinate Wiedemann modulo `r` (`u128`), avoiding spanning-tree path-materialization fill `[pcc:unverified]`.
4. **Lead G4-L4 (`G4-L4-Zeta9-Fold`, `G4-L4-Zeta9-Sieve`)**:
   - Folds the degree-1 factor base under `phi_zeta : (x, y) -> (zeta x, y)` on `y^2 = x^9 + a` (`p == 1 mod 18`, `r == 1 mod 9`), certifying `phi_zeta(D_1) == [lambda] D_1` coordinate-only and shrinking matrix dimension and required relations by `9x`, benchmarked directly against `18x` (`+-zeta^k`) automorphism-folded Pollard rho (`Baseline-Rho-Auto18`) `[pcc:unverified]`.

## 4. Cost Model and Validation Gates

- **Operation Metric**: Every field multiplication (`fmul`), squaring (`fsqr`), addition/subtraction (`fadd`), and extended-GCD inversion (`finv`) in `F_p` and `Z/rZ` is tallied across five cold stages (`setup_ops`, `rel_ops`, `ind_ops`, `la_ops`, `verify_ops`), with primary cost `FPM = fmul + fsqr + 10 * finv`.
- **No Secret Leakage**: `solve(curve, d1, d2, r, seed, method)` accepts only public curve parameters, subgroup generator `d1`, target `d2`, prime order `r`, and PRNG `seed` — never the planted scalar witness `d` — and independently certifies `[d_hat] d1 == d2` via right-to-left scalar multiplication before returning `certified = true` `[pcc:unverified]`.
- **Mandatory Controls**:
  1. **Paired A/A Control**: `25` paired runs (`Baseline-IC-Full` with independent seed streams) across `p in {109, 199, 397, 739, 1459}` checking median ratio near `1.00x`.
  2. **Bitwise Deterministic Replay**: Identical-seed reruns across all four leads checking exact equality of recovered scalar, `OpCounter`, and relation counts.
  3. **Negative Controls**: Off-curve coordinate mutations and valid non-subgroup Jacobian elements (`[r] D != 0`) must return `recovered = None` and `certified = false`.
