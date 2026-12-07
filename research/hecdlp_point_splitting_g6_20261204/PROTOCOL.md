# Preregistered Protocol: Genus-6 Point Splitting and Hyperelliptic Curve Index Calculus (`g = 6`)

Date: 2026-12-05
Worktree / Branch: `codex/hecdlp-point-splitting-g6-20261204` (`PR #6928`)
Scope: Synthetic public test instances on genus-6 imaginary hyperelliptic Jacobians `Jac(C_6)` over prime fields `F_p`. All empirical results produced under this protocol carry standing `[pcc:unverified]` until independently replayed and signed. [pcc:unverified]

## 1. Scientific Motivation and Prior-Art Receipts

Genus `g = 6` (`C_6 : y^2 = f_{13}(x)`) is the first genus above the repository's existing `MAX_GENUS = 5` ladder (`crypto:src/cryptanalysis/genus_ladder.rs`) and crosses two structural thresholds simultaneously:

1. **`u128` Hasse-Weil group-order regime**: `#J(C_6)(F_p) = p^6 + O(p^{11/2})` exceeds `2^64` above `p ~ 2000` (for example `p = 2081 = 80 * 26 + 1`), requiring native `u128` group-order computation and `u128` modular linear algebra.
2. **`1 / 720` point-splitting wall vs. quadratic LP & plane-sextic transfer**: A random degree-6 Mumford polynomial `u(x)` splits into `(1^6)` linear factors with probability `1 / 6! = 1 / 720 = 0.1389%`, causing Pellet's discriminant-parity prefilter (`50%` pass rate) to admit `359 / 360 = 99.72%` false positives and reject `100%` of `(1^4, 2)` relations (`chi(disc u) = -1`). Meanwhile, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3-5) predicts that the polynomial-cubic `(2^6)`-isogeny `Phi_6 : J(C_6) -> J(D_6)` composed with the canonical Brill-Noether trace projection `Pi_6 : D_6 -> D'_6` lands on a plane **sextic** `d(6) = ceil(12/3) + 2 = 6` — the exact same plane degree as `g = 5` — lowering the asymptotic HECDLP exponent from GTTD `2 - 2/6 = 5/3` (`1.6667`) to `2 - 2/4 = 3/2` (`1.5000`, `Delta alpha = -1/6`), which has never previously been executed end-to-end for HECDLP. [pcc:unverified]

### Knowledge-Base and Repository Sources Checked

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases `F_V` and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus methods on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree-control bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding Hasse-Weil order-inflation floor.
- `crypto:src/cryptanalysis/genus_ladder.rs`: `MAX_GENUS = 5` baseline Cantor/Pellet/CZ/Wiedemann harness.
- `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`: Polynomial-cubic Lagrange-resolvent `(2^g)`-isogeny `Phi_g` and Brill-Noether plane projection `Pi_g`.
- `workspace:docs/notes/higher-genus-20261121/README.md`: Cyclotomic Jacobi-sum order counting and higher-genus Cantor reference notes.

## 2. Candidate Genus-6 Leads and Baselines

Every solver implements the coordinate-only signature `solve(curve, d1, d2, r, seed) -> Option<SolveOutcome>` with zero access to the planted scalar `d`, and returns `Some` only after checking `[d_hat] d1 == d2` on `Jac(C_6)`. [pcc:unverified]

1. **`Baseline-IC`**: Cantor random combinations `[alpha] D_1 + [beta] D_2`, Pellet discriminant-parity prefilter `chi_p(disc u) == +1`, binary powering `x^p mod u`, Cantor-Zassenhaus complete splitting (`0LP`, `(1^6)`), and modular linear algebra mod `r`.
2. **`Baseline-Rho`**: Coordinate-only distinguished-point / cycle walk on `Jac(C_6)` using negation classes `(u, +-v)` (and `mu_26` negation + `zeta_13` automorphism classes on `y^2 = x^{13} + a` when `G` is `zeta_13`-stable), charging every Cantor operation and class canonicalization.
3. **`Lead G6-L1` (`Berlekamp-6x6 + Quad-1LP/2LP`)**: Deterministic `6 x 6` Frobenius matrix `F` and kernel `ker(F - I_6)` rank/splitting test combined with `gcd(u, x^p - x)` early exit, harvesting `(1^6)` (`0LP`), `(1^4, 2)` (`Quad-1LP`, `16x` cumulative yield), and `(1^2, 2, 2)` (`Quad-2LP`, `61x` cumulative yield = `61/720 = 8.47%`) over a purely degree-1 dense factor base (`|FB| <= p`) while pairing signed irreducible-quadratic divisors `[Q_2(x), +-v(x) mod Q_2(x)]` in a `+-1` gain graph. Also benchmarks deterministic Berlekamp `ker(F - I_6)` splitting vs. Cantor-Zassenhaus head-to-head.
4. **`Lead G6-L2` (`Nagao-Pade-HalfGCD`)**: Given reduced `(u, v)` (`deg u = 6`), executes partial Euclidean reduction (Half-GCD) on `(u, v)` to extract Padé approximants `(A_1, B_1)` (`deg B_1 = 1, deg A_1 <= 4`) and `(A_2, B_2)` (`deg B_2 <= 2, deg A_2 <= 3`) satisfying `A(x) == B(x) v(x) (mod u(x))`, evaluating principal-divisor pencils `div(A(x) - B(x) y)` of residual degree `9` and `11` alongside `deg B = 0` without additional group additions.
5. **`Lead G6-L3` (`Degree7-Pencil-Sieve-Vieta2LP`)**: Zero-group-op degree-7 function-pencil relation sieve `R_t(x) = (f_{13}(x) - (v(x) + t u(x))^2) / u(x)` across `t in F_p` with Montgomery batch inversion (`1 finv + 3(W-1) fmul`), algebraic Vieta extraction of `0LP`, `1LP`, and `2LP` degree-1 cofactors from power sums `(P_1 - S_1, P_2 - S_2)` without polynomial division, and two-row target individual-log bridging.
6. **`Lead G6-L4` (`Phi6-Plane-Sextic-Transfer`)**: Constructs smooth polynomial-cubic genus-6 curves `C_6 : y^2 = T(h(x)) / W(x)` birational to monic `y^2 = f_{13}(x)`, certifies the degree-6 Brill-Noether plane sextic `D'_6 = Pi_6(D_6)` (`dim ker deg 6 == 1`, `dim ker deg 5 == 0`), pushes forward `(D_1, D_2)` via `Phi_6` onto `D_6` / `D'_6` to execute homomorphic discrete-logarithm recovery verified by `[d_hat] D_1 == D_2` on `Jac(C_6)` (using canonical trace-differential sections at small primes `p <= 43` where affine `P^2` has fewer than `|FB|` split lines, and certifying pure degree-6 plane-sextic Diem `2LP` line sections of residual degree `4` at `p = 853` above the `p^2 / 720` line-density threshold). [pcc:unverified]

## 3. Cost Model, Rungs, and Mandatory Controls

- **Exact Field-Operation Ledger**: Every arm tallies `fmul`, `fsqr`, `fadd`, `finv`, and `FPM = fmul + fsqr + 10 * finv` across all setup, prefilters, failed smoothness trials, root extractions, sieve updates, cycle eliminations, linear algebra, target bridging, and `[d_hat] D_1 == D_2` verification.
- **Suite 1 (Cyclic Jacobi-Sum Ladder)**: `p in {53, 79, 131, 157, 313}` (`p == 1 mod 26`), `5` deterministic seeds per prime (`25` instances), exact `u128` Jacobi-sum `#J(C_6)(F_p)`, plus an explicit `p = 2081` `u128` order verification above `2^64`.
- **Suite 2 (`Phi_6` Plane-Sextic Ladder & Diem Certification)**: `4` primes (`p in {31, 37, 41, 43}`), `5` deterministic seeds per prime (`20` instances) on smooth non-automorphism polynomial-cubic `C_6` curves with exact BSGS-free Cartier-Manin + `F_{p^k}` Jacobian orders, plus a large-prime (`p = 853`) pure plane-sextic Diem `2LP` line-section certification (`deg res = 4`).
- **Controls**:
  1. **A/A Control**: Paired `Baseline-IC` vs. `Baseline-IC-AA` with independent seed stream across all 25 Suite-1 instances.
  2. **Negative Control**: Both off-curve mutated Mumford divisors and out-of-subgroup Jacobian divisors must be cleanly rejected (`None`) by every solver with zero false accepts.
  3. **Deterministic Replay**: Re-executing every solver with identical inputs must yield bit-identical `(d_hat, fmul, fsqr, fadd, finv, fpm, trials)`.
