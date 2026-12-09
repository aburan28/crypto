# Preregistered Protocol: Round-2 Pure Index Calculus and Point Splitting on General Ordinary Genus-6 Curves (`g = 6`)

Date: 2026-12-08
Worktree / Branch: `codex/hecdlp-pure-ic-r2-g6-20261208` (`PR #7420`)
Scope: Strictly pure index-calculus (IC-vs-IC) benchmarks on general asymmetric ordinary non-special genus-6 hyperelliptic Jacobians `Jac(C_6)` over prime fields `F_p`. All empirical results produced under this protocol carry standing `[pcc:unverified]` until independently replayed and verified. [pcc:unverified]

## 1. Mandatory Rules and Non-Special Curve Guards

Every curve and algorithm in this crate strictly enforces:

1. **Strictly General Ordinary Non-Special Curves Only**: Every benchmark curve `C_6 : y^2 = f_{13}(x)` is a general asymmetric non-isotrivial genus-6 curve (`Aut(C_6) = {+-1}`, multiple nonzero even- and odd-index interior coefficients after depression — excluding `y^2 = x^{13} + a`, `y^2 = x^{13} + a x`, and all `zeta_{13}` / CM automorphism families). Before every run, `assert_ordinary_general_g6` checks `deg(f) == 13`, `gcd(f, f') == 1`, non-isotrivial depressed coefficients, ordinary Cartier-Manin rank `6` (`det(M_CM) != 0 mod p`), non-anomalous order (`#J != p^6`, `r != p`), and high embedding degree (`p^k != 1 mod r` for `1 <= k <= 12`). On every polynomial-cubic `Phi_6` cover `h(x) = x^3 + a x + b`, `assert_nonspecial_elliptic` enforces `Delta(h) != 0`, `a != 0` (`j != 0`), and `b != 0` (`j != 1728`).
2. **Strictly Pure Index Calculus Only (IC-vs-IC)**: Zero generic collision-walk, meet-in-the-middle, baby-giant, kangaroo, or subgroup-splitting routines exist anywhere in `src/` — not even for Jacobian order computation. Exact `#J(C_6)(F_p)` is computed purely algebraically via Kedlaya Monsky-Washnitzer `p`-adic cohomology (cross-checked against `#C(F_{p^k})` + Cartier-Manin at small `p`), or bypassed entirely by `R2-L4` Order-Free Multi-Prime CRT Sparse Wiedemann.
3. **Coordinate-Only Interface and Full Cold Cost Accounting**: Every solver takes only public coordinates `(curve, d1, d2, r_or_none, seed)` with zero access to the secret scalar, asserts `|FB| < 0.5 * sqrt(r)` on every rung, charges every setup, product/remainder-tree, sieve, 2-core contraction, Krylov linear algebra, target descent, and verification operation in `FPM = fmul + fsqr + 10 * finv`, and returns `Some` only after checking `[d_hat] D_1 == D_2` on `Jac(C_6)`. [pcc:unverified]

### Cited KB and Round-1 Repository Sources

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases `F_V` and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus methods on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding Hasse-Weil order-inflation floor.
- Round-1 merged baseline crates (`crypto#7208`..`crypto#7314`, specifically `research/hecdlp_point_splitting_g6_20261204/` from PR `#6928` / `#7314`) and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5: `Phi_6` plane sextic `d(6) = 6`, asymptotic exponent `5/3 -> 3/2`, `Delta alpha = -1/6`).

## 2. Frozen Round-1 IC Baselines and Four Round-2 Pure-IC Leads

- **Frozen Round-1 Pure-IC Baselines** (ported verbatim onto general asymmetric curves with zero non-IC code):
  1. `Frozen-R1-Cantor-IC`: Cantor walk + Pellet + `x^p mod u` + CZ `(1^6)` `0LP` + modular linear algebra.
  2. `Frozen-R1-Quad2LP-IC`: Berlekamp `6 x 6` `ker(F - I_6)` + signed `Quad-1LP/2LP` gain graph over a degree-1 factor base.
  3. `Frozen-R1-OddPencilSieve-IC`: Odd-model degree-7 function-pencil sieve `R_t(x) = (f_{13} - (v + t u)^2)/u` + batch inversion + Vieta `2LP` + two-row target bridging.
- **Four Round-2 Pure-IC Leads**:
  1. **`R2-L1` (Balanced Split Even-Model `Y^2 = F_{14}(X)` Padé / Half-GCD Degree-6 Residual Norm Splitting & Sieve)**: Maps general `y^2 = f_{13}(x)` via rational `(x_0, y_0)` (`y_0 != 0`) to split even-degree `Y^2 = F_{14}(X)` (`infty_+, infty_- in C(F_p)`), computes truncated series `Y_infty(X)` (`deg(F_{14} - Y_infty^2) <= 6`), extracts Half-GCD / Padé approximants `(B_k, r_k)` (`k <= 3`, `deg r_k <= 5 - k`) whose residual norms `R_Pade(X)` have degree `<= 6` (reversing Round 1's odd-model degree-9/11 pole inflation), and tracks the regulator column `D_infty = [infty_+] - [infty_-]` with exact principal-divisor verification on `Jac(C_6)`. [pcc:unverified]
  2. **`R2-L2` (Bernstein Subproduct / Remainder-Tree Batch Smoothness Oracle `P_FB(x) mod T_U`)**: Builds `P_FB(x) = prod_{x_i in FB} (x - x_i)` once in cold setup, propagates `P_FB` down a binary subproduct tree `T_U` of `M`-candidate batches `u_1, ..., u_M`, and extracts `g_j = gcd(P_FB mod u_j, u_j)` + cofactor `c_j = u_j / g_j` to batch-classify `0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, and `Quad-2LP` without per-candidate `x^p mod u_j` or CZ. Reports honest batch crossover across `M in {8, 16, 32, 64, 128, 256}` vs `Frozen-R1-Quad2LP-IC`. [pcc:unverified]
  3. **`R2-L3` (Rank-1 Gray-Code Sliding-Window Sieve Amortization + Above-Threshold `p in {733, 853, 997}` `Phi_6` Plane-Sextic `d(6) = 6` Diem `2LP` HECDLP)**: Amortizes split even-model `U_4` sieve slices via rank-1 sliding-window updates to `<= 2..3 fmul` per factor-base point, AND executes full coordinate-only above-threshold (`p in {733, 853, 997} > 720`) `Phi_6 : J(C_6) -> J(D'_6)` plane-sextic (`d(6) = 6`, `deg res = 4`) Diem `2LP` relation collection + `D_cap` 2-core + `u128` Sparse Wiedemann + `S_Phi` algebraic target pushforward with `[d_hat] D_1 == D_2` verification on `Jac(C_6)`. [pcc:unverified]
  4. **`R2-L4` (Bounded-Degree `D_cap` 2-Core Graph Contraction + Order-Free Multi-Prime CRT `u128` Sparse Wiedemann)**: Contracts LP vertices of degree `<= D_cap` (`D_cap in {2, 3, 4}`) before Krylov solves to compress active dimension and `nnz` vs spanning-forest fill-in, AND executes Order-Free HECDLP (`r = None`) recovering `ord(D_1)` directly from the sparse integer relation lattice via multi-prime CRT Sparse Wiedemann + rational reconstruction before recovering `d_hat` and checking `[d_hat] D_1 == D_2`. [pcc:unverified]

## 3. Suites and Controls

- **Suite 1 (General Ordinary Asymmetric Ladder)**: `5` primes (`p in {53, 67, 79, 101, 131}`), `5` paired seeds/rung (`25` instances), head-to-head IC-vs-IC across all 3 Frozen Round-1 IC baselines and `R2-L1`, `R2-L2`, `R2-L3`, plus `R2-L4` `D_cap` 2-core telemetry.
- **Suite 2 (R2-L2 Remainder-Tree Batch Crossover)**: `M in {8, 16, 32, 64, 128, 256}` across `p in {53, 101, 197}` vs `Frozen-R1-Quad2LP-IC`.
- **Suite 3 (R2-L3 Above-Threshold `Phi_6` Plane-Sextic `d(6) = 6` Diem `2LP` + Sparse Wiedemann E2E)**: `p in {733, 853, 997}` (`> 720`), `2` seeds/rung (`6` full above-threshold plane-sextic coordinate-only recoveries), benchmarked IC-vs-IC against `Frozen-R1-OddPencilSieve-IC` and `R2-L3-GraySieve` on the identical curves.
- **Suite 4 (R2-L4 Order-Free Multi-Prime CRT Sparse Wiedemann E2E)**: `p in {29, 31, 37}` (`3` seeds/rung, `r = None`), recovering exact `ord(D_1)` and `d_hat` purely from the sparse integer relation lattice.
- **Suite 5 (Controls)**: A/A paired-seed control, negative controls (wrong target / off-curve / non-subgroup / perturbed relation rejected), deterministic bitwise replay, and programmatic non-special curve rejection suite (`j = 0`, `j = 1728`, `y^2 = x^{13} + a`, `y^2 = x^{13} + a x`, singular, non-ordinary, anomalous).
