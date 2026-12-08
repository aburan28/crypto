# Genus-5 (`g = 5`) Point-Splitting and Hyperelliptic Jacobian Index Calculus Protocol

**Study path:** `research/hecdlp_point_splitting_g5_20261204/`  
**Branch:** `codex/hecdlp-point-splitting-g5-20261204` (`PR #6927`)  
**Standing:** `[pcc:unverified]`

## 1. Scope and Scientific Objective

This protocol defines a standalone pure-Rust experimental study of divisor point splitting and discrete logarithm recovery on genus-5 (`g = 5`) imaginary hyperelliptic Jacobians `Jac(C_5)(F_p)` over small prime fields `F_p` (`char(F_p) != 2`). All measurements, comparisons, and claims in this folder carry standing `[pcc:unverified]`.

At genus `g = 5`, a uniform reduced Mumford divisor `D = [u(x), v(x)]` (`deg u = 5`) splits completely into five distinct `F_p`-rational degree-1 places with asymptotic density `1 / 5! = 1 / 120` (`0.833%`). In addition, the Pellet-Stickelberger discriminant parity filter `chi_p(disc(u)) = +1` accepts every even permutation in `A_5` (`60 / 120` cycle types: `(1^5)` = `1`, `(1^2, 3)` = `20`, `(1, 2, 2)` = `15`, `(5)` = `24`), yielding a `59 / 60 = 98.33%` false-positive rate for degree-1 splitting while discarding all `10 / 120` odd-parity `(1^3, 2)` divisors. Meanwhile, generic collision walks on `Jac(C_5)(F_p)` scale as `Theta(p^{5/2})`, whereas GTTD double-large-prime index calculus scales as `O~(p^{8/5}) = O~(p^{1.60})` and the Polynomial-Cubic `(2^5)`-isogeny plane-sextic transfer `Phi_5 : J(C_5) -> J(D'_5)` (`d(5) = ceil(10/3) + 2 = 6`) scales as `O~(p^{3/2}) = O~(p^{1.50})` [pcc:unverified].

## 2. Prior Art and Knowledge-Base Receipts

- Knowledge-base sources (`catalog.sqlite`):
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / GTTD / Diem hyperelliptic and plane-curve factor bases and double-large-prime index calculus.
  - `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with endomorphisms and automorphisms.
  - `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao rational-approximation and residual-degree fall decomposition.
  - `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor and abelian-variety decomposition bounds.
- Internal laboratory notes:
  - `crypto:src/cryptanalysis/genus_ladder.rs` — Genus 2..5 baseline instrument (`MAX_GENUS = 5`, `1/120` random-walk split probability, Pellet parity prefilter).
  - `crypto:src/cryptanalysis/genus_ladder_sieve.rs` — Function-pencil sieve restricted to `REL_FB = 5`, which prevented genus-5 execution (`deg R_t = 6 > 5`).
  - `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` — Theorems 3–5 predicting `Phi_5 : J(C_5) -> J(D'_5)` lands on a Brill-Noether optimal plane sextic `d(5) = 6` (`Delta alpha = -1/10`), previously evaluated only via Vandermonde rank checks [pcc:unverified].
  - `workspace:docs/notes/higher-genus-20261121/README.md` — Enge-Gaudry dense `B = 2` baseline at `F_{23}` (`200` places) with dense elimination.

## 3. Cost Metric and Coordinate-Only Solver Contract

1. **Primary operation metric:** Every `F_p` and `Z/rZ` scalar operation across setup, relation collection (including all rejected candidates, prefilters, Frobenius modular exponentiations, polynomial GCDs, root extraction, and sieve linked-list updates), target individual-logarithm bridging, sparse linear algebra, and final scalar certification is tallied in `OpCounter`:
   - `FPM = fmul + fsqr + 10 * finv` (with `fadd` and Jacobian `group_ops` reported alongside `FPM`).
2. **Coordinate-only boundary:** Every solver entry point `solve(arm, curve, d1, d2, r, seed)` receives only the curve equation, Mumford divisor coordinates `(d1, d2)`, prime subgroup order `r` (`u128`), and deterministic PRNG seed `seed`. No solver accesses the planted scalar witness `d`.
3. **Mandatory algebraic certification:** Every returned witness `d_hat` is checked directly on `Jac(C_5)(F_p)` via `[d_hat] d1 == d2` before reporting `verified = true` [pcc:unverified].

## 4. Arms Under Test

| Arm Identifier | Mathematical Mechanism |
|:--|:--|
| `Baseline-Rho` | Distinguished-point negation (`|Aut| = 2`) and `zeta_{11}`-automorphism (`|Aut| = 22` on `y^2 = x^{11} + a`) Pollard rho on `Jac(C_5)(F_p)` + calibrated `Theta(p^{2.5})` `FPM` expectation. |
| `Baseline-IC-0LP` | Random Cantor walk + Pellet `chi_p(disc(u))` prefilter + `x^p mod u == x` + Cantor-Zassenhaus over the full degree-1 factor base + Sparse Wiedemann mod `r`. |
| `Baseline-IC-Deg1-2LP` | GTTD reduced degree-1 base (`|FB| = ceil(p^{4/5})`) + Pellet + CZ + BFS spanning-tree path-materialized 2LP cycle elimination + Sparse Wiedemann mod `r`. |
| `Lead-G5-L1-Quad1LP` | Frobenius single-GCD gate `g_1 = gcd(x^p - x mod u, u)` capturing `0LP` (`deg g_1 = 5`) and `Quad-1LP` (`deg g_1 = 3`, `q_rem = u / g_1` certified irreducible quadratic `[q_rem, +-v mod q_rem]`, `11x` combined yield) over a pure degree-1 base + Implicit 2-Core Wiedemann. |
| `Lead-G5-L1-Quad2LP` | Extends `Lead-G5-L1` with `deg g_1 = 1` + 2-mul composition `h_1(h_1(x)) == x mod q_rem` + deterministic trace-subalgebra quartic splitting into two irreducible quadratics (`26x` combined yield `26/120 = 21.67%`). |
| `Lead-G5-L2-PencilSieve` | First genus-5 sextic-residual function-pencil sieve `R_t(x) = (f_{11} - (v + t u)^2)/u` (`deg R_t = 6`, zero group operations in relation phase), Montgomery batch inversion across `FB`, Vieta `0LP`/`1LP`/`2LP` cofactor extraction, and two-row target bridging. |
| `Lead-G5-L3-Tuple6` | Factor-base 6-tuple smooth-input single-step Cantor reduction (`deg U_6 = 6 -> deg u' <= 5` in one exact division `(f_{11} - V_6^2)/U_6` with batched 6th-point inversion, bypassing degree-5+5 Cantor walk additions). |
| `Lead-G5-L4-Implicit2Core` | Unmaterialized 2-core operator `[A_FB | t_col | B_LP_2core]` Sparse Wiedemann mod `r` (`u128`), eliminating spanning-tree path-substitution fill on identical relation streams. |
| `Lead-G5-L4-Phi5-PlaneSextic` | Polynomial-Cubic `(2^5)`-isogeny `Phi_5 : J(C_5) -> J(D'_5)` certifying exact Brill-Noether plane degree `d(5) = 6` (`rank_5 = 21`, `rank_6 = 27`) and solving coordinate-only HECDLP via Diem point-pencil line sieving on the plane sextic `D'_5` [pcc:unverified]. |

## 5. Multi-Rung Ladders and Controls

- **Jacobi-sum CM ladder (`y^2 = x^{11} + a`, `p == 1 mod 22`):** `p in {67, 89, 199, 331, 617}`, `5` independent target seeds per rung, exact `#J(C_5)(F_p)` computed in `Z[zeta_{11}]` (`i128`) and checked on 32 random divisors.
- **General monic irreducible degree-11 ladder (`y^2 = f_{11}(x)`):** `p in {73, 131, 257, 509}`, `5` independent target seeds per rung, exact `#J(C_5)(F_p)` computed from `(N_1, N_2[, N_3])` + Hasse-Weil interval certification on 32 random divisors.
- **`Phi_5` plane-sextic ladder:** `p in {131, 199, 257, 331}`, `3` target seeds per rung, comparing `Lead-G5-L4-Phi5-PlaneSextic` against `Baseline-IC-0LP` and `Lead-G5-L1-Quad2LP` on the identical `C_5^{odd}` instances.
- **Mandatory controls:**
  - **A/A control:** Independent PRNG streams executing the same solver arm on identical instances, verifying mean cost ratio near `1.00` [pcc:unverified].
  - **Negative control:** Off-curve mutated Mumford divisors and invalid prime subgroup orders passed to `solve(...)`, verifying clean `None` rejection with zero false positives [pcc:unverified].
  - **Deterministic replay:** Repeated cold invocations from identical `(curve, d1, d2, r, seed)` inputs checked for exact bitwise equality of `d_hat`, `trials`, `relations`, `core_nnz`, and `OpCounter` [pcc:unverified].
