# Exotic Sources of Smoothness on Ordinary Prime-Field Elliptic Curves ($j \ne 0, 1728$) — Round 2: Lean 4.36.0 Formalization, Cartier–Serre $p$-Ghosts, Riemann–Roch $L(4\mathcal{O})$ Product-Grid Resolution & 40-Bit Shared-Inversion Pure IC

- **Companion Workspace PR (Merged):** `isogeny-labs/workspace#749` (`RES-exotic-fp-smoothness-lean4-and-cartier-ghost-20261213` `lean-proven`, `RES-lambda2-slp-40bit-and-rr-grid-falsification-20261213` `measured-unverified`)
- **Prior Round-1 PRs (Merged):** `isogeny-labs/workspace#482`, `isogeny-labs/crypto#8032`
- **Rust Module:** `src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs` (`7/7` unit tests passing in `0.07s`, `0` warnings under Clippy `1.93.1` and `1.100.0`)
- **Mandatory Scope:** Strictly ordinary non-special curves ($\Delta \not\equiv 0$, $j \not\equiv 0, 1728 \pmod p$, non-$\mathbb{F}_p$-isogenous to $j \in \{0, 1728\}$, prime order $r \ne p$, $t_p \not\equiv 0 \pmod p$, MOV $\operatorname{ord}_r(p) \ge 50$) and **100% Pure Algebraic Index Calculus** (`IC-vs-IC`, zero BSGS, zero Pollard $\rho$/Kangaroo/DP walks, zero MITM/collision tables).

![Round 2 40-Bit Pure-IC Ladder and L(4O) Kronecker Obstruction](round2_pure_ic_40b_and_rr_grid.svg)

---

## 1. Machine-Checked Lean 4.36.0 Package (`0 sorryAx`)

All `18` smoothness, obstruction, and exact-arithmetic theorems in `workspace:docs/notes/exotic-fp-smoothness-round2-20261213/lean/` compile under `leanprover/lean4:v4.36.0` (`Init`-only) with `0` errors, `0` warnings, and `0 sorryAx` (`[propext, Classical.choice, Quot.sound]`), certifying Semaev–Vieta exact-square quarter-discriminants, Vieta rank-1 parabola collapse and its all-$m$ Coppersmith `2LP` `1/6` ceiling ($\lambda < \frac{4m-1}{12(2m+1)} < \frac{1}{6}$), GJ-zeta quadratic divisors, point-parameterized Beauville $3\times 3$ determinantal identities, punctured UFD quartic models, `Barrett88` overflow-freeness and exactness ($2 \le p < 2^{40}$), Cartier–Serre $p$-ghost universal $\bmod\, p$ solvability and CRT orthogonality, bi-punctured $S$-unit unique DLP recovery, Deuring 4D fractional endomorphism congruence, and `workspace#741` Lemma 1 `[pcc:unverified]`.

---

## 2. Bi-Punctured $S$-Unit Lattice $\mathcal{O}_{E, G, Q}$ & Cartier–Serre $p$-Ghost Obstruction

Implemented in `certify_cartier_serre_p_ghost_and_bipunctured_s_unit` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`), puncturing $E/\mathbb{F}_p$ at three places $S = \{\mathcal{O}, -G, -Q\}$ turns $\mathcal{O}_{E, S}^\times / \mathbb{F}_p^\times$ into the rank-2 DLP kernel lattice $\Lambda_{G, Q} = \{(a_1, a_2) \in \mathbb{Z}^2 : a_1 + d\,a_2 \equiv 0 \pmod r\}$, collapsing the fundamental unit pole degree from $r$ to $O(\sqrt{r})$ (`21.62x` on `E/GF(257)` `r = 281`, `54.74x` on `E/GF(1283)` `r = 1259`, and `1,239,649x` on 40-bit `E/GF(687194767367)` `r = 687,193,318,421`) with unique cold DLP recovery `[pcc:unverified]`.

Exhaustive Cartier verification on `E/GF(257)` (`y^2 = x^3 + x + 7`, `j = 238`, `r = 281`) certifies $(\mathcal{C} - 1)(\Omega_P) = \kappa_p(P)\,\omega_E = -r\,\zeta_{\mathbb{F}_p}(P)\,\omega_E$ across all `280` non-zero points (`280/280` exact pole cancellations at $+P$, `280/280` exact matches with binary slope-accumulated $\zeta_{\mathbb{F}_p}(P)$, `78,120/78,120` cocycle pairs) and `66,049/66,049` universal $\bmod\, p$ Cartier-fixed pairs $(a_1, a_2) \in \mathbb{F}_{257}^2$, with explicit $p$-ghost point $H = (70, 53)$ (`[257]H = G`) explaining why characteristic-$p$ differential algebra ($\bmod\, p$) cannot isolate the $\bmod\, r$ DLP kernel `[pcc:unverified]`.

---

## 3. Exact 4-Rung Resolution of `workspace#741` §9 Open Riemann–Roch $L(4\mathcal{O})$ Product-Grid Conjecture

Implemented in `census_riemann_roch_l4_product_grid_vs_interval` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`), an exact census of `10,166,016` $4 \times 4$ determinants $\det[1, x_i, y_i, x_i^2]_{i=1..4} \equiv 0 \pmod p$ across $p \in \{4001, 8009, 16001, 32003\}$ (`|F| = 64`, `635,376` 4-subsets/arm) verifies `1,182/1,182` (`100%`) exact group-law equivalence $P_1+P_2+P_3+P_4 = \mathcal{O}$ and flat $\binom{64}{4}/r$ density across Interval, complete $8\times 8$ additive grids, complete $8\times 8$ multiplicative grids, and matched Random bases `[pcc:unverified]`.

Furthermore, exact $\mathbb{F}_p$-matrix rank measurement of the complete zero-hole $8 \times 8$ grids proves why Kronecker tensor contraction fails on $L(4\mathcal{O})$: on all `4/4` primes, the multiplicative grid ($x_{a,b} = u_a v_b \bmod p$) has ranks `[1, 1, 1, 8]` for `[1, X, X^{(2)}, Y]` (and the additive grid $x_{a,b} = u_a + v_b$ has ranks `[1, 2, 3, 8]`), showing that the elliptic square-root column $y = \sqrt{x^3 + a x + b}$ destroys rank-1 Kronecker factorization completely `[pcc:unverified]`.

---

## 4. Shared-Inversion Multi-Walk ($W = 16$) Pure-IC Engine & 12..40-Bit Scaling

Implemented in `solve_cold_lambda2_slp_shared_walk_pure_ic` (`src/cryptanalysis/exotic_fp_smoothness_pure_ic.rs`), advancing $W = 16$ deterministic walk streams per logical shard under one shared Montgomery batch inversion with `Barrett88` and the factored chord-Semaev root formula (`4` muls/pair, zero extra inversions on hits) reduces 36-bit $\mathbb{F}_p$-ops by `1.73x` vs Round-1 `IC2` (`5,479,718,063` vs `9,474,567,485` on identical `p = 42,949,672,979`) and extends cold scalar-blind Pure IC to **40 bits** (`p = 687,194,767,367`, `j = 123,846,089,938`, `r = 687,193,318,421`), recovering `d = 641,377,367,734` in `47,246,215,836` $\mathbb{F}_p$-ops (`0.0688 r`, `14.55x` below $r$) with $(|\mathcal{B}| + |\mathcal{L}|)/\sqrt{r} = 0.1878$ and `16..40`-bit OLS scaling $\Theta(r^{0.7605})$, bitwise-invariant across thread counts `[pcc:unverified]`.
