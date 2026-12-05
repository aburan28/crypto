# Special-$j$ PKM Solving-Degree Closure Report (`2026-12-03`)

## 1. Executive Verdict

Following the frozen decision rules in [`PROTOCOL_NEXT.md`](./PROTOCOL_NEXT.md), the special-$j$ PKM Kummer solving-degree investigation is **CLOSED** with verdict **`KILL` on the $j = 0$ asymptotic PKM Kummer base lead** `[pcc:unverified]`.

Across `835` native Rust receipts (`403` in `exp_b1` + `432` in `exp_b2`, receipt digest `fdae1d93a1a7c1b7e7a53c84d931c8e8080f2ffcfaa6f2a0abb72dcdb9398c0f`), `273 / 273` (`100%`) completed SAT instances replayed as exact signed curve relations $\sum_{i=1}^m s_i P_i = R$ on $E(\mathbb{F}_p)$, and `452 / 452` (`100%`) independent `msolve` cross-checks matched leading-monomial staircases bit-for-bit `[pcc:unverified]`.

Three findings close the study and redirect solver design to curve-universal algebraic structure `[pcc:unverified]`:

1. **Threshold-Shift Closure (`KILL` for $j = 0$ IC Base Selection)**: Under left-comb `CH`, the `7 -> 6` solving-degree drop on $j = 0$ at `(m = 4, t = 3)` replicates across all `10` draws (`0..9`) on both $p = 2{,}013{,}265{,}921$ and $p = 12{,}289$, but its F4 cost ratio is `0.996x` UNSAT (`51.41B` vs `51.60B` muladds, missing the `< 0.9` cost gate) and the degree gap **closes** at `(4, 4)`, `(4, 5)`, `(5, 3)`, and `(6, 2)` (`D(J0) = 7 == D(G0) = 7` on every `(6, 2)` draw, with `J0` costing `1.067x` UNSAT / `1.229x` SAT muladds) `[pcc:unverified]`. Furthermore, switching from `CH` to balanced `BAL = ((LL)(LL))` drops generic `G0` at `(4, 3)` to `D = 6` as well (`3.36B` vs `51.60B` muladds, a `15.3x` generic reduction), and at `(4, 4)` under `BAL + r4_wp_full` generic `G0` (`78.21B` muladds, `9.54s`) is `5.26x` faster than `J0` (`411.31B` muladds, `46.96s`) `[pcc:unverified]`.
2. **Exact $m = 2$ Tangent Theorem (`CONFIRMED` at $m = 2$ Only)**: Placing the target $R = (x_R, y_R)$ at an inflection/tangent x-coordinate $3x_R^2 + a = 0$ annihilates the first-fall determinant $\det M = -2g^6(3x_R^2 + a)$ of $S_3(x_1, x_2, x_R)$, dropping first-fall degree `ffd: 4 -> 3` across all $m = 2, t = 2..8$ `[pcc:unverified]`. On `J0_Tangent` ($a = 0, x_R = 0$), $S_3(x_1, x_2, 0) = (x_1 - x_2)^2 x_1 x_2 - 8b(x_1 + x_2) - 16b^2$ collapses from `6` terms to `3`, dropping unweighted solving degree `5 -> 4` at `(2, 6)` and reducing F4 muladds by `2.58x–7.65x` across $t = 2..8$, while yielding zero degree drop for generic $m \ge 3$ `[pcc:unverified]`.
3. **Curve-Universal Replacements (`src/cryptanalysis/f4_fp_tower_rootslope.rs`)**: Replacing degree-4 root $S_3(u_L, u_R, x_R) = 0$ by the exact `RootSlopeQuad` $\mathbb{F}_p$-algebra isomorphism ($y_R \ne 0$, `3` free variables) drops unweighted solving degree by `-1` across $m \in \{3, 4, 5, 8\}$ on **every** curve $j \in \mathbb{F}_p$, and combining balanced PKM trees (`BAL`, `BAL_S4_3plus3_RootSlope`) with `r4_wp_full` weighted Radix-4 block degrees yields `84.1x–131.9x` speedups at `(4, 3)` (`0.18s`), `14.4x` at `(4, 4)` (`9.54s`), and `18.1x–25.7x` at `(6, 2)` (`2.98s`) `[pcc:unverified]`.

---

## 2. Cell-by-Cell Resolution of `PROTOCOL_NEXT.md`

All cells were executed with master seed `20261202` on $p = 2{,}013{,}265{,}921$ (plus prime-invariance controls on $p = 12{,}289$ and $p = 65{,}537$) `[pcc:unverified]`.

| `PROTOCOL_NEXT` Cell | Draws | Topology / Weighting | `J0` ($a=0$) Result `[pcc:unverified]` | Generic `G0` Result `[pcc:unverified]` | Ratio `J0 / G0` & Decision `[pcc:unverified]` |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `(m=4, t=3)` | `0..9` | `CH` (unweighted) | `d_F = 6`, `D = 6`, `51.41B` muladds (`6.46s` UNSAT) | `d_F = 7`, `D = 7`, `51.60B` muladds (`6.54s` UNSAT) | `0.996x` UNSAT (`1.446x` SAT); **fails `< 0.9` cost gate** `[pcc:unverified]` |
| `(m=4, t=3)` | `0..9` | `BAL` (unweighted) | `d_F = 6`, `D = 6`, `12.66B` muladds (`2.20s` UNSAT) | `d_F = 6`, `D = 6`, `3.36B` muladds (`0.84s` UNSAT) | **`D(J0) == D(G0) = 6`** (`3.77x` slower on `J0`) `[pcc:unverified]` |
| `(m=4, t=4)` | `0..5` | `CH` (`cmax=7` closure) | `d_F >= 7`, `D >= 7` (exceeds `d=6`) | `d_F >= 7`, `D >= 7` | Threshold shift closes past `d=6` `[pcc:unverified]` |
| `(m=4, t=4)` | `0..3` | `BAL + r4_wp_full` | `D_w = 20`, `411.31B` muladds (`46.96s` UNSAT) | `D_w = 20`, `78.21B` muladds (`9.54s` UNSAT) | **`5.26x` slower on `J0`** (`KILL`) `[pcc:unverified]` |
| `(m=4, t=5)` | `0..3` | `CH` / `BAL` (`cmax=7`) | `d_F >= 8`, `D >= 8` | `d_F >= 8`, `D >= 8` | Gap closed (`KILL`) `[pcc:unverified]` |
| `(m=5, t=3)` | `0..5` | `CH` / `BAL` (`cmax=7`) | `d_F >= 8`, `D >= 8` | `d_F >= 8`, `D >= 8` | Gap closed (`KILL`) `[pcc:unverified]` |
| `(m=6, t=2)` | `0..5` | `CH` (exact full F4) | `d_F = 7`, `D = 7`, `33.24B` UNSAT / `41.63B` SAT | `d_F = 7`, `D = 7`, `31.15B` UNSAT / `33.88B` SAT | **`D(J0) = 7 == D(G0) = 7`** (`1.067x` / `1.229x`; **`KILL`**) `[pcc:unverified]` |

Additional special-curve controls (`J1728` with $b = 0$ and `Legendre_Harmonic` $y^2 = x(x-1)(x-\lambda)$ at $\lambda \in \{-1, 2, 1/2\}$, which also has $j = 1728$) exhibited **zero** degree drop relative to generic `G1` / `G0` across all `(m, t)` cells `[pcc:unverified]`.

---

## 3. Exact $m = 2$ Tangent First-Fall Theorem (`J0_Tangent` & `G0_Tangent`)

For $m = 2$ with affine target $R = (x_R, y_R)$, the leading homogeneous form of $S_3(x_1, x_2, x_R)$ interacts with the Kummer tower top-level quadratic syzygies through a scalar determinant $\det M = -2g^6(3x_R^2 + a)$ `[pcc:unverified]`. Whenever $3x_R^2 + a = 0$ (an inflection tangent point on $E$, and in particular $x_R = 0$ on $j = 0$ where $a = 0$), $\det M \equiv 0 \pmod p$ and the first-fall degree drops from `4` to `3` across every tower depth $t \in \{2..8\}$ `[pcc:unverified]`:

| Cell `(m, t)` | Generic `G0` (`ffd`, `D`, muladds) `[pcc:unverified]` | `G0_Tangent` ($3x_R^2+a=0$) `[pcc:unverified]` | `J0_Tangent` ($a=0, x_R=0$) `[pcc:unverified]` | `J0_Tangent` Muladd Reduction `[pcc:unverified]` |
| :--- | :--- | :--- | :--- | :--- |
| `(2, 4)` | `ffd = 4`, `D = 4`, `516.8K` | `ffd = 3`, `D = 4`, `476.2K` | `ffd = 3`, `D = 4`, `67.5K` | `7.65x` `[pcc:unverified]` |
| `(2, 5)` | `ffd = 4`, `D = 4`, `5.43M` | `ffd = 3`, `D = 4`, `5.23M` | `ffd = 3`, `D = 4`, `2.02M` | `2.69x` `[pcc:unverified]` |
| `(2, 6)` | `ffd = 4`, `D = 5`, `64.80M` | `ffd = 3`, `D = 5`, `66.58M` | **`ffd = 3`, `D = 4`**, `16.71M` | **`3.88x` (`D: 5 -> 4`)** `[pcc:unverified]` |
| `(2, 7)` | `ffd = 4`, `D = 5`, `545.9M` | `ffd = 3`, `D = 5`, `649.7M` | `ffd = 3`, `D = 5`, `198.6M` | `2.75x` `[pcc:unverified]` |
| `(2, 8)` | `ffd = 4`, `D = 5`, `5.655B` | `ffd = 3`, `D = 5`, `6.255B` | `ffd = 3`, `D = 5`, `2.191B` | `2.58x` `[pcc:unverified]` |

For $m \ge 3$ (`(3, 3)` and `(4, 3)`), setting $3x_R^2 + a = 0$ leaves the internal cherry $S_3(x_1, x_2, u_1)$ generic because $u_1$ is an indeterminate rather than a fixed scalar, producing **zero** degree drop `[pcc:unverified]`.

---

## 4. Curve-Universal Structural Upgrades (`f4_fp_tower_rootslope.rs`)

Whereas special-$j$ curve selection fails to improve $m \ge 3$ asymptotics, three curve-universal algebraic transformations implemented in `src/cryptanalysis/f4_fp_tower_rootslope.rs` deliver large, exact reductions on **every** curve $E/\mathbb{F}_p$ `[pcc:unverified]`:

1. **Exact `RootSlopeQuad` $\mathbb{F}_p$-Algebra Isomorphism ($y_R \ne 0$)**: Introducing the shifted chord variables $\tilde{u}_L = u_L - x_R$, $\tilde{u}_R = u_R - x_R$ and chord-slope auxiliary $\lambda$ replaces degree-4 $S_3(u_L, u_R, x_R) = 0$ by two pure quadratics in `3` free variables (`<= MAX_XFREE = 4`):
   $$q_1 = \tilde{u}_L + \tilde{u}_R - \lambda^2 + 3x_R = 0, \qquad q_2 = \tilde{u}_L\tilde{u}_R - 2y_R\lambda - (3x_R^2 + a) = 0.$$
   Eliminating $\lambda = (2y_R)^{-1}(\tilde{u}_L\tilde{u}_R - (3x_R^2 + a))$ yields $-4y_R^2 q_1 \equiv S_3(u_L, u_R, x_R) \pmod p$ identically, establishing a strict $\mathbb{F}_p$-algebra isomorphism with zero spurious roots and a `-1` unweighted solving-degree drop across `(3, 3)` (`6 -> 5`), `(4, 2)` (`6 -> 5`), `(4, 3)` (`7 -> 6`), `(5, 2)` (`7 -> 6`), and `(8, 2)` (`8 -> 7`) `[pcc:unverified]`.
2. **Balanced PKM Topologies (`BAL` & `BAL_S4_3plus3_RootSlope`)**: Balanced `BAL = ((LL)(LL))` at $m = 4$ requires only `2` internal join variables (`u_L, u_R`), and `BAL_S4_3plus3_RootSlope` at $m = 6$ merges two 3-leaf $S_4(x_1, x_2, x_3, u)$ cherries via `RootSlopeQuad` using only `3` free variables (`\tilde{u}_L, \tilde{u}_R, \lambda`), solving `(6, 2)` in `2.98s` (`1.22B` SAT / `1.72B` UNSAT muladds vs `31.15B–33.88B` on `CH`, an `18.1x–25.7x` speedup) `[pcc:unverified]`.
3. **Mixed Radix-4/2 Weighted Block Grading (`r4_wp_full`)**: Assigning `TowerWeights::mixed_radix4_2(m, t)` (`[1, 4, ..., 4^k]` per leaf block) aligns the elimination staircase with the Kummer pole filtration, solving `(4, 3)` in `0.18s` (`613.3M` UNSAT / `653.6M` SAT muladds vs `51.60B` / `86.19B` on `CH`, `84.1x–131.9x` faster) and `(4, 4)` in `9.54s` (`14.4x` faster than unweighted `BAL`), while `BAL_RootSlopeQuad + r4_wp_full` drops peak weighted degree `20 -> 19` at `(4, 4)` and equalizes `G0` (`13.47s`) and `J0` (`13.80s`) `[pcc:unverified]`.
