# Round-2 Pure Index Calculus and Next-Gen Divisor Splitting on General Ordinary Genus-2 Curves (`g = 2`)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) investigation of Round-2 pure index calculus (IC) algorithms on strictly general ordinary non-special genus-2 hyperelliptic Jacobians $\operatorname{Jac}(C_2)(\mathbb{F}_p)$ (`|B| < 0.5 * sqrt(r)` enforced, exact cold `FPM = fmul + fsqr + 10 * finv` accounting, coordinate-only inputs, zero BSGS/$\rho$/generic collision subroutines). [pcc:unverified]

## Prior Art and Knowledge-Base Provenance

- `source:0550a958dcd2a68327a2ef3fb26ad575`: Poincare-factor embedding floor governing abelian-surface decompositions.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao fall-degree function-pencil smoothness construction on hyperelliptic curves.
- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Gaudry and Diem degree-1 factor-base and double-large-prime index calculus frameworks.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Hyperelliptic index calculus structure on ordinary curves without special automorphisms (Gaudry 2000; Duursma-Gaudry-Morain 1999).
- `source:3e0e246fd084f8419d409c84ac303f01`: Genus-2 differentials, Cartier-Manin operators, and moduli invariants.
- Round-1 baselines and internal notes: `crypto#6923` (`crypto#7208..7314`, `research/hecdlp_point_splitting_g2_20261204/`), `crypto:src/cryptanalysis/genus_ladder.rs`, `crypto:src/cryptanalysis/genus_ladder_sieve.rs`, `workspace:docs/notes/hyperelliptic-ic-20261122/README.md` (open item c: low-fill 2LP kernel basis), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 2: $\mathcal{M}_2 = \mathcal{H}_2$, genus-2 smooth plane-model obstruction since smooth plane quartics have genus $3$ while smooth plane cubics have genus $1$, motivating direct 3-divisor Exterior-Vieta cubic elimination on $C_2$). [pcc:unverified]

## Crate Architecture

- `src/field.rs`: Counted $\mathbb{F}_p$ / $\mathbb{F}_r$ arithmetic (`FPM = fmul + fsqr + 10 * finv`), `1 finv + 3(k - 1) fmul` Montgomery batch inversion, quadratic character/sqrt tables, space-`O(1)` Tonelli-Shanks, deterministic Miller-Rabin, and fixed-width 512-bit `U512` multi-prime CRT + unsigned alternating-sign Euclidean rational reconstruction.
- `src/invariants.rs`: Programmatic rejection of $j \in \{0, 1728\}$, singular, supersingular, and anomalous elliptic curves (`validate_ordinary_non_special_elliptic`), plus genus-2 general ordinary non-special certification (`certify_general_ordinary_g2_curve`) rejecting singular, isotrivial $y^2 = x^5 + a$ and affine-shifted isotrivial quintics, dihedral $y^2 = x^5 + a x$, bielliptic quintics, non-ordinary Hasse-Witt rank (`det(H) == 0` via the exact $2 \times 2$ Cartier-Manin matrix), anomalous orders, and MOV embedding degrees $k \le 12$.
- `src/curve.rs`: General ordinary Mumford Jacobian arithmetic (`cantor_add` and explicit affine `harley_add`, `harley_double`, `harley_batch_add_inplace` at $W = 32$) and algebraic Weil $L$-polynomial order counting.
- `src/even_pade.rs` (**Lead R2-L1**): Rational non-Weierstrass anchor map $(x_0, y_0) \mapsto (C_{\text{even}} : Y^2 = F_6(X))$ with $\deg(F_6 - Y_\infty^2) \le 2$, Half-GCD ($k = 1$) and direct Padé ($k = 0$) degree-$2$ ($\le g$) residual norm divisor splitter and batched pair harvester tracking regulator $D_\infty = [\infty_+] - [\infty_-] = 2[(x_0, y_0) - \infty_{\text{odd}}]$ as 1 dedicated sparse matrix column.
- `src/rem_tree.rs` (**Lead R2-L2**): Bernstein subproduct / remainder-tree batch smoothness oracle ($P_{\mathcal{B}}(x) \bmod T_{\mathcal{U}}$) with counted Karatsuba polynomial multiplication and batched linear-remainder GCD classification into `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP` (irreducible quadratic prime divisors).
- `src/exterior_vieta.rs` (**Lead R2-L3**): Shared-anchor / Gray-window `2 fmul + 2 fadd` per factor-base point sieve amortization + zero-walk 3-divisor Exterior-Vieta cubic decomposition $C_{s,t}(x) = v_1(x) + (s x + t) u_1(x)$.
- `src/linalg.rs` (**Lead R2-L4a & R2-L4b**): Strict $|\mathcal{B}| < \frac{1}{2}\sqrt{r}$ enforcement, `SpanningTree` vs `Implicit2Core` vs bounded-degree `BoundedContract { d_cap }` ($D_{\text{cap}} \in \{2, 3, 4\}$) 2-core LP contraction, Sparse Wiedemann $\bmod r$, and order-free Markowitz unimodular $\mathbb{Z}$-contraction + 14-prime `U512` CRT Wiedemann recovering both $\operatorname{ord}(D_1)$ and $\log_{D_1}(D_2)$ (`r_or_none = None`).
- `src/solver.rs`, `src/lib.rs`, `src/bin/r2_g2_campaign.rs`: Unified 8-arm Pure-IC coordinate-only solver, 18 unit/principal-divisor/e2e/control/replay tests, and JSON receipt emitter (`receipts/r2_genus2_campaign.json`).

## Headline Results (`receipts/r2_genus2_campaign.json`)

- **End-to-End Coordinate-Only Reliability**: All 8 Pure-IC arms achieved `30/30` (`240/240 = 100%`) coordinate-only `[d_hat] D_1 == D_2` recoveries across $p \in \{131, 251, 521, 1031, 2081\}$ ($r \in [7\,789, 4\,209\,629]$, $|\mathcal{B}|/\sqrt{r} \in [0.040, 0.329] < 0.50$), with `20/20` negative controls rejected and `40/40` bitwise deterministic replays matched in `2.60 s`. [pcc:unverified]
- **Lead R2-L3 (`GraySieve + Zero-Walk Exterior-Vieta`)**: Lowers relation-collection `FPM` across all 5 rungs vs `Frozen-R1-OddPencilSieve-2LP-IC` (`1.47x..1.59x` lower `rel_fpm`: `36,749 -> 24,930 FPM` at $p = 2081$; `21.97x` lower `rel_fpm` than `Frozen-R1-Cantor-2LP-IC` at `547,790 -> 24,930 FPM`, and `3.16x` lower `rel_fpm` than `Frozen-R1-HarleyVieta-2LP-IC` at `78,872 -> 24,930 FPM`) with strictly `0` Jacobian walk steps on every rung, reaching lower median total `FPM` than all sieve arms across $p \in \{131, 251, 521, 1031\}$ (`17,929..160,997 FPM`) while cutting $p = 2081$ matrix `nnz` (`5,051 -> 3,948`) and `max_row_weight` (`31 -> 22`). [pcc:unverified]
- **Lead R2-L1 (`SplitEvenPade` Degree-2 Residual Norm + Regulator `D_inf`)**: Achieves `30/30` solves on $Y^2 = F_6(X)$ (`3x` higher complete-splitting density `1/2` vs `1/6` for odd degree-3 residuals), reducing median total `FPM` vs `Frozen-R1-Cantor-2LP-IC` across all 5 rungs (`137,749 -> 24,644 FPM`, `5.59x` lower at $p = 131$; `842,505 -> 714,970 FPM`, `1.18x` lower at $p = 2081$) and cutting $p = 2081$ matrix `nnz` vs `Frozen-R1-OddPencilSieve-2LP-IC` from `5,051 -> 3,290` (`max_row_weight` `31 -> 16`). [pcc:unverified]
- **Lead R2-L2 (`RemainderTree` + `Quad-1LP`)**: Classifies `100%` of batch candidates (`258..288 / 512` `Quad-1LP` irreducible quadratics per rung); batch-size sweep $M \in \{8..128\}$ lowers $p = 251$ cost from `85.18 -> 84.36 FPM/cand` via Montgomery inversion sharing while quantifying the small-$|\mathcal{B}|$ (`42..83`) schoolbook-remainder crossover (`198.99 FPM/cand` at $M = 8$ vs `232.33 FPM/cand` at $M = 128$ for $p = 2081$) and $O(p^2)$ `Quad-1LP` singleton dilution at $g = 2$. [pcc:unverified]
- **Lead R2-L4 (`BoundedContract(D_cap)` & `OrderFree-CRT`)**: `BoundedContract` cuts `Implicit2Core` Sparse Wiedemann LA `FPM` by `3.20x` at $D_{\text{cap}} = 3$ (`2,331,749 -> 728,226 FPM`, `4,734 -> 3,505 nnz`) and `4.14x` at $D_{\text{cap}} = 4$ (`563,453 FPM`, `3,477 nnz` vs `4,127 nnz` for `SpanningTree`) at $p = 2081$; `Lead-R2-L4-OrderFree-CRT-IC` (`r_or_none = None`) recovers both exact prime subgroup order $\hat{r}$ (`7,789..4,209,629`) and $\hat{d}$ on `30/30` instances with `0` walk steps. [pcc:unverified]

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g2 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path research/hecdlp_pure_ic_r2_g2_20261208/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g2 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path research/hecdlp_pure_ic_r2_g2_20261208/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- research/hecdlp_pure_ic_r2_g2_20261208/receipts/r2_genus2_campaign.json
```
