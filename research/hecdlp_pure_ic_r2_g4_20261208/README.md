# Round-2 Pure-IC Genus-4 (`g = 4`) Point Splitting & HECDLP (`hecdlp_pure_ic_r2_g4`)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`) implementing and benchmarking Round-2 Pure Index Calculus point-splitting, algebraic sieving, Recillas-Smith plane-quintic cover transfer, bounded-degree 2-core contraction, and order-free Multi-Prime CRT HECDLP solvers on strictly general, asymmetric, ordinary, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ over $\mathbb{F}_p$ (tracking **PR `#7418`**, following Round-1 `crypto#6926` / `crypto#7208..#7314`). [pcc:unverified]

## Crate Layout

- `Cargo.toml`: Standalone workspace crate with empty `[dependencies]`.
- `src/field.rs`: Exact counted prime-field arithmetic `Fp` (`FPM = fmul + fsqr + 10*finv`), AMM/torus cube-root tables `FieldTables`, `u128` scalar ring `ModR`, deterministic `Rng64`, and arbitrary-precision `BigUint` (Stein `gcd` + Garner mixed-radix Multi-Prime CRT reconstruction).
- `src/poly.rs`: Stack polynomials `Poly`, Karatsuba dynamic polynomials `PolyVec` for subproduct/remainder trees, `ModU4`, `split_r1_pellet_cz`, deterministic Zero-CZ Euler-Ferrari `split_ferrari_zero_cz`, and `(1,1,2)` `split_ferrari_and_quad1lp`.
- `src/curve.rs`: Programmatic curve/cubic admission guards (`validate_nonspecial_depressed_cubic` enforcing $j \neq 0, 1728$, `hasse_witt_matrix_and_lpoly_mod_p` enforcing Hasse-Witt rank $4$, `validate_subgroup_order_nonspecial`, `Curve4::new_general_ordinary`), Mumford `Div4`, Cantor arithmetic, and `W = 32` batched-inversion `add_batch_lanes`.
- `src/linalg.rs`: `LpGraphDsu`, Frozen-R1 `build_rows_spanning_tree`, **Lead R2-L4a** `build_bounded_2core` (`D_cap in {0, 2, 3, 4}`), Sparse Wiedemann (`wiedemann_full`, `wiedemann_target_ratio`), and **Lead R2-L4b** division-free $\pm 1$ `IntCycleExtractor` + `certify_lattice_multiple_crt`.
- `src/order.rs`: Pure-IC Jacobian order `#J(C_4)(F_p)` certification (exact $N_1, N_2$ + Hasse-Witt $L(T) \bmod p$ + Rolle real-trace quartic bounds + homogeneous sieve $\mathbb{Z}$-lattice Multi-Prime CRT determinant `gcd`), cross-checked on small primes against exact $\mathbb{F}_{p^k}$ ($k \le 4$) Newton-Girard $L(1)$.
- `src/pade_even.rs`: **Lead R2-L1** balanced split even model $Y^2 = F_{10}(X)$, truncated principal part $Y_\infty(X)$, Half-GCD Padé degree-$\le 4$ residual norm splitting ($k \in \{2, 1, 0\}$), dedicated regulator column $D_\infty = [\infty_+] - [\infty_-]$, and exact `Jac(C_4)` principal-divisor verification.
- `src/rem_tree.rs`: **Lead R2-L2** Bernstein factor-base subproduct tree $T_{\mathcal{B}}$ and batch candidate remainder-tree smoothness oracle (`0LP`, `Deg1-1LP`, `Deg1-2LP`, `Quad-1LP`, zero per-candidate $x^p \bmod u_j$, zero CZ) + batch-$M$ crossover profiler.
- `src/gray_sieve.rs`: `Frozen-R1-OddPencilSieve-IC` vs **Lead R2-L3a** Rank-1 Gray-code sliding-window quintic-residual sieve (`2 fmul`/point per stepped 4th point + intra-block curve-root skip masks).
- `src/phi4_quintic.rs`: **Lead R2-L3b** general asymmetric non-isotrivial Recillas-Smith $\Phi_4$ `(2^4)`-correspondence ($j(h) \neq 0, 1728$) onto Brill-Noether certified plane quintics $G_5(X_0, X_1, X_2) = 0$ (`d(4) = 5`) + Diem `2LP` point-pencil line-section solver.
- `src/solvers.rs` & `src/lib.rs`: Unified coordinate-only `solve_pure_ic` dispatch, real-matrix `D_cap` profiler, Order-Free CRT solver (`r_opt = None`), and `16` unit tests.
- `src/bin/r2_g4_campaign.rs` & `receipts/r2_genus4_campaign.json`: Reproducible multi-rung benchmark runner and bitwise-deterministic JSON receipt.

## Headline Summary (`p = 53 .. 509`, `r` up to `4,111,923,353`)

- **Lead R2-L3a (`R2-L3a-GrayCodeSieve-Dcap3-IC`)** wins overall across all 5 general ordinary rungs, cutting relation-collection `FPM` by **`2.86x`** at $p = 509$ (`718,399 -> 250,766 FPM`) and reaching **`1,140,275` total cold FPM** (`1.15x` below `Frozen-R1-OddPencilSieve-IC` `1,316,580`, **`11.47x` below** `Frozen-R1-Cantor-IC` `13,081,007`, and **`11.57x` below** `Frozen-R1-Ferrari-Quad1LP-IC` `13,195,346`). [pcc:unverified]
- **Lead R2-L1 (`R2-L1-SplitEvenPade-IC`)** verifies `731/731` exact `Jac(C_4)` group-law principal-divisor identities on degree-$\le 4$ Half-GCD Padé residuals with dedicated regulator column $D_\infty = [\infty_+] - [\infty_-]$, solves `25/25` challenges, and outperforms both `Frozen-R1-Cantor-IC` and `Frozen-R1-Ferrari-Quad1LP-IC` at $p = 509$ (`12,673,953` vs `13,081,007` / `13,195,346 FPM`) while cutting active LA columns `187 -> 110`. [pcc:unverified]
- **Lead R2-L2 (`R2-L2-BernsteinRemTree-IC`)** achieves `100%` decision parity (`2,560/2,560` candidates across $M \in \{1, 4, 8, 16, 32, 64\}$) without Frobenius or CZ, beating `Frozen-R1-Cantor-IC` and `Frozen-R1-Ferrari-Quad1LP-IC` end-to-end at $p = 53$ (`655,808 FPM`) and $p = 83$ (`1,174,237` vs `1,553,977 FPM`, `1.32x`) while quantifying the exact Karatsuba vs Euler-Ferrari cubic-screen crossover at $p = 509$ (`|B| = 62`). [pcc:unverified]
- **Lead R2-L3b (`R2-L3b-Phi4-PlaneQuintic-IC`)** certifies unique plane quintics (`quartic_rank == 15`, `quintic_rank == 20`, `d(4) = 5`, $j(h) \in \{57, 42, 72, 292\} \not\equiv 0, 1728 \pmod p$) and solves `20/20` live coordinate-only challenges across $p \in \{131, 181, 251, 331\}$, beating native `Frozen-R1-Ferrari-Quad1LP-IC` at $p = 131$ (`1,807,820` vs `2,056,859 FPM`, `1.14x`) while establishing that native odd-model `R2-L3a-GrayCodeSieve` wins by `6.3x - 12.2x` at $g = 4$ where hyperelliptic and plane-quintic `2LP` exponents tie at $\widetilde{O}(p^{3/2})$. [pcc:unverified]
- **Lead R2-L4 (`Bounded-2Core-Dcap` & `R2-L4b-OrderFree-CRT-IC`)**: On real harvested `Jac(C_4)` `2LP` matrices at $p = 509$, `D_cap = 3` contracts active 2-core LPs `138 -> 56` (`202 -> 120` cols) and cuts Wiedemann LA `FPM` by **`2.04x`** (`1,940,266 -> 951,192`; **`2.24x`** to `868,006` at `D_cap = 4`); Order-Free CRT (`r_opt = None`) discovers exact prime $r$ on `25/25` challenges and solves $p = 509$ ($r = 4{,}111{,}923{,}353$) in **`3,535,147 FPM`** (`3.70x` below `Frozen-R1-Cantor-IC` without being given `r` or `#J`). [pcc:unverified]

## Prior Art & KB Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry / Diem factor bases & 2LP graphs)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic IC endomorphism baseline context)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree polynomial reduction)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincaré reducibility & cover embedding floors)
- `source:2d3669196affd19d5c651097061df1a6` (Recillas-Smith genus-3/4 correspondences)

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g4 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_pure_ic_r2_g4_20261208/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g4 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_pure_ic_r2_g4_20261208/Cargo.toml \
  --bin r2_g4_campaign --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```
