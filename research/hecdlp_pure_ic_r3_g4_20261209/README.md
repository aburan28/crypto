# Round-3 Pure-IC Genus-4 (`g = 4`) Point Splitting & HECDLP (`hecdlp_pure_ic_r3_g4`)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, empty `[dependencies]`) implementing and benchmarking Round-3 Pure Index Calculus remainder-tree arithmetic, fused split-even degree-$\le 4$ Gray-code Padé norm sieving, node-anchored 2-nodal $\Phi_4$ plane-quintic pencil calculus, and `b = 4` Block Wiedemann / Order-Free multi-target HECDLP solvers on strictly general, asymmetric, ordinary, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ over $\mathbb{F}_p$ (tracking **PR `#7588`**, strictly vs frozen Round-2 Pure-IC baselines from `PR #7418` / `crypto#7438`, following Round-1 `PR #6926`). [pcc:unverified]

## Crate Layout

- `Cargo.toml`: Standalone package (`name = "hecdlp_pure_ic_r3_g4"`, `edition = "2021"`, empty `[dependencies]`).
- `src/field.rs`: Counted prime-field arithmetic `Fp` (`FPM = fmul + fsqr + 10*finv`), AMM/torus cube-root tables `FieldTables`, `u128` modular ring `ModR`, deterministic `Rng64`, and `BigUint` (Stein `gcd` + Garner mixed-radix Multi-Prime CRT).
- `src/poly.rs`: Stack polynomials `Poly`, Karatsuba dynamic polynomials `PolyVec`, `ModU4`, `all_distinct_fp_roots_deg_le3` deterministic cubic/quadratic root extractor, Zero-CZ Euler-Ferrari `split_ferrari_zero_cz`, and `(1,1,2)` `split_ferrari_and_quad1lp`.
- `src/curve.rs`: Programmatic admission guards (`validate_nonspecial_depressed_cubic` asserting $j \neq 0, 1728$, `hasse_witt_matrix_and_lpoly_mod_p` asserting Hasse-Witt rank $4$, `validate_subgroup_order_nonspecial`, `Curve4::new_general_ordinary`), Mumford `Div4`, Cantor arithmetic, and `W`-lane batched `add_batch_lanes`.
- `src/linalg.rs`: `LpGraphDsu`, `Bounded2CoreSystem` (`D_cap = 3` contraction + reverse-chronological `EliminatedLpRule` LP log reconstruction), `Frozen-R2-ScalarWiedemann`, and `IntCycleExtractor` + `certify_lattice_multiple_crt`.
- `src/block_wiedemann.rs`: **Lead R3-L4** `b = 4` Block Wiedemann (`spmv_block4`, `8 x 8` Beckermann-Labahn / Coppersmith Matrix Berlekamp-Massey `matrix_berlekamp_massey_b4`, `block_wiedemann_target_ratio_b4`, `block_wiedemann_full_logs_b4`, `compare_block4_vs_scalar_on_system`).
- `src/ntt_rem_tree.rs`: **Lead R3-L1** 2-prime Cooley-Tukey NTT ($P_1 = 998{,}244{,}353$, $P_2 = 1{,}004{,}535{,}809$) with precomputed twiddles, `u128` Garner CRT, Harvey 4-transform Newton power-series reciprocal `inv_series_ntt`, half-length cyclic wrap-around `div_rem_ntt`, and `SubproductFbTree` crossover sweep (`1 mul = 1 fmul`).
- `src/even_gray_sieve.rs`: **Lead R3-L2** `SplitEvenModel` ($Y^2 = F_{10}(X)$, $\deg E_4 \le 4$, regulator $D_\infty = [\infty_+] - [\infty_-]$), `Frozen-R2-SplitEvenPade-IC`, and `solve_r3_l2_fused_split_even_gray_ic` (`0..2 fmul`/FB-point Gray-code Padé norm sieve + 1-divisor Half-GCD linear-pencil descent).
- `src/gray_sieve.rs`: Odd-model Rank-1 Gray-code quintic-residual `2LP` sieve (`Frozen-R2-OddGrayCodeSieve-IC` and `R3-L4-OddGray-BlockWiedemann-IC`) + homogeneous $\mathbb{Z}$-relation harvester.
- `src/phi4_nodal_sieve.rs`: **Lead R3-L3** cold $O(p)$ univariate $\gcd(g_x, g_x')$ singular-locus discovery, cold $O(p \log p)$ Node-Pencil Cubic Fibration (`deg 5 -> deg 3` residual, $20\times$ smoothness jump), second-node & pointed-line (`deg 5 -> deg 4`, $5\times$ jump) batch-inverted Vieta harvesting, and 8-lane Recillas `(2^4)`-correspondence pushforward vs `Frozen-R2-Phi4-PlaneQuintic-Diem2LP`.
- `src/order.rs`, `src/solvers.rs`, `src/lib.rs`: Pure-IC Jacobian order `#J(C_4)(F_p)` certification, unified coordinate-only `solve_pure_ic_r3`, `solve_r3_l4_order_free_multi_target_ic` ($K \in \{1, 4, 16\}$ with `r_opt = None`), and `17` unit/integration tests.
- `src/bin/r3_g4_campaign.rs` & `receipts/r3_genus4_campaign.json`: Deterministic timestamp-free campaign runner (`--out <path>`) and JSON receipt (`377/377` verified coordinate-only HECDLP solves). [pcc:unverified]

## Headline Summary (`377/377` Verified Coordinate-Only `[d_hat] D_1 == D_2` Solves)

- **Lead R3-L2 (`R3-L2-FusedSplitEvenGray-IC`)** cuts total cold `FPM` relative to `Frozen-R2-SplitEvenPade-IC` by **`8.226x..17.251x`** across $p \in \{83, 131, 251, 509\}$ (`13,022,469.80 -> 754,897.20` mean `FPM` / `12,828,961 -> 737,415` median `FPM` at $p = 509$) and beats Round-2's overall champion `Frozen-R2-OddGrayCodeSieve-IC` on **`4/5` rungs (`1.070x..1.442x` across `p = 83..509`)**, while recording an honest `0.051x` (`4,298,776.80` vs `219,387.80 FPM`) at $p = 53$ where tiny $|\mathcal{B}_{\text{aff}}| = 14$ shifts cycle completion to Stage-2 Padé pencil descent. [pcc:unverified]
- **Lead R3-L4 (`R3-L4-OddGray-BlockWiedemann-IC` & Order-Free Multi-Target)** beats `Frozen-R2-OddGrayCodeSieve-IC` across **all `5/5` rungs (`1.047x..1.448x`, reaching `752,108.20` mean / `734,473` median cold `FPM` at `p = 509`)**; on identical `D_cap = 3` 2-core matrices ($p \in \{131, 251, 509\}$, $N \in [46, 111]$), `b = 4` Block Wiedemann cuts sequential `SpMV` passes **`3.357x..3.733x`** (`336 -> 90` at $p = 509$) and LA `FPM` **`1.534x..1.839x`** (`100%` exact FB log-vector parity, honest `0.544x..0.713x` LA `FPM` at tiny $N \in \{28, 35\}$); Order-Free (`r_opt = None`) Multi-Target recovers **`84/84` targets** across $p \in \{83, 131, 251, 509\}$, $K \in \{1, 4, 16\}$ with **`6.935x..13.576x`** amortization at $K = 16$ (`287,841.12 FPM/target` at $p = 509$, `3.78x` below single-target known-order `Frozen-R2-OddGrayCodeSieve-IC`). [pcc:unverified]
- **Lead R3-L3 (`R3-L3-Phi4-NodeAnchored-IC`)** discovers `2` certified $\mathbb{F}_p$-rational ordinary double points cold in $O(p)$ across all 5 rungs $p \in \{131, 181, 251, 331, 509\}$ ($j(h) \in \{23, 59, 146, 43, 286\} \not\equiv 0, 1728 \pmod p$, `quartic_rank == 15`, `quintic_rank == 20`), measures a **`15.299x..20.611x` split-line yield jump** over unpointed degree-5 lines (`0.1275..0.1718` vs `1/120`, and **`3.710x..5.016x`** over pointed degree-4 `0.0254..0.0392`), cuts cold setup `FPM` **`2.55x..8.77x`**, and beats `Frozen-R2-Phi4-PlaneQuintic-Diem2LP` on **all `5/5` rungs (`1.001x..3.625x`, `34,991,781.20 -> 9,652,889.40 FPM` at `p = 509`)**, while native hyperelliptic `R3-L2`/`R3-L4` remain `9.6x..12.2x` faster at $p = 509$. [pcc:unverified]
- **Lead R3-L1 (`R3-L1-NTT-RemainderTree`)** achieves **`100%` (`10,240/10,240`) 3-way classification parity** across $M \in \{16, 64, 256, 512\}$ and $|\mathcal{B}| \in \{64, 128, 256, 512, 1024\}$ ($p \in \{251..4093\}$) with every 2-prime NTT and CRT multiplication charged at `1 mul = 1 fmul`, crossing over `Frozen-R2-Schoolbook-RemTree` at $|\mathcal{B}| = 512, M \in \{256, 512\}$ (`1.061x`: `2,551.56 -> 2,405.86 FPM/cand`) and reaching **`1.353x`** at $p = 4093, |\mathcal{B}| = 1024, M \in \{256, 512\}$ (`4,866.39 -> 3,596.93 FPM/cand`; honest `0.915x..1.010x` below crossover and `0.060x..0.511x` vs `O(1)`-degree `Frozen-R2-Frobenius/ZeroCZ` `210.33..254.46 FPM/cand`). [pcc:unverified]

## Prior Art & KB Citations

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry / Diem factor bases & 2LP graphs)
- `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic IC endomorphism baseline context; Round-1 `PR #6926`)
- `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree polynomial reduction)
- `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincaré reducibility & cover embedding floors)
- `source:2d3669196affd19d5c651097061df1a6` (Recillas-Smith genus-3/4 correspondences; Round-2 `PR #7418` / `crypto#7438`)

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g4 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_pure_ic_r3_g4_20261209/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g4 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_pure_ic_r3_g4_20261209/Cargo.toml \
  --bin r3_g4_campaign --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out /Volumes/SSD990/hecdlp-g4/research/hecdlp_pure_ic_r3_g4_20261209/receipts/r3_genus4_campaign.json
```
