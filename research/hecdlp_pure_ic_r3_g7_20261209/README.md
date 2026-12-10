# `hecdlp_pure_ic_r3_g7_20261209`

Standalone zero-dependency pure-Rust (`edition = "2021"`) Round-3 Pure Index Calculus (`IC-vs-IC`) crate for strictly ordinary general asymmetric genus-7 curves (`C_7` and 8-nodal plane septics `Phi_7`), tracking PR `#7591`.

## Modules
- `src/field.rs`, `src/poly.rs`, `src/curve.rs`, `src/kedlaya.rs`: `F_p`, `u128`/`U256`, Cantor `Jac(C_7)`, `SplitEvenModel7`, and pure-algebraic Kedlaya `p`-adic cohomology `#J(C_7)(F_p)` (`17 <= p <= 59`).
- `src/ntt.rs`: **R3-L1** 2-prime NTT (`P1 = 998244353`, `P2 = 1004535809`) + Newton power-series reciprocal `div_rem_ntt` + `NttRemainderOracle` with honest `1 mul = 1 fmul` accounting.
- `src/splitting.rs`, `src/solvers.rs`: Frozen Round-2 Pure-IC baselines, **R3-L2** `R3L2FusedSplitEvenGraySieve`, **R3-L4** `R3L4BlockWiedemannB4(d_cap)`, and `solve_order_free_crt_multi_target`.
- `src/plane_septic.rs`: **R3-L3** 8-nodal `Phi_7` plane septic construction, `run_node_anchored_pencil_sieve` (`deg 7 -> deg 5`), and live coordinate-only `solve_phi7_coordinate_dlp`.
- `src/linalg.rs`: 2-core pruning, `D_cap` contraction, scalar Sparse Wiedemann, **R3-L4** `block_wiedemann_b4_solve`, and `order_free_crt_left_kernel`.
- `src/bin/r3_g7_campaign.rs`: Deterministic campaign binary (`--out <path>`) emitting `receipts/r3_genus7_campaign.json`.

## Reproduction
```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g7 cargo test --release --jobs 2
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g7 cargo run --release --bin r3_g7_campaign -- --out receipts/r3_genus7_campaign.json
```

See [PROTOCOL.md](PROTOCOL.md) and [RESULTS.md](RESULTS.md) for full methodology and receipt-matched tables. Prior art / KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-2 `crypto#7421` (`crypto#7436..#7443`) [pcc:unverified].
