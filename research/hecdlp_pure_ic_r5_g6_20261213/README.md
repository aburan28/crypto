# Round-5 Pure Index Calculus Genus-6 (`g = 6`) Crate (`hecdlp_pure_ic_r5_g6_20261213`)

Standalone, zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) implementation and IC-vs-IC benchmark suite for **Genus-6 (`g = 6`) Pure Index Calculus (HECDLP)** on strictly general ordinary asymmetric curves (`Aut(C_6) = {+-1}`, Cartier-Manin rank `6`, non-anomalous `#J != p^6`, `r != p`, MOV `k > 12`, `|FB|/sqrt(r) < 0.50`) and polynomial-cubic `Phi_6` plane-sextic covers (`d(6) = 6`, `j(h) != 0, 1728`, `deg5_null_dim = 0`, `deg6_null_dim = 1`), evaluated head-to-head against frozen Round-4 (`PR #8105`), Round-3 (`PR #7590`), and Round-2 (`PR #7420`) Pure-IC baselines.

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / Diem factor bases & plane-curve index calculus.
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao fall degree & rational-approximation splitting.
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare embedding floor & plane-curve degree bounds.
- Prior Rounds: Round 1 (`PR #6928`), Round 2 (`PR #7420`), Round 3 (`PR #7590`), Round 4 (`PR #8105`, frozen baseline).

## Round-5 Pure-IC Mechanisms

1. **`R5-L2` — 2-Hit 4-Node Conic Slope Bucketing (`deg 6 -> deg 4 -> deg 2` Zero-Frobenius Pellet-Stickelberger) & 6-Rung High-Prime `Phi_6` Crossover Ladder (`src/phi6.rs`)**:
   - Evaluates the universal Riemann-Hurwitz 4-node adjoint conic pencil `C_0 + t C_1 = 0` across dense FB points in a single `fp_batch_invert` (`1 finv`), harvesting `4`-hit `0LP`, `3`-hit Vieta `1LP`, and `2`-hit `deg 2` residual quadratics decided with zero Frobenius powers via integer Jacobi Pellet-Stickelberger (`jacobi_u64(b1^2 - 4 b0, p) == 1`) + cold `sqrt_tbl`, paired with Cavallar-Markowitz SGE, Sign-Split `+-1` zero-mul CSR delayed-reduction Block Wiedemann (`b = 8` default, `b = 16` head-to-head on `p >= 997`), and zero-walk `S_Phi` target descent (`descent_group_ops == 0`).
   - Extends the `Phi_6` crossover ladder to 6 primes `p in {251, 509, 733, 997, 1277, 1543}` (up to `64`-bit exact Kedlaya `#J(C_6)(F_p) = 13,644,015,382,080,985,324` via 51-bit 1/2/3-prime NTT + `U256Acc` delayed-reduction Kedlaya cohomology in `src/kedlaya.rs`). [pcc:unverified]
2. **`R5-L3` & `R5-L4` — Sign-Split `+-1` Zero-Mul CSR `U256Acc` Delayed-Reduction `b = 4 / 8 / 16` Block Wiedemann (`src/linalg.rs`, `src/solvers.rs`)**:
   - Partitions each CSR row into unit `+1` (`pos_cols`), unit `-1` (`neg_cols`, accumulated in a separate `U256Acc` and subtracted once mod `r` with `0 fmul`), and non-unit heavy entries (`gen_cols`), paired with a provably full-rank sparse `+-1` Coppersmith projection `X` (`0 fmul`) and const-generic `8x8 / 16x16 / 32x32` Beckermann-Labahn Matrix Berlekamp-Massey (`0` dense fallback).
   - Benchmarked on identical `D_cap = 3` 2D Bi-Gray matrices (`6`-way ablation across `p in {73, 131, 251}`, `100%` 6-way proportionality) and combined with Unimodular `+-1` `Z`-SGE Order-Free (`r = None`) CRT multi-target recovery (`K in {1, 4, 16, 32}` across `p in {29, 31, 37}`). [pcc:unverified]

## Directory Layout

- `Cargo.toml` — Zero-dependency crate manifest (`edition = "2021"`, `publish = false`).
- `PROTOCOL.md` — Frozen experimental protocol, curve guards, and acceptance gates.
- `RESULTS.md` — Full tables and empirical receipts matching `receipts/r5_genus6_campaign.json`.
- `receipts/r5_genus6_campaign.json` — Deterministic timestamp-free JSON campaign receipt (`34,580` bytes, `0`-byte bitwise `--out` replay diff). [pcc:unverified]
- `src/` — Pure-Rust library (`field.rs`, `curve.rs`, `kedlaya.rs`, `poly.rs`, `ntt.rs`, `linalg.rs`, `phi6.rs`, `solvers.rs`, `lib.rs`) and campaign runner (`src/bin/r5_g6_campaign.rs`).

## Reproduction & Verification Commands

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g6
export TMPDIR=/Volumes/SSD990-2/tmp-r5
mkdir -p "$TMPDIR"

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
/Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
/Users/adamburan/.cargo/bin/cargo run --release --bin r5_g6_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out "$TMPDIR/verify_r5_g6.json"
cmp -s receipts/r5_genus6_campaign.json "$TMPDIR/verify_r5_g6.json" && echo "0-BYTE EXACT REPLAY"
```
