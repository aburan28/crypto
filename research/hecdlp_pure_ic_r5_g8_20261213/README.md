# Round-5 Pure Index-Calculus Genus-8 (`g = 8`) Frontier

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) advancing pure index calculus (IC) on general ordinary non-special genus-8 curves (`j != 0, 1728`, `Aut = {+-1}`, Cartier-Manin rank `8`, `|B| < 0.5 * sqrt(r)`, zero group walks) against Frozen Round-4 champions (`PR #8107`).

Prior art & KB lineage: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, and PRs `#6930` (R1), `#7422` (R2), `#7592` (R3), and `#8107` (R4).

## Quick Verification & Bitwise Replay

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g8
export TMPDIR=/Volumes/SSD990-2/tmp-r5

cargo test --release --jobs 2 --config profile.test.debug=0 --config profile.release.debug=0
cargo clippy --all-targets --jobs 2 --config profile.dev.debug=0 -- -D warnings
rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

# Deterministic 0-byte bitwise JSON replay check:
cargo run --release --bin r5_g8_campaign --jobs 2 --config profile.release.debug=0 -- --out "$TMPDIR/replay_r5_g8.json"
cmp -s receipts/r5_genus8_campaign.json "$TMPDIR/replay_r5_g8.json" && echo "ZERO_BYTE_DIFF_OK"
```

## Key Modules

- `src/fast_km_octic_r5.rs`: Minimal-degree `d_0 = 2g + 1 = 17` pre-factored Kamal-Khuri-Makdisi Jacobian engine `FastKmOctic8` (`dim = (10, 27, 44)`, `n_eval = 71`, static sparse `H_{V_3}`, `V_1 x V_1 -> V_2` tensor for `n_eval`-free `is_zero`, negation-free `addflip`-chain `mul_u256`), 2-hit 13-node adjoint quartic & node-line slope bucketing (`deg 8 -> deg 6 -> deg 4`), and coordinate-only `solve_phi8_r5_dlp`.
- `src/sign_split_bw_r5.rs`: Sign-split `+-1` zero-multiply CSR delayed-reduction adaptive `b = 1 / 4 / 8 / 16` Block Wiedemann (`8x8`, `16x16`, and `32x32` Beckermann-Labahn Matrix BM over `F_r^{b x b}[x]`, `u128` + exact `U320`) with Coppersmith zero-mul `+-1` left projection.
- `src/solvers_r5.rs`: Unified Round-5 vs Frozen Round-4 hyperelliptic `Jac(C_8)` solver wrapper and exact OLS log-log empirical FPM exponent fitter (`beta`, `R^2`, Student-`t` 95% CI).
- `src/bin/r5_g8_campaign.rs`: Deterministic 6-track campaign emitting `receipts/r5_genus8_campaign.json` (`31,343` bytes).

## Headline Receipts (`receipts/r5_genus8_campaign.json`) [pcc:unverified]

- **Disjoint Solve Ledger**: `228/228` coordinate-only `[d_hat] D_1 == D_2` recoveries (`81` known-order + `129` order-free + `18` control, `0` failures) + `20` non-DLP benchmark runs + `12/12` negative controls rejected + `7/7` exclusion guards rejected [pcc:unverified].
- **`FastKmOctic8` (`d_0 = 17`) vs Frozen-R4 `KhuriMakdisiOctic` (`d_0 = 22`)**: `2.67x..2.76x` lower `addflip` FPM and `6.14x..7.61x` lower 12-bit scalar-multiplication FPM across `p in {73, 101, 127, 199, 251}`, plus `1.745x` faster paired E2E live DLP at `p = 73` (`138,202,000` vs `241,179,368` FPM on the exact same 50-bit subgroup) [pcc:unverified].
- **8-Prime Live `J(D'_8)(F_p)` DLP Ladder (`p in {73, 101, 127, 151, 199, 251, 307, 401}`)**: All `8/8` primes solved live coordinate-only up to 70-bit `#J` multiple `760,571,144,137,022,525,447` (`p = 401`, `b = 16` in `86` passes, `100.0%` unit `+-1` entries) and 50-bit Order-Free recovery `663,912,494,241,673` (`p = 73`), with OLS `beta_{Phi_8, total} = 0.2119` (`R^2 = 0.3959`) and `beta_{Phi_8, LA} = 2.2718` (`R^2 = 0.9553`) [pcc:unverified].
- **Sign-Split `+-1` Zero-Mul CSR Adaptive BW (`b = 1/4/8/16`)**: Sweeps all `6/6` hyperelliptic rungs `p in {23, 31, 43, 59, 71, 79}` (up to 51-bit `#J`) against Frozen Round-4, and sweeps `6/6` identical-matrix LA shootouts by `1.0250x..4.7266x` vs Frozen-R4 `BW8` (`4.7266x` at `p = 31` fixing Round-4's `0.177x` small-matrix regression, `3.9987x..39.9793x` vs R3 `BW4`, `38.3127x..397.5865x` vs Scalar) while `b = 16` cuts `N = 200` SpMV passes `1.8182x` (`80 -> 44`) [pcc:unverified].

See `PROTOCOL.md` for full methodology and `RESULTS.md` for all tables matching `receipts/r5_genus8_campaign.json` verbatim.
