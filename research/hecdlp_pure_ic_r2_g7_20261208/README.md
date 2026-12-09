# Round-2 Pure Index Calculus (`IC-vs-IC`) — Genus 7 (`g = 7`, PR `#7421`)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) Round-2 investigation of genus-7 point splitting, split even-model Pade norms, Bernstein remainder trees, Gray-code sieving, Brill-Noether `Phi_7` 8-nodal plane septics, and bounded-degree `D_cap` / order-free CRT Sparse Wiedemann on strictly ordinary general asymmetric curves (`Cartier-Manin rank = 7`, zero generic collision-walk code) [pcc:unverified].

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Round-1 baseline crate: `research/hecdlp_point_splitting_g7_20261204/` (`crypto#6929`, merged in `crypto#7208..7314`).

## Reproduction

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g7 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g7 \
  /Users/adamburan/.cargo/bin/cargo run --release --bin r2_g7_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```
