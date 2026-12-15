# `hecdlp_pure_ic_unified`: Unified Multi-Genus (`g = 2..9`) Zero-Dependency Pure-IC Rust Library & CLI

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty
`[dependencies]`) consolidating the Round-4/Round-5 zero-walk Pure Index-Calculus (Pure-IC)
primitives across all eight hyperelliptic genera `g = 2, 3, 4, 5, 6, 7, 8, 9` on strictly general
ordinary non-special curves (`j != 0, 1728`, `Aut = {+-1}`, `Cartier-Manin rank == g`,
`4 * |B|^2 < r`). [pcc:unverified]

## Build & Verification Commands

```bash
cd research/hecdlp_pure_ic_unified_g2_g9_20261213

# 1. Run all 17 unit & integration tests across g = 2..9
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-unified TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo test --release

# 2. Strict lint & formatting gates
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-unified TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo clippy --all-targets -- -D warnings
rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

# 3. Deterministic full-campaign replay (0-byte diff against receipts/r5_unified_g2_g9_campaign.json)
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-unified TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo run --release --bin hecdlp_pure_ic_cli -- \
  --mode all-genera-campaign --out /Volumes/SSD990-2/tmp-r5/replay_unified.json
cmp -s receipts/r5_unified_g2_g9_campaign.json /Volumes/SSD990-2/tmp-r5/replay_unified.json
```

## CLI Flags (`hecdlp_pure_ic_cli`)

| Flag | Values | Default | Description |
| --- | --- | --- | --- |
| `--genus` | `2..9` | `4` | Target hyperelliptic genus `g` |
| `--prime` | odd prime `p > 2g + 1` | genus default | Base prime field `F_p` |
| `--mode` | `known-order`, `order-free`, `ntt-parity`, `all-genera-campaign` | `all-genera-campaign` | Execution mode |
| `--targets` | `K >= 1` (e.g. `1, 4, 16, 32`) | `1` | Number of disjoint target divisors |
| `--seed` | `u64` | `539365907` | Deterministic PRNG seed |
| `--out` | `<path.json>` | stdout | Deterministic JSON output path |

## Single-Mode Examples

```bash
# Known-order single-target solve at genus 8
cargo run --release --bin hecdlp_pure_ic_cli -- --mode known-order --genus 8 --targets 1

# Order-free (r = None) multi-target CRT solve at genus 3 with K = 16 targets
cargo run --release --bin hecdlp_pure_ic_cli -- --mode order-free --genus 3 --targets 16

# 100% Pellet / Samuelson-Berkowitz / 2- & 3-prime cyclic NTT parity check at genus 9
cargo run --release --bin hecdlp_pure_ic_cli -- --mode ntt-parity --genus 9
```

## Documentation & Receipts

- [PROTOCOL.md](PROTOCOL.md): Mandatory Pure-IC rules, curve/subgroup guards, and accounting model.
- [RESULTS.md](RESULTS.md): Exact campaign metrics across `g = 2..9` matching
  `receipts/r5_unified_g2_g9_campaign.json`. [pcc:unverified]
