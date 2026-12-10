# Round-3 Pure Index Calculus Frontier at Genus 9 (`g = 9`)

Standalone, zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) implementation and reproducible benchmark suite for Round-3 Pure Index Calculus HECDLP on strictly ordinary asymmetric non-special genus-9 curves (`codex/hecdlp-pure-ic-r3-g9-20261209`, tracking draft `isogeny-labs/crypto#7593`).

## Provenance & Prior Art

- KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases), `source:7941c3f458dce0001ddcd14423fa8e84` (HEC IC structure), `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree), and `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor).
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5: $\Phi_9$ plane-octic degree $d(9) = 8$).
- Prior genus-9 campaigns: Round-1 (`crypto#7208..#7314`, `workspace#472`) and Round-2 (`crypto#7436..#7443`, `workspace#481`).

## Crate Layout

| File | Responsibility |
| --- | --- |
| `Cargo.toml` | Zero-dependency standalone crate (`edition = "2021"`, `[[bin]] r3_g9_campaign`) |
| `src/u256.rs`, `src/field.rs`, `src/poly.rs` | Exact 256-bit arithmetic, $\mathbb{F}_p$ arithmetic with `OpCounter`, univariate polynomials |
| `src/jacobian.rs`, `src/order.rs` | Genus-9 Cantor arithmetic, Cartier–Manin rank-9 & policy validation, Kedlaya/CRT order tools |
| `src/splitting.rs` | Frozen Round-2 Frobenius `Quad-2LP`/`B=2` & Schoolbook remainder tree oracles |
| `src/ntt.rs` | **R3-L1**: Multi-prime NTT (1/2/3-prime Garner CRT) + Newton-reciprocal division + `NttRemainderTreeOracle` |
| `src/even_pade.rs` | **R3-L2**: Split-even deg-$\le 9$ Padé + Fused quadratic-form binary-reflected Gray-code sieve (`0 fmul`/step) |
| `src/phi9_octic.rs` | **R3-L3**: Rational node finder, node-anchored deg-5 line sieve, pure-Rust `KhuriMakdisiJac9` on $J(D'_9)(\mathbb{F}_{199})$, coupled `(D'_9, C_9)` coordinate-only DLP |
| `src/wiedemann.rs`, `src/block_wiedemann.rs` | Frozen Round-2 `D_cap=4` + Scalar Wiedemann (`b=1`) and **R3-L4** Block Wiedemann (`b=4`) with Beckermann–Labahn right $\sigma$-basis |
| `src/solver.rs` | Coordinate-only HECDLP arms + **R3-L4** Order-Free (`r_opt = None`) full-kernel multi-target (`K in {1, 4, 16}`) descent |
| `src/lib.rs` | Module exports and `15` deterministic release unit/integration tests |
| `src/bin/r3_g9_campaign.rs` | Deterministic campaign runner emitting `receipts/r3_genus9_campaign.json` via `--out` |

## Reproducing All Gates & Receipts

Run from `/Volumes/SSD990/hecdlp-g9` (keeping build artifacts on `/Volumes/SSD990`):

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g9
MANIFEST=research/hecdlp_pure_ic_r3_g9_20261209/Cargo.toml
FLAGS="--jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0"

# 1. Formatting & Clippy
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check \
  research/hecdlp_pure_ic_r3_g9_20261209/src/*.rs \
  research/hecdlp_pure_ic_r3_g9_20261209/src/bin/*.rs
/Users/adamburan/.cargo/bin/cargo clippy --manifest-path "$MANIFEST" --all-targets $FLAGS -- -D warnings

# 2. Release test suite (15 tests)
/Users/adamburan/.cargo/bin/cargo test --manifest-path "$MANIFEST" --release $FLAGS

# 3. Deterministic campaign replay & bitwise diff check
/Users/adamburan/.cargo/bin/cargo run --manifest-path "$MANIFEST" --release $FLAGS \
  --bin r3_g9_campaign -- --out "$CARGO_TARGET_DIR/r3_g9_replay.json"
diff -u research/hecdlp_pure_ic_r3_g9_20261209/receipts/r3_genus9_campaign.json \
  "$CARGO_TARGET_DIR/r3_g9_replay.json"

# 4. Zero non-IC static audit & prose lint
grep -rn -iE 'pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b' \
  research/hecdlp_pure_ic_r3_g9_20261209/src/ || true
python3 tools/pcc/pcc.py lint-prose \
  research/hecdlp_pure_ic_r3_g9_20261209/PROTOCOL.md \
  research/hecdlp_pure_ic_r3_g9_20261209/README.md \
  research/hecdlp_pure_ic_r3_g9_20261209/RESULTS.md
```

See [PROTOCOL.md](PROTOCOL.md) for the pre-registered experimental contract and [RESULTS.md](RESULTS.md) for the complete tables backed by [receipts/r3_genus9_campaign.json](receipts/r3_genus9_campaign.json).
