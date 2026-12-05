# Genus-7 (`g = 7`) Point Splitting & Hyperelliptic Curve Index Calculus (`HECDLP`)

Standalone pure-Rust (`edition = "2021"`, zero external dependencies) investigation of genus-7 hyperelliptic curve divisor splitting and Jacobian index calculus over prime fields `F_p`, tracking PR `#6929` [pcc:unverified].

## Prior Art & Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / Diem factor bases and double-large-prime index calculus.
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with curve automorphisms / endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao fall-degree / function-pencil sieving.
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at `g = 5`; random degree-1 splitting collapses to `1 / 7! = 1 / 5040 = 0.01984%` at `g = 7`), `workspace:docs/notes/higher-genus-20261121/README.md` (ran `g = 7` only at `p = 73` with dense `B = 2` of `2,836` places and dense elimination), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (`Phi_7` plane septic `d(7) = 7`) [pcc:unverified].

## Crate Layout

- `src/field.rs` — `F_p` arithmetic, Montgomery batch inversion (`1 finv + 3(n-1) fmul`), `u128` / `U256` exact arithmetic, `SplitMix64` PRNG, and `OpCounter` (`FPM = fmul + fsqr + 10 * finv`).
- `src/poly.rs` — Stack-allocated `Poly` (`CAP = 32`), inversion-free Pellet-Stickelberger discriminant parity, `x^p mod u`, and Brent-Kung modular polynomial composition.
- `src/curve.rs` — General monic degree-15 curves `y^2 = f_{15}(x)` and Kummer curves `y^2 = x^{15} + a` (`p == 1 mod 30`), complete Cantor arithmetic on `Jac(C_7)(F_p)`, exact `Z[zeta_15]` Jacobi-sum `#J(C_7)(F_p)` counter, and Newton-Girard small-`p` Zeta counter.
- `src/splitting.rs` — `FB_1`, `Zeta_15` orbit folding (linear and quadratic), dense `B = 2` place index, `Quad-1LP` / `Quad-2LP` Frobenius classifiers, and deterministic zero-exponentiation Frobenius trace/norm quadratic splitting.
- `src/linalg.rs` — 2-core gain-graph pruning, spanning-tree LP elimination, Implicit 2-Core unmaterialized Sparse Wiedemann over `Z/rZ`, and dense modulo-`r` Gaussian elimination.
- `src/solvers.rs` — Strict coordinate-only `solve(method, curve, d1, d2, r, seed)` covering all 4 baselines and all 4 genus-7 leads, with mandatory `[d_hat] d1 == d2` verification.
- `src/lib.rs` — 14 unit, algebraic, end-to-end, A/A, negative-control, and deterministic replay tests.
- `src/main.rs` — Reproducible 5-prime Kummer + 2-prime general dense campaign runner emitting `receipts/genus7_campaign.json`.
- `PROTOCOL.md`, `RESULTS.md`, `receipts/genus7_campaign.json`.

## Reproducing All Checks

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g7 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g7 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g7 \
  /Users/adamburan/.cargo/bin/cargo run --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out /tmp/verify_g7_campaign.json
```
