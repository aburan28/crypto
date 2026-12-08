# Genus-9 (`g = 9`) Divisor Splitting and Hyperelliptic Curve Index Calculus

Standalone pure-Rust (`edition = "2021"`, zero external dependencies) investigation of divisor splitting and index calculus on `Jac(C_9)(F_p)` (`y^2 = f_{19}(x)` and cyclic `y^2 = x^{19} + a`, `p == 1 mod 38`, plus polynomial-cubic `(2^9)`-isogeny curves `y^2 = T(h(x))/W(x)`).

## Prior-Art and Knowledge-Base Receipts

- KB `catalog.sqlite`:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry and Diem factor bases for hyperelliptic and non-hyperelliptic index calculus)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic curve index calculus with endomorphisms / automorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree analysis and polynomial-pencil sieving)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Internal lab references:
  - `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at `MAX_GENUS = 5`)
  - `workspace:docs/notes/higher-genus-20261121/README.md` (no genus-9 benchmark runs; genus-11 over `F_{139}` exhausted its trial budget)
  - `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5 predicts `Phi_9 : J(C_9) -> J(D'_9)` maps onto an irreducible Brill-Noether plane octic `d(9) = ceil(18/3) + 2 = 8`, reducing the 2LP exponent from `16/9` to `5/3`, `Delta alpha = -1/9`)

## Crate Layout

| File | Role |
|:--|:--|
| `src/u256.rs` | Exact `U256`, `ModR` with `Mont128` fast path, `Rng64`, Miller-Rabin + Brent integer factoring |
| `src/field.rs` | Prime field `F_p` with `OpCounter` (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`), Tonelli-Shanks `sqrt`, Montgomery `batch_inv` |
| `src/poly.rs` | Univariate `F_p[x]`, Frobenius `x^p mod u`, modular composition `f(g(x)) mod m`, Pellet discriminant parity, Yun squarefree decomposition, `charpoly_mod` |
| `src/jacobian.rs` | Smoothness-checked `HypCurve9` (`deg f = 19`, `gcd(f, f') = 1`), Mumford `Div9`, Cantor addition/doubling/scalar mul, `zeta_{19}` automorphism |
| `src/order.rs` | Exact `#Jac(C_9)(F_p)` via cyclotomic `Z[zeta_{19}]` Jacobi-sum norm (`p = 1 mod 38`, up to 80 bits) and exact `p`-adic Monsky-Washnitzer (Kedlaya) Weil `L`-polynomial for general `y^2 = f_{19}(x)` |
| `src/splitting.rs` | Lead G9-L1 Frobenius composition chain (`Quad-1LP`, `Quad-2LP`, `EngeGaudryB2`, `EngeGaudryB3`), explicit quadratic irreducibility and canonical `+-V_0` orientation, `S_9` census |
| `src/sieve.rs` | Lead G9-L2 Degree-10 Function-Pencil Sieve `R_t(x) = (f_{19} - (v + t u)^2)/u`, 9-tuple smooth hubs, 10-tuple single-step Cantor reduction, and Collision-Pencil Splitter (`m >= 2 => deg <= 8`) |
| `src/phi9.rs` | Lead G9-L3 smooth `C_9 : y^2 = T(h(x))/W(x)`, canonical trace differentials `Pi_9`, Brill-Noether plane-octic `d(9) = 8` certification, dual `Phi_9_hat(Phi_9(P)) == [2] P` and homomorphism checks |
| `src/wiedemann.rs` | Lead G9-L4 iterative 2-core peeling, connected-component filtering, unmaterialized `S = M^T W M` Berlekamp-Massey Sparse Wiedemann over `U256`, and `2LP-Tree` fill comparator |
| `src/solver.rs` | Coordinate-only `solve(curve, d1, d2, r, config, seed)` across all 4 leads + `Baseline-IC-B1` + `Baseline-Rho` |
| `src/bin/genus9_campaign.rs` | Multi-rung campaign runner emitting `receipts/genus9_campaign.json` |

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g9 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g9 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g9 \
  /Users/adamburan/.cargo/bin/cargo run --release --bin genus9_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Headline Summary

All `108` coordinate-only Jacobian logarithm recoveries in `receipts/genus9_campaign.json` satisfy `[d_hat] d1 == d2` on `Jac(C_9)(F_p)` (`16/16` tests pass, `10/10` negative controls rejected, `5/5` bitwise replays exact, A/A mean FPM ratio `1.0718`) [pcc:unverified]. Full tables and analysis are recorded in `RESULTS.md` and `PROTOCOL.md`.
