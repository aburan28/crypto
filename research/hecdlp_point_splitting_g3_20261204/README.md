# Genus-3 Hyperelliptic Divisor Splitting & Index Calculus (`g = 3`)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) benchmark and algorithmic evaluation crate for divisor splitting and Jacobian discrete logarithms in `Jac(C_3)(F_p)` for smooth monic septics `C_3: y^2 = f_7(x)` and cyclic septics `C_{3,a}: y^2 = x^7 + a` (`p = 1 mod 14`).

## Layout

- `Cargo.toml` — standalone crate manifest (zero external crates).
- `src/field.rs` — exact `OpCount` (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`), SplitMix64 PRNG, `QuadTable`, Montgomery batch inversion, and `u128` scalar arithmetic modulo prime `r`.
- `src/curve.rs` — `Genus3Curve`, reduced `MumfordDiv3`, standard Cantor arithmetic, Lead `G3-L2` unrolled single-inversion projective degree-3 addition with `W`-lane Montgomery batching, exact `Z[zeta_7]` Jacobi-sum group orders in `u128`, and exact Cartier-Manin / Hasse-Witt `L`-polynomial order certification.
- `src/splitting.rs` — `Baseline-IC` Pellet + schoolbook `x^p mod u` + randomized Cantor-Zassenhaus, Lead `G3-L1` unrolled register degree-3 Frobenius + deterministic Vieta completion, Lead `G3-L1a` Zero-CZ depressed-cubic Lucas/AMM 3-Sylow deterministic splitter (eliminating the `2:1` `(3)`-cycle false-positive rate with zero CZ loops for all `p > 3`), and Lead `G3-L1b` `Quad-1LP` `(1,2)` canonical irreducible-quadratic divisor splitting.
- `src/linalg.rs` — Lead `G3-L4` linear-algebra comparison modulo `r` (`u128`): `SpanningTreeGttd` (`2LP-Tree`), `ShortestCycleBfs` (2-core peel + online gain-graph shortest-cycle BFS + frustrated odd-gain pinning), and `Implicit2Core` (joint FB+LP 2-core peel + unmaterialized `[A_FB | B_LP | c_t]` coordinate Wiedemann).
- `src/solvers.rs` — coordinate-only `solve(curve, d1, d2, r, seed, method)` entrypoint implementing `Baseline-IC` (`Full` and `2LP-Tree`), Leads `G3-L1`, `G3-L2`, `G3-L3` (Nagao quartic-residual pencil sieve `R_t(x) = (f_7 - (v + t u)^2)/u` + two-row individual-logarithm descent), `G3-L4`, and `Baseline-Rho`.
- `src/lib.rs` — library API, OLS log-log slope helper, and `14` unit, end-to-end, A/A, negative-control, and deterministic-replay tests.
- `src/bin/genus3_campaign.rs` — campaign driver that generates `receipts/genus3_campaign.json`.
- `PROTOCOL.md`, `RESULTS.md`, `receipts/genus3_campaign.json`.

## Headline Summary

Across `5` general monic septic primes `p in {127, 257, 521, 1031, 2053}` (`6` seeds per rung, `100%` coordinate-only `[d_hat] d1 == d2` check pass rate) at `p = 2053` (`mean log2 r = 29.13`), Lead `G3-L3` (`Nagao Quartic-Residual Pencil Sieve`, `c_base = 0.8`) reaches `630,923.7` mean `FPM`, which is `9.82x` lower than `Baseline-IC-2LP-Tree` (`6,193,589.8 FPM`) and `34.58x` below `Baseline-Rho` (`21,818,041.8 FPM`) [pcc:unverified]. On the cyclic Jacobi-sum ladder `y^2 = x^7 + a` (`p in {127, 281, 547, 1009, 2017}`, `p = 1 mod 14`), `G3-L3` reaches `915,988 FPM` vs `48,846,918 FPM` for `Baseline-Rho` at `p = 2017` (`53.33x` below Rho) [pcc:unverified]. Full tables, scaling slopes, and controls are in `RESULTS.md` and `receipts/genus3_campaign.json`.

## Reproduce

```bash
cd research/hecdlp_point_splitting_g3_20261204
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g3 /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g3 /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/rustfmt --check src/*.rs src/bin/*.rs
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g3 /Users/adamburan/.cargo/bin/cargo run --release --bin genus3_campaign --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Sources Checked & KB Receipts

- KB `catalog.sqlite`:
  - `source:2d3669196affd19d5c651097061df1a6` (Isogenies and DLP in Genus 3)
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (HEC index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall degree)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
- Lab notes and prior implementations:
  - `crypto:src/cryptanalysis/genus_ladder.rs`
  - `crypto:src/cryptanalysis/genus_ladder_sieve.rs`
  - `workspace:docs/notes/hyperelliptic-ic-20261122/README.md` (genus-3 3LP SGE negative result `beta = +0.300` and open lead (c) on GTTD `q^{0.27}` spanning-tree fill bias)
  - `workspace:docs/ic-thesaurus/transfers-covers.md` (open item L03 on `c_base` tuning and genus-3 positive control)
