# Round-2 Pure Index Calculus & Next-Gen Point Splitting at Genus 3 (`g = 3`)

Standalone 100% pure-Rust (`edition = "2021"`, zero external crates) research crate for Round-2 Pure Index Calculus at Genus 3 on strictly general ordinary non-special curves (`Aut(C) = {+-1}`, Cartier–Manin $p$-rank 3), live draft PR **`isogeny-labs/crypto#7417`**.

Zero Pollard $\rho$, BSGS, kangaroo, Pohlig–Hellman, or MITM routines exist anywhere in this crate; all benchmarks compare Round-2 Pure-IC leads strictly against Frozen Round-1 Pure-IC baselines (`research/hecdlp_point_splitting_g3_20261204/`, PR `#6925`).

## Crate Layout

- `src/field.rs`: Exact op-counted $\mathbb{F}_p$ arithmetic (`OpCount`, `Fp`, `QuadTable`, Montgomery `batch_inv`), Karatsuba/Newton polynomial multiplication & monic remainder (`vpoly_mul`, `vpoly_rem_monic`), `u128` mod-$r$ arithmetic, deterministic Miller–Rabin `is_prime_u128`, and arbitrary-precision `BigUint` + `CrtAccumulator` with Wang rational reconstruction.
- `src/curve.rs`: Programmatic curve-eligibility guards (`validate_elliptic_non_special`, `Genus3Curve::new_general_ordinary`, `validate_subgroup_order`), pure-algebraic Cartier–Manin / Hasse–Witt $L$-polynomial order certification, Cantor & unrolled $W$-lane batched Mumford addition, and **Lead R2-L1** `SplitEvenModel` ($Y^2 = F_8(X)$, precomputed $Y_\infty(X)$, birational odd-to-even maps, and Half-GCD / Padé degree-3 residual norm `pade_deg3_residual`).
- `src/splitting.rs`: Frozen Round-1 splitters (`split_divisor_baseline_cz`, `ZeroCzCubicCtx`) plus **Lead R2-L2** `RemainderTreeOracle` (Bernstein subproduct polynomial $P_{\mathcal{B}}(x)$ and top-down binary remainder-tree batch classifier for `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP`).
- `src/linalg.rs`: `SpanningTreeGttd`, `Implicit2Core`, **Lead R2-L4a** `build_rows_bounded_2core` ($D_{\mathrm{cap}} \in \{2, 3, 4\}$ unit-pivot LP contraction with fill guard), coordinate sparse Wiedemann mod $r$, and **Lead R2-L4b** `recover_order_from_integer_lattice` (order-free multi-prime 60-bit CRT bilinear Wiedemann with $L < n$ singularity certification + Wang rational reconstruction).
- `src/plane_quartic.rs`: **Lead R2-L3b** `PlaneQuartic` general smooth asymmetric non-hyperelliptic genus-3 quartics and `run_diem_plane_quartic_2lp` ($O(|\mathcal{B}|\log p)$ univariate FB setup, batched secant-line splitting with exact collinearity checks, and `SpanningTreeGttd` Wiedemann LA).
- `src/solvers.rs`: Unified coordinate-only `solve(curve, d1, d2, r_or_none, seed, method)` implementing all Frozen Round-1 baselines and Round-2 leads including **Lead R2-L3a** Rank-1 Gray-code sliding-window partial-fraction sieve.
- `src/lib.rs`: Module exports, `ols_log2_slope`, and 15 unit/integration tests covering curve rejections, Split-Even Padé exact Jacobian divisor identities, Remainder-Tree equivalence, all solvers, order-free CRT (`r_or_none = None`), negative controls, A/A control, and bitwise deterministic replay.
- `src/bin/r2_g3_campaign.rs`: Deterministic campaign binary emitting `receipts/r2_genus3_campaign.json` in ~4.1s.

## Reproduction Commands

```bash
# Unit & integration tests (15 tests, release mode)
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g3 /Users/adamburan/.cargo/bin/cargo test --release \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r2_g3_20261208/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

# Regenerate receipts/r2_genus3_campaign.json (~4.1s)
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g3 /Users/adamburan/.cargo/bin/cargo run --release \
  --bin r2_g3_campaign \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r2_g3_20261208/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

# Clippy + rustfmt + Pure-IC audit
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g3 /Users/adamburan/.cargo/bin/cargo clippy --all-targets \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r2_g3_20261208/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check \
  /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r2_g3_20261208/src/*.rs \
  /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r2_g3_20261208/src/bin/*.rs
```

## Key Findings (Summary)

See [RESULTS.md](RESULTS.md) and [receipts/r2_genus3_campaign.json](receipts/r2_genus3_campaign.json) for full tables. Highlights [pcc:unverified]:
- **R2-L3a (Gray-Code Sliding-Window Sieve)**: Cuts sieve relation-collection FPM by **`2.80x`** at `p = 2053` (`60,058` vs `167,885` FPM) over `Frozen-R1-OddPencilSieve`, achieving **`612,855`** total FPM with `SpanningTreeGttd` (**`10.26x`** lower than `Frozen-R1-Cantor-2LP`, and `1.19x` lower than `Frozen-R1-OddPencilSieve` under addition-weighted FPM).
- **R2-L3b (Non-Hyperelliptic Smooth Plane-Quartic Diem `2LP`)**: Exhibits empirical scaling $\beta_{\mathrm{tot}} = 0.7798$ ($R^2 = 0.9957$, $\beta_{\mathrm{rel}} = 0.7944$) and **crosses below hyperelliptic genus-3 index calculus between `p = 1031` and `p = 2053`** (`612,633` FPM vs `697,174` for `R2-L3-GrayCodeSieve` and `630,572` for `Frozen-R1-OddPencilSieve`).
- **R2-L4a (Bounded-Degree `D_cap` 2-Core Contraction)**: `Bounded2Core-D4` compresses `Implicit2Core` Krylov dimension by **`58.0%`** (`261.75` vs `623.75` columns at `p = 2053`), cuts LA FPM by **`3.20x`** (`525,077` vs `1,677,581`), and lowers `matrix_nnz` by `18.4%` (`4,012` vs `4,917`) and row weight by `1.83x` (`12.47` vs `22.80`) relative to `SpanningTreeGttd`.
- **R2-L4b (Order-Free Multi-Prime CRT HECDLP)**: Recovers exact subgroup order $r = \operatorname{ord}(D_1)$ and `[d_hat] D_1 == D_2` with `12/12` (`100%`) success across `p in {127, 257, 521}` using `r_or_none = None` (`6.0..8.0` 60-bit CRT primes, `2.79x..3.87x` overhead vs known-order `R2-L3-GrayCodeSieve`).
- **R2-L1 (Split-Even Padé Sieve & Norm)** and **R2-L2 (Bernstein Remainder-Tree Batch Oracle)**: Both pass `20/20` E2E solves with exact algebraic invariants; `R2-L1-SplitEvenPadeSieve` achieves the lowest `matrix_nnz` (`3,487`) and lowest total scaling slope (`0.6892`) of all hyperelliptic sieve arms (`994,052` FPM at `p = 2053`), while `R2-L2` documents an honest negative crossover at `p <= 2053` (`698..860 FPM/cand` at `p = 1031` vs `26.9 FPM/cand` for Zero-CZ).

## References

- KB receipts: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Repo prior art: `research/hecdlp_point_splitting_g3_20261204/` (PR `#6925`, merged via `crypto#7208..#7314`), `workspace:docs/notes/hyperelliptic-ic-20261122/README.md`, `workspace:docs/ic-thesaurus/transfers-covers.md`.
