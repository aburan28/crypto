# Round-2 Pure Index Calculus & Next-Gen Point Splitting — Genus 5 (`g = 5`)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) research crate for Round-2 Genus-5 (`g = 5`) Pure Index Calculus (`IC-vs-IC`) on strictly ordinary, asymmetric, non-special hyperelliptic curves (`Aut(C_5) = {+-1}`, Cartier–Manin / Hasse–Witt rank `5`, smooth discriminant, non-anomalous, high embedding degree `> 12`, associated cubic `j(h) != 0, 1728`), tracking branch `codex/hecdlp-pure-ic-r2-g5-20261208` and PR `#7419`.

## Prior Art & Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / GTTD / Diem factor bases and double-large-prime index calculus.
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with algebraic structure and endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao residual-degree fall and function-pencil decomposition.
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor bounds.
- Lab lineage: Round-1 Genus 2–9 suite (`isogeny-labs/crypto#7208..#7314`, `workspace#472`, and read-only Round-1 Genus-5 crate `research/hecdlp_point_splitting_g5_20261204/`), plus `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 4 & Theorem 5 predicting `d(5) = 6` plane sextics via `Phi_5`).

## Crate Layout

- `src/field.rs` — Counted `F_p` arithmetic (`FPM = fmul + fsqr + 10 * finv`), Montgomery batch inversion, overflow-safe `u128` arithmetic mod `r`, and zero-dependency `BigUint`/`BigInt` with Wang rational reconstruction.
- `src/poly.rs` — Stack-allocated `Poly` (`POLY_CAP = 28`) and arbitrary-degree `BigPoly` with counted Karatsuba multiplication and Newton-reciprocal `rem_monic`.
- `src/curve.rs` — Counted Cantor arithmetic on `Jac(C_5)(F_p)` and mandatory programmatic curve guards (`assert_ordinary_nonspecial_curve`, `hasse_witt_matrix_g5`, `assert_nonspecial_elliptic_or_cubic`).
- `src/kedlaya.rs` — Pure-algebraic Monsky–Washnitzer `p`-adic cohomology (`192`-bit CIOS Montgomery mod `p^W`, cached Newton reciprocals, allocation-free `11x11` vertical maps) computing exact `L(T)` and `#J(C_5)(F_p) = L(1)` with zero generic group collision routines.
- `src/even_pade.rs` — Lead `R2-L1` balanced split even-degree model `Y^2 = F_{12}(X)` (`infinity_+, infinity_- in C_5(F_p)`), `Y_inf(X)`, Half-GCD / Padé `k in {0, 1, 2}` degree-`<= 5` residuals with regulator column `P_0`, and Lead `R2-L3` binary-reflected Gray-code `0 fmul` step table.
- `src/remtree.rs` — Lead `R2-L2` Bernstein subproduct / remainder-tree batch smoothness oracle `P_B(x) mod T_U` classifying `0LP`, `Deg1-1LP`, `Deg1-2LP`, and `Quad-1LP`.
- `src/linalg.rs` — Lead `R2-L4` bounded-degree `D_cap in {0, 2, 3, 4}` 2-core Markowitz contraction, two-pass `u128` Sparse Wiedemann, and Order-Free Multi-Prime CRT Sparse Wiedemann (`r_opt = None`).
- `src/phi5.rs` — Lead `R2-L3` above-threshold (`p > 720`) strictly ordinary non-special `Phi_5 : J(C_5) -> J(D'_5)` plane-sextic (`d(5) = 6`) Diem `2LP` line-section solver.
- `src/solvers.rs` — Coordinate-only `solve(arm, curve, d1, d2, r_opt, seed)` covering all 3 Frozen Round-1 Pure-IC baselines and all Round-2 Pure-IC leads.
- `src/bin/r2_g5_campaign.rs` — Reproducible 6-suite campaign emitting `receipts/r2_genus5_campaign.json`.

## Reproducing Tests, Lints, and Campaign Receipts

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g5 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --manifest-path research/hecdlp_pure_ic_r2_g5_20261208/Cargo.toml \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g5 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --manifest-path research/hecdlp_pure_ic_r2_g5_20261208/Cargo.toml \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g5 \
  /Users/adamburan/.cargo/bin/cargo run --release --bin r2_g5_campaign --jobs 2 \
  --manifest-path research/hecdlp_pure_ic_r2_g5_20261208/Cargo.toml \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Headline Findings Summary

Across `261/261` live coordinate-only `[d_hat] D_1 == D_2` recoveries (`receipts/r2_genus5_campaign.json`, `176.06s`), `R2-L3-GrayCode-Sieve` is the lowest-FPM arm on all five ordinary ladder primes `p in {73, 131, 257, 509, 733}` (`1.17x..1.95x` below `Frozen-R1-OddPencilSieve-IC` and `4.66x..9.24x` below `Frozen-R1-Cantor-IC`, remaining `1.04x..1.54x` lower even when counting `fadd` at full weight); `R2-L1-EvenPade-Sieve` beats `Frozen-R1-OddPencilSieve-IC` across `p in {131..997}` in both FPM and total field ops while `R2-L1-EvenPade-Split` cuts walk-IC group ops `2.59x..3.80x`; `R2-L3-Phi5-PlaneSextic` overcomes Round 1's `p < 720` line-starvation barrier with `9/9` above-threshold recoveries across `p in {733, 853, 997}` (`48..50`-bit Jacobians), cutting relation FPM `3.47x` below `Frozen-R1-OddPencilSieve-IC` and crossing below `Frozen-R1-Cantor-IC` in total FPM at `p = 997` (`75.64M` vs `78.37M`); `R2-L4` `D_cap = 4` cuts Sparse Wiedemann LA `1.09x..1.13x` across all four primes and `Order-Free CRT` recovers exact `r` and `d_hat` on `6/6` instances (`p in {73, 131, 257}`) with `r_opt = None` [pcc:unverified]. See [RESULTS.md](RESULTS.md) and [PROTOCOL.md](PROTOCOL.md) for full tables and honest negative crossover data on `R2-L2`.
