# Genus-5 (`g = 5`) Point Splitting and Hyperelliptic Curve Index Calculus (`hecdlp_point_splitting_g5_20261204`)

**Branch:** `codex/hecdlp-point-splitting-g5-20261204` (`PR #6927`)  
**Implementation:** 100% pure Rust (`edition = "2021"`, empty `[dependencies]`, zero Python/Sage/C/shell solvers)  
**Standing:** `[pcc:unverified]`

## Overview

This standalone crate implements genus-5 (`g = 5`) imaginary hyperelliptic Jacobian arithmetic `Jac(C_5)(F_p)` (`y^2 = f_{11}(x)` general monic degree-11 curves and `y^2 = x^{11} + a` Jacobi-sum certified curves over `p == 1 mod 22` with exact `u128` prime subgroup orders `r | #J(C_5)(F_p)`), exact field-operation accounting (`FPM = fmul + fsqr + 10 * finv`), coordinate-only HECDLP solvers (`solve(arm, curve, d1, d2, r, seed)` checking `[d_hat] d1 == d2` with zero access to the planted scalar witness `d`), and head-to-head multi-rung benchmarks across four genus-5 leads and matched Cantor/Pellet and Pollard-rho baselines [pcc:unverified].

## Prior Art and Knowledge-Base Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / GTTD / Diem factor bases and double-large-prime index calculus.
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with endomorphisms (`zeta_{11}` automorphism folding).
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao residual-degree fall and function-pencil decomposition.
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor bounds.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs` (`MAX_GENUS = 5`, `1/120` splitting density, Pellet `98.33%` false-positive rate), `crypto:src/cryptanalysis/genus_ladder_sieve.rs` (`REL_FB = 5` prevented genus-5 execution), `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorem 5: `Phi_5 : J(C_5) -> J(D'_5)` plane sextic `d(5) = 6`, exponent `3/2 = 1.50` vs GTTD `8/5 = 1.60`), and `workspace:docs/notes/higher-genus-20261121/README.md`.

## Module Layout

| File | Responsibility |
|:--|:--|
| `src/field.rs` | `OpCounter` (`fmul`, `fsqr`, `fadd`, `finv`, `FPM`), counted `F_p` and Montgomery batch inversion, wide `u128` `Z/rZ` modular arithmetic, SplitMix64 PRNG, Miller-Rabin & Brent `u128` factorization for instance certification. |
| `src/poly.rs` | Stack-allocated `Poly` (`POLY_CAP = 28`), symmetric squaring, `xgcd`, batched Newton interpolation, `ModU` residue ring, 2-mul degree-4 Frobenius composition `h_1(h_1(x)) mod q_rem`, Pellet `disc_character`, Cantor-Zassenhaus, and deterministic trace-subalgebra `(1, 2, 2)` quartic splitting. |
| `src/curve.rs` | `Div5` Mumford representation, `HyperCurve5` Cantor addition/doubling, Lead G5-L3 single-step degree-6 reduction `(f_{11} - V_6^2)/U_6`, and `zeta_{11}` automorphism homomorphism. |
| `src/jacobi.rs` | Exact `Z[zeta_{11}]` (`i128`) Jacobi-sum `#J(C_5)(F_p)` calculator for `y^2 = x^{11} + a`, `(N_1, N_2[, N_3])` + Hasse-Weil order certification for general `f_{11}(x)`, and 32-divisor group-order certification. |
| `src/splitting.rs` | `Baseline-IC` Pellet + `x^p mod u` + CZ splitter, **Lead G5-L1** Frobenius single-GCD gate + `Quad-1LP` / `Quad-2LP` canonicalized irreducible-quadratic LP splitter, and splitting-yield census. |
| `src/linalg.rs` | `RelRow`, `LpUnionFind`, GTTD BFS spanning-tree path-materialized cycle builder, **Lead G5-L4** Implicit Unmaterialized 2-Core builder (`[A_base | B_LP_2core]`), and two-pass Sparse Wiedemann over `Z/rZ` (`u128`). |
| `src/solvers.rs` | Coordinate-only `solve(...)` implementations for `Baseline-Rho`, `Baseline-IC-0LP`, `Baseline-IC-Deg1-2LP`, `Lead-G5-L1-Quad1LP`, `Lead-G5-L1-Quad2LP`, `Lead-G5-L2-PencilSieve`, `Lead-G5-L3-Tuple6`, and `Lead-G5-L4-Implicit2Core`. |
| `src/phi5.rs` | **Lead G5-L4** Polynomial-Cubic `(2^5)`-isogeny `Phi_5 : J(C_5) -> J(D'_5)` plane-sextic `d(5) = 6` model, Vandermonde rank/nullity certificates (`rank_5 = 21`, `rank_6 = 27`), homomorphic divisor pushforward, and Diem point-pencil line-sieve coordinate-only HECDLP solver. |
| `src/lib.rs` | Library root and 16 `#[test]` unit, end-to-end, control, negative, `Phi_5`, and bitwise replay tests. |
| `src/main.rs` | Multi-rung benchmark campaign binary emitting `receipts/genus5_campaign.json`. |

## Headline Findings (`receipts/genus5_campaign.json`)

All figures below come directly from `receipts/genus5_campaign.json` (`356` coordinate-only `[d_hat] d1 == d2` recoveries, `20/20` negative controls rejected, `5/5` bitwise replays exact, `16/16` tests green) [pcc:unverified]:

1. **Lead G5-L1 (Single-GCD + `Quad-1LP` / `Quad-2LP`):** In the `N = 11,983` divisor census at `p = 617`, Pellet passed `97.970%` false positives (`5,887 / 6,009`), whereas `G5-L1-Quad2LP` increased split yield `22.549x` (`2,751` vs `122`, cutting cost per split `10.61x` from `20,200.14` to `1,903.85 FPM/split`); at `p = 199` yield rose `44.660x` (`2,367` vs `53`, `20.62x` lower FPM/split) [pcc:unverified]. End-to-end `Quad-2LP` reduced median FPM up to `1.95x` vs `Baseline-IC-0LP` (`7,676,218 -> 3,939,589 FPM` at general `p = 73`, `6,405,036 -> 3,677,920 FPM` at Jacobi `p = 67`) before the `V_quad ~ p^2 / 4` quadratic-LP birthday threshold surfaced at `p = 617` [pcc:unverified].
2. **Lead G5-L2 (Genus-5 Sextic-Residual Pencil Sieve `R_t(x)`):** Lifting the `REL_FB = 5` ceiling yielded the lowest cost on every single rung (`0` relation-phase group ops, `152..231` total group ops), reaching `2,415,190` median FPM at Jacobi `p = 617` (`r = 8,744,945,364,299`, 43 bits: `14.22x` below `Baseline-IC-0LP` `34,338,761`, `24.84x` below `Baseline-IC-Deg1-2LP` `59,998,008`, and `325.15x` below calibrated `22x`-folded `Baseline-Rho` `785,287,909`) and `2,287,793` median FPM at general `p = 509` (`16.39x` below `Baseline-IC-0LP` `37,498,648`) [pcc:unverified]. On live prime-order Jacobians, `Lead-G5-L2-PencilSieve` outperformed live `22x`-folded `Baseline-Rho` by `67.36x` at Jacobi `p = 89` (`482,582` vs `32,507,082 FPM`) and live `2x`-negation `Baseline-Rho` by `26.99x` at general `p = 73` (`2,257,538` vs `60,921,333 FPM`) [pcc:unverified].
3. **Lead G5-L3 (Factor-Base 6-Tuple Single-Step Cantor Reduction):** Bypassing degree-5+5 Cantor walk additions cut Jacobian group ops by `> 200x` (`41,047 -> 196` at `p = 617`; `45,892 -> 165` at `p = 509`) and lowered median E2E FPM `2.78x` vs `Baseline-IC-0LP` at Jacobi `p = 617` (`34,338,761 -> 12,352,799 FPM`) and `2.51x` at general `p = 509` (`37,498,648 -> 14,928,041 FPM`) [pcc:unverified].
4. **Lead G5-L4 (Implicit 2-Core Wiedemann + `Phi_5` Plane-Sextic `d(5) = 6`):** On identical `Deg1-2LP` relation streams across all 9 rungs, `Implicit-2Core` strictly lowered core `nnz` fill (`2,171 -> 1,856` at `p = 617`, `1,671 -> 1,426` at `p = 509`) while recovering identical `u128` witnesses [pcc:unverified]. For `Phi_5 : J(C_5) -> J(D'_5)`, exact plane degree `d(5) = 6` (`quintic_rank = 21`, `sextic_rank = 27`, `56/56` smooth points vanishing on `G_6`) was certified across `p in {131, 199, 257, 331}`, with `3/3` coordinate-only plane-sextic Diem HECDLP recoveries completed at `p = 131` (`45,529,258` median FPM) [pcc:unverified].

## Reproducing Locally

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g5 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g5 \
  /Users/adamburan/.cargo/bin/cargo run --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g5 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs
```

See [PROTOCOL.md](PROTOCOL.md) for methodology and [RESULTS.md](RESULTS.md) for complete multi-rung tables and scaling analysis.
