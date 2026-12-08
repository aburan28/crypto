# Genus-4 Mumford Divisor Splitting and Jacobian Index Calculus (`g = 4`)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) investigation of native Genus-4 (`g = 4`) hyperelliptic Mumford divisor splitting and Jacobian discrete-logarithm computation (`HECDLP`) on `Jac(C_4)(F_p)` (`y^2 = f_9(x)` general monic nonics and `y^2 = x^9 + a` cyclic nonics over `p == 1 mod 18`, tracking PR `#6926`) `[pcc:unverified]`.

## Crate Layout

- `Cargo.toml`: Standalone Cargo workspace (`[dependencies]` empty).
- `src/field.rs`: Counted `F_p` and `u128` `Z/rZ` arithmetic (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`), `SplitMix64` PRNG, Montgomery simultaneous batch inversion, and deterministic radical `cbrt` / Lucas `V_m` helpers.
- `src/poly.rs`: Stack univariate polynomials (`CAP = 24`), `ModU4` Frobenius arithmetic, Pellet-Stickelberger `disc_character`, and baseline Cantor-Zassenhaus root extraction.
- `src/curve.rs`: Mumford divisor representation `Div4` on `Jac(C_4)(F_p)`, Cantor composition/reduction, Lead G4-L3 `W = 32`-lane batched-inversion Cantor addition, and `phi_zeta` cyclic automorphism action.
- `src/order.rs`: Exact `Z[zeta_9]` Jacobi-sum `u128` cardinality `#J(C_4)(F_p) = N_prim * N_sub` for `y^2 = x^9 + a` (`p == 1 mod 18`) and exact `N_1, N_2` + `4x4` Hasse-Witt / Cartier-Manin `L(T) mod p` cardinality certification for general monic nonics.
- `src/split.rs`: Baseline Pellet + Frobenius + CZ splitter, Lead G4-L1a depressed Euler-Ferrari cubic-resolvent Zero-CZ splitter, and Lead G4-L1b `Quad-1LP` (`(1, 1, 2)` cycle type) single-GCD Frobenius + canonical `[q_rem, +-v_q]` prime-divisor orienter.
- `src/fb.rs`: Degree-1 factor-base builder and Lead G4-L4 coordinate-only `Zeta_9` / `Zeta_3` orbit folding.
- `src/linalg.rs`: Unrestricted `Relation` (`<= 9` FB terms + `<= 2` degree-1 or degree-2 LP vertices), Baseline Spanning-Tree GTTD elimination + full Wiedemann, and Lead G4-L3 Implicit 2-Core `[A_FB | B_LP]` unmaterialized operator + single-pass coordinate Wiedemann over `u128` `Z/rZ`.
- `src/sieve.rs`: Lead G4-L2 unrestricted quintic-residual pencil sieve `R_t(x) = (f_9 - (v + t u)^2)/u` (`deg R_t = 5`, `0LP + 1LP + 2LP` Vieta symmetric-sum cofactor extraction, core-aware two-row target descent).
- `src/solvers.rs`: Coordinate-only `solve(curve, d1, d2, r, seed, method)` unified entrypoint with independent right-to-left `[d_hat] d1 == d2` verification `[pcc:unverified]`.
- `src/lib.rs`: Public challenge sampler and `17` unit, end-to-end, negative-control, A/A, and deterministic replay `#[test]` cases.
- `src/main.rs`: Multi-rung campaign runner generating `receipts/genus4_campaign.json`.
- `PROTOCOL.md` & `RESULTS.md`: Frozen protocol, prior-art citations, and complete empirical results.

## Prior Art and Knowledge-Base Citations

- KB `catalog.sqlite`:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry / Diem `2LP` factor bases `|FB| = Theta(p^{3/4})`, `O~(p^{3/2})` complexity at `g = 4`)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (Hyperelliptic index calculus with endomorphisms and cyclic automorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao residual-function pencils and degree fall)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding floor)
  - `source:2d3669196affd19d5c651097061df1a6` (Genus-3 and Genus-4 algebraic isogeny correspondences)
- Repository / Workspace Notes:
  - `crypto:src/cryptanalysis/genus_ladder.rs` (Pellet `chi(disc u) = +1` prefilter passes `(1,3)` and `(2,2)` at `g = 4`, leaving `11/12 = 91.7%` false positives)
  - `crypto:src/cryptanalysis/genus_ladder_sieve.rs` (Line 53 `REL_FB = 5` cap blocked `2LP` sieving at `g = 4` because `2g - 1 = 7 > 5`)
  - `workspace:docs/notes/hyperelliptic-ic-20261122/README.md` (`3LP` SGE fill barrier at `g = 4` and open low-fill `2LP` kernel problem)
  - `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/REPORT.md` (`Phi_4` quintic curve transfer; this crate targets general and cyclic native `Jac(C_4)` HECDLP)

## Reproducible Commands

Run all commands using `CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g4`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g4 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_point_splitting_g4_20261204/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g4 \
  /Users/adamburan/.cargo/bin/cargo clippy \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_point_splitting_g4_20261204/Cargo.toml \
  --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g4 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path /Volumes/SSD990/hecdlp-g4/research/hecdlp_point_splitting_g4_20261204/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Headline Summary

Across `50` coordinate-only challenge instances (`5` cyclic primes `{109, 199, 397, 739, 1459}` and `5` general nonic primes `{83, 127, 251, 509, 1021}`, `5` seeds per rung, `receipts/genus4_campaign.json`), every index-calculus lead solved `100%` of instances with `[d_hat] D_1 == D_2` independently certified: Lead G4-L1a (`split_ferrari_zero_cz`) delivers a `3.67x-4.52x` native divisor-splitting speedup over Pellet + Frobenius + CZ; Lead G4-L2 (`G4-L2-Sieve-2LP`, lifting `REL_FB = 5`) achieves `1,350,690 FPM` at `p = 1021` (`7.65x` faster than `Baseline-IC-Full`, `10.07x` faster than `Baseline-IC-2LP-Tree`, and `12.91x` faster than analytic negation Pollard rho) and `524,915 FPM` at `p = 509` (`97.36x` below analytic negation rho on a 35-bit subgroup); Lead G4-L3 (`G4-L3-BatchWied-2Core`) cuts field inversions `6.20x` (`255,523 -> 41,218`) and reduces core row weight from `10.51` to `5.42` (`1.33x` faster than `Baseline-IC-2LP-Tree` at `p = 1459`); and Lead G4-L4 (`G4-L4-Zeta9-Fold` and `G4-L4-Zeta9-Sieve`) shrinks the factor base `9x`, reaching `2,566,569 FPM` (`5.17x` faster than `18x` automorphism-folded `Baseline-Rho-Auto18`) and `491,805 FPM` (`26.97x` faster than empirical `Baseline-Rho-Auto18` and `31.29x` faster than `Baseline-IC-Full`) at `p = 1459` `[pcc:unverified]`.
