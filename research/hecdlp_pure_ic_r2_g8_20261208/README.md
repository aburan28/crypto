# Round-2 Pure Index-Calculus Genus-8 Divisor Splitting & HECDLP (`hecdlp_pure_ic_r2_g8_20261208`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) research crate implementing and benchmarking four next-generation **pure index-calculus** divisor-splitting and discrete-logarithm architectures for **Genus 8 (`g = 8`)** strictly on **general ordinary non-special curves** — both asymmetric hyperelliptic curves `C_8: y^2 = f_{17}(x)` (`Aut(C_8) = {+/- 1}`, Cartier-Manin rank `8`) and Brill-Noether nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `delta = 13` ordinary double points, geometric genus `g = C(7, 2) - 13 = 8`).

## Scope, Rules & Prior Art

- **Strictly General Ordinary Non-Special Curves**: Every hyperelliptic curve asserts `Delta(f) != 0`, `>= 4` non-zero interior coefficients, `Aut(C_8) = {+/- 1}` (excluding `y^2 = x^{17} + a`, `y^2 = x^{17} + a x`, and cyclic/CM folding), full ordinary Cartier-Manin rank `8`, non-anomalousness (`#J != p^8`, `r != p`), embedding degree `> 12`, and `|FB| < 0.5 * sqrt(r)`. Programmatic elliptic/cubic guards (`validate_non_special_elliptic_j`) reject singular, `j = 0`, and `j = 1728` curves.
- **Strictly Pure Index Calculus**: Zero generic collision-walk, random-walk, or subgroup-splitting code anywhere in `src/` (not even for order certification or integer factorization). Exact `#J(C_8)(F_p)` is certified purely algebraically via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`) and factored via trial division + Shanks's SQUFOF (`src/bigint.rs`); exact prime subgroups on `J(D'_8)(F_p)` are certified purely via canonical-quintic relation-lattice Multi-Prime CRT Sparse Wiedemann (`src/phi8_octic.rs`).
- **Prior Art & KB Receipts**:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry, Diem, and Enge-Gaudry hyperelliptic factor bases)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
  - Round-1 genus-2..9 Pure-IC baselines (`isogeny-labs/crypto#7208` through `isogeny-labs/crypto#7314`, including Round-1 genus-8 `PR #6930` at `research/hecdlp_point_splitting_g8_20261204/`) and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (`Phi_8` plane octic `d(8) = 8`, `Delta alpha = -1/12`).

## Crate Layout

- `src/bigint.rs`: Deterministic PRNG, 256-bit unsigned modular arithmetic (`U256`), Miller-Rabin primality, trial-division + Shanks SQUFOF + Williams `p + 1` integer factorization, arbitrary-precision `BigNat`/`BigInt`, incremental CRT, and Wang rational reconstruction.
- `src/field.rs`: Exact counted `F_p` arithmetic (`FPM = fmul + fsqr + 10 * finv`), Montgomery batch inversion, fixed-capacity `Poly`, and dynamic Karatsuba/Newton `DPoly`.
- `src/curve.rs`: General ordinary `Curve8`, Cartier-Manin rank-8 certification, `validate_non_special_elliptic_j`, `validate_subgroup`, Mumford `Div8` Cantor arithmetic, and independent right-to-left verification `mul_u256_rtl`.
- `src/order.rs`: Pure algebraic Kedlaya `p`-adic Monsky-Washnitzer cohomology (`p >= 19`) with `u64` fast-path precision certification up to 50-bit `#J(C_8)(F_p)`.
- `src/splitting.rs`: Degree-1 factor base `FactorBase1`, canonical irreducible quadratic places `QuadPlace`, Frobenius modular-composition `Quad-2LP`, and frozen Round-1 baselines (`OddPencilSieve`, `collision_pencil_split_target`).
- `src/pade_even.rs` (**Lead R2-L1**): Birational split even-degree model `Y^2 = F_{18}(X)`, truncated infinity series `Y_inf(X)`, Half-GCD/Padé degree-`<= 8` residual splitting, and dedicated regulator column `D_inf = [infty_+] - [W_0]`.
- `src/bernstein_tree.rs` (**Lead R2-L2**): Factor-base product polynomial `P_B(x)` and binary subproduct/remainder tree `T_U` batch smoothness oracle with cold setup accounting.
- `src/gray_sieve.rs` (**Lead R2-L3A**): Rank-1 binary reflected Gray-code sliding-window sieve (`0 fmul`/`0 finv` per step, `< 1 fmul` amortized per FB update, exact zero-root parity/degree cofactor cutoff) + combined Padé/collision target descent.
- `src/phi8_octic.rs` (**Lead R2-L3B**): Brill-Noether nodal plane-octic `D'_8 subset P^2` (`13` certified ordinary nodes, `0` extra singularities over `F_p_bar`, `g = 8`), exact Khuri-Makdisi Jacobian arithmetic on `J(D'_8)(F_p)`, Diem `2LP` line-section census, canonical adjoint quintic (`deg 14`) index calculus, and live coordinate-only `J(D'_8)` DLP solving (including Order-Free CRT).
- `src/linalg.rs` (**Lead R2-L4**): Projective row deduplication, 2-core peeling, bounded-degree `D_cap` Markowitz LP pivot contraction + back-substitution, `U256` Sparse Wiedemann, and Order-Free Multi-Prime CRT Sparse Wiedemann + Wang rational reconstruction.
- `src/solvers.rs`: Coordinate-only `solve_jacobian_logarithm(curve, d1, d2, r_opt, method, seed)` covering all 8 hyperelliptic arms.
- `src/bin/r2_g8_campaign.rs`: Deterministic 6-track campaign runner emitting `receipts/r2_genus8_campaign.json` (supports `--out <path>` for bitwise replay verification).
- `PROTOCOL.md`, `RESULTS.md`, and `receipts/r2_genus8_campaign.json`.

## Reproducibility Commands

Run inside `research/hecdlp_pure_ic_r2_g8_20261208/`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g8 /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g8 /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g8 /Users/adamburan/.cargo/bin/cargo run --release --bin r2_g8_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Summary of Verified Results

Full campaign receipts live in `receipts/r2_genus8_campaign.json` (`54,198` bytes) and are analyzed in `RESULTS.md`. Across all six tracks (`221/221` live coordinate-only verified discrete-logarithm recoveries on general ordinary curves up to 50-bit `#J(C_8)` / 45-bit `r` and 47-bit `r` on `J(D'_8)`), `R2-L4-Dcap3-Contracted` (pairing the `< 1 fmul/FB` `R2-L3` Gray-code sieve with `D_cap = 3` contraction) achieves up to `4.12x` lower total cold `FPM` than the frozen Round-1 champion `Frozen-R1-CollisionTarget-IC` (`4,248,339` vs `17,494,603` at `p = 43`; `15,332,515` vs `59,604,724` = `3.89x` at `p = 71`), `R2-L4-OrderFree-CRT-Dcap2` solves `18/18` hyperelliptic runs + `1/1` `J(D'_8)` run with `r_opt = None`, and `R2-L3-Phi8-PlaneOctic` certifies five genus-8 nodal plane octics (`p in {101, 127, 251, 509, 1009}`) and completes `6/6` live coordinate-only `J(D'_8)` DLP solves (`p in {101, 127}`) [pcc:unverified].
