# Genus-9 (`g = 9`) Pure Index Calculus & Next-Gen Point Splitting (Round 2)

Standalone pure-Rust (`edition = "2021"`, empty `[dependencies]`) implementation and IC-vs-IC benchmark suite for Round-2 genus-9 hyperelliptic curve index calculus on strictly ordinary, asymmetric, non-special curves (`Cartier-Manin rank = 9`, `j != 0, 1728`, zero non-IC subroutines).

Builds on KB receipts `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `crypto#7208..#7314`, and lab notes (`crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`).

## Module Layout

- `src/u256.rs` — `U256`, `BigUint` (Garner CRT + GCD), `Mont128`-accelerated `ModR`, deterministic 12-base Miller–Rabin, and deterministic SQUFOF cofactor factorization.
- `src/field.rs` — `Fp`, Tonelli–Shanks `sqrt`, Montgomery `batch_inv`, and cold `OpCounter` (`FPM = fmul + fsqr + 10 * finv`, `jacobian_ops`, `la_fpm`).
- `src/poly.rs` — Univariate `F_p[x]`, Frobenius composition, Pellet discriminant, Yun squarefree decomposition, Lagrange interpolation, and Bernstein `SubproductTree`.
- `src/jacobian.rs` — `HypCurve9`, Mumford/Cantor Jacobian arithmetic, exact `9 x 9` Cartier–Manin rank, and programmatic curve/order/factor-base policy enforcement.
- `src/order.rs` — Purely algebraic Kedlaya Monsky–Washnitzer `p`-adic cohomology `#Jac(C_9)(F_p)` and degree-18 Weil `L`-polynomial certification.
- `src/splitting.rs` — Frozen Round-1 splitting oracles (`B=1`, `Quad-2LP`, `EngeGaudry-B2`) and **R2-L2** `RemainderTreeOracle` batch smoothness + crossover benchmark.
- `src/even_pade.rs` — **R2-L1** `SplitEvenModel9` (`Y^2 = F_{20}(X)`) Half-GCD Padé degree-`<= 9` residual norm splitting + **R2-L3 (Part 1)** Rank-1 Gray-code sliding-window Padé sieve (`0 fmul`/step).
- `src/phi9_octic.rs` — **R2-L3 (Part 2)** First end-to-end non-special `Phi_9 : J(C_9) -> J(D'_9)` Brill–Noether plane-octic (`d(9) = 8`, `Delta alpha = -1/9`) live line-section campaign and coordinate-only coupled DLP solver.
- `src/wiedemann.rs` — **R2-L4** Bounded-degree `D_cap` 2-core graph contraction + Implicit Sparse Wiedemann (`S = M^T W M` + Berlekamp–Massey over `U256`) + Multi-Prime CRT Sparse Wiedemann exact lattice determinants.
- `src/solver.rs` — Coordinate-only `solve(curve, d1, d2, r_opt, config, seed)` unifying all 4 Frozen Round-1 baselines and all 5 Round-2 Pure-IC arms (including `r_opt = None` Order-Free HECDLP).
- `src/bin/r2_g9_campaign.rs` — Full multi-rung IC-vs-IC campaign runner writing `receipts/r2_genus9_campaign.json`.

## Running Tests, Lints, and the Campaign

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g9
CARGO_FLAGS="--jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0"

# 1. Unit, E2E, control, replay, and policy-rejection test suite (16 tests)
/Users/adamburan/.cargo/bin/cargo test --release $CARGO_FLAGS

# 2. Strict lint & formatting gates
/Users/adamburan/.cargo/bin/cargo clippy --all-targets $CARGO_FLAGS -- -D warnings
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

# 3. Full Round-2 Pure-IC campaign -> receipts/r2_genus9_campaign.json
/Users/adamburan/.cargo/bin/cargo run --bin r2_g9_campaign --release $CARGO_FLAGS
```

## Headline Findings Summary

All quantitative measurements in `RESULTS.md` are backed directly by `receipts/r2_genus9_campaign.json` [pcc:unverified]:

- **200/200 live coordinate-only E2E HECDLP solves (`5/5` seeds across `p in {19, 23, 29, 37, 47}`, up to 50-bit `#Jac`, 39-bit `r`)** verified `[d_hat] D_1 == D_2` across all 8 non-starving Pure-IC arms, while `Frozen-R1-B1-IC` starved (`0/25`) against the `1/9! = 1/362,880` splitting wall [pcc:unverified].
- **R2-L1 (`SplitEvenModel9` Padé deg-`<= 9`)** outperforms `Frozen-R1-EngeGaudry-B2-IC` by `1.15x–1.30x` in median total `FPM` and cuts Jacobian group ops by `2.93x–3.74x` across `p in {23, 29, 37, 47}` while guaranteeing `deg(R_Pade) <= 9` and exact `Jac(C_9)` principal-divisor identity with 1 regulator column `D_inf` [pcc:unverified].
- **R2-L2 (`RemainderTreeOracle`)** achieves `1.04x–1.24x` lower `FPM/cand` than `Frozen-R1-EngeGaudry-B2` at `M = 1` across `p in {29, 47, 101}`, while honestly documenting the schoolbook `O(d^2)` subproduct-tree crossover penalty for `M >= 16` (`1,389 -> 11,352 FPM/cand`) [pcc:unverified].
- **R2-L3 (`GrayCodePadeSieve` + `Phi_9` Plane-Octic `d(9) = 8`)** achieves `0 fmul` and `0.68–0.72 fadd` per FB element per Gray-code step, cuts Jacobian group ops to the lowest of all 9 arms (`6,792` vs `100,804` `Frozen-R1-B2` at `p = 47`, `14.84x` reduction), harvests `5` distinct 8-point plane-octic lines (`4/4` pullback equalities) at `p = 401` and `8` distinct lines (`7/7` pullback equalities) at `p = 521`, and solves `5/5` coordinate-only `Phi_9` plane-octic DLP instances at `p = 59` (`r = 23b`) [pcc:unverified].
- **R2-L4 (`BoundedContract D_cap` + `OrderFree CRT Wiedemann`)** reduces Sparse Wiedemann linear-algebra `FPM` by `2.47x–2.95x` (`D_cap = 4` vs `D_cap = 1`, `max_row_weight <= 34 <= 40`) across all 5 primes, and solves `10/10` true Order-Free HECDLP instances (`r_opt = None`, `5/5` at `p = 19` and `5/5` at `p = 23`) with `100%` exact subgroup-order recovery [pcc:unverified].

See [PROTOCOL.md](PROTOCOL.md) for methodology and [RESULTS.md](RESULTS.md) for full tables.
