# Round-2 Pure Index Calculus and Point Splitting on General Ordinary Genus-6 Curves (`g = 6`, PR `#7420`)

Standalone, zero-dependency, 100% pure-Rust (`edition = "2021"`) crate implementing and benchmarking **four Round-2 pure index-calculus (IC) point-splitting and linear-algebra leads** strictly head-to-head against **three frozen Round-1 pure-IC baselines** on **general asymmetric ordinary non-special genus-6 hyperelliptic Jacobians `Jac(C_6)`** over prime fields `F_p`.

## Scope and Compliance Constraints

1. **Strictly General Ordinary Non-Special Curves Only**: Every benchmark curve `C_6 : y^2 = f_{13}(x)` is a general asymmetric non-isotrivial genus-6 curve (`Aut(C_6) = {+-1}`, multiple nonzero even- and odd-index interior coefficients after depression — excluding `y^2 = x^{13} + a`, `y^2 = x^{13} + a x`, and all `zeta_{13}` / CM automorphism curves). Before every solve, `assert_ordinary_general_g6` checks `deg(f) == 13`, `gcd(f, f') == 1`, non-isotriviality, ordinary Cartier-Manin `p`-rank `6` (`det(M_CM) != 0 mod p`), non-anomalous order (`#J != p^6`, `r != p`), and embedding degree `> 12`. On every polynomial-cubic `Phi_6` cover `h(x) = x^3 + a x + b`, `assert_nonspecial_elliptic` enforces `Delta(h) != 0`, `a != 0` (`j != 0`), and `b != 0` (`j != 1728`).
2. **Strictly Pure Index Calculus Only (IC-vs-IC)**: Zero generic collision-walk, baby-giant, kangaroo, meet-in-the-middle, or subgroup-splitting routines exist anywhere in `src/` — including for Jacobian order computation. Exact `#J(C_6)(F_p)` is computed purely algebraically via Kedlaya Monsky-Washnitzer `p`-adic cohomology (`src/kedlaya.rs`), or bypassed entirely by `R2-L4` Order-Free Multi-Prime CRT Sparse Wiedemann (`r = None`).
3. **Coordinate-Only Interface and Full Cold Cost Accounting**: Every solver takes only public coordinates `(curve, d1, d2, r_or_none, seed)` with zero access to the secret scalar, enforces `|FB| < 0.5 * sqrt(r)`, charges all cold stages in `FPM = fmul + fsqr + 10 * finv` (also recording `fadd`, `group_ops`, and `la_fmul`), and returns `Some` only after checking `[d_hat] D_1 == D_2` on `Jac(C_6)`.

## Module Layout

- [`src/field.rs`](src/field.rs): `OpCounter`, deterministic `Rng64`, `F_p` arithmetic, Montgomery `fp_batch_invert`, cold-charged `build_inv_table`, `u128` modular arithmetic, Miller-Rabin primality, deterministic SQUFOF factoring, multi-limb `BigUint` / `BigInt`, multi-prime `crt_combine_u64`, and Wang `rational_reconstruct`.
- [`src/poly.rs`](src/poly.rs): Op-counted `Poly` with Karatsuba multiplication, Newton-inversion `rem_fast`, `build_factor_base_product`, Bernstein `SubproductTree` + `remainders` + `classify_remainder_leaf`, exact `pellet_disc_symbol` (both `p = 1, 3 mod 4`), `split_completely_pellet_cz`, Berlekamp `6 x 6` `ker(F - I_6)` `Quad-1LP/2LP` splitting, and `F_p` linear algebra.
- [`src/curve.rs`](src/curve.rs): `HypCurve6`, `Div6`, Cantor Jacobian arithmetic, mandatory non-special/ordinary curve guards (`assert_nonspecial_elliptic`, `assert_ordinary_general_g6`), and **`SplitEvenModel6`** (`Y^2 = F_{14}(X)`, `Y_infty(X)`, Half-GCD / Padé `pade_degree6_norms`, `build_u3_sliding_base`, `build_u4_pencil_base`).
- [`src/kedlaya.rs`](src/kedlaya.rs): Pure-algebraic Kedlaya Monsky-Washnitzer `p`-adic Frobenius cohomology (`kedlaya_lpoly_and_order_g6`) computing exact 60-bit `#J(C_6)(F_p)` (`u128`), cross-checked against Cartier-Manin mod `p` and `N_1`.
- [`src/linalg.rs`](src/linalg.rs): `GainGraph2Lp`, **`R2-L4`** bounded-degree `contract_2core_dcap` (`D_cap in {2, 3, 4}`) + `backsubstitute_contracted_logs`, native `u128` Berlekamp-Massey + `sparse_wiedemann_nullvector`, and **`R2-L4`** `recover_order_free_crt_wiedemann` (multi-prime 61-bit CRT Sparse Wiedemann + `BigUint` multi-submatrix GCD + Wang rational reconstruction).
- [`src/solvers.rs`](src/solvers.rs): Coordinate-only `Frozen-R1-Cantor-IC`, `Frozen-R1-Quad2LP-IC`, `Frozen-R1-OddPencilSieve-IC`, `R2-L1` (`solve_r2_l1_split_even_pade`), `R2-L2` (`solve_r2_l2_remainder_tree_ic` + `benchmark_r2_l2_batch_crossover`), `R2-L3` (`harvest_r2_l3_gray_sieve_relations` + `solve_r2_l3_gray_sieve`), and `R2-L4` (`benchmark_r2_l4_dcap_contraction` + `solve_r2_l4_order_free`).
- [`src/phi6.rs`](src/phi6.rs): **`R2-L3`** above-threshold (`p in {733, 853, 997} > 720`) `Phi_6 : J(C_6) -> J(D'_6)` plane-sextic (`d(6) = 6`, residual deg `4`) Diem `2LP` + `D_cap = 3` + native `u128` Sparse Wiedemann + `S_Phi` algebraic target pushforward solver (`solve_r2_l3_phi6_plane_sextic_diem`).
- [`src/bin/r2_g6_campaign.rs`](src/bin/r2_g6_campaign.rs): Full 5-suite campaign runner emitting [`receipts/r2_genus6_campaign.json`](receipts/r2_genus6_campaign.json).

## Build, Test, and Replay Commands

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r2-g6
# Run all 13 release tests
/Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
# Clippy and formatting gates
/Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
# Replay the full 5-suite campaign (202 verified solves)
/Users/adamburan/.cargo/bin/cargo run --release --bin r2_g6_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Cited Sources and Priors

- KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem linear factor bases), `source:7941c3f458dce0001ddcd14423fa8e84` (HEC IC with endomorphisms), `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao first-fall-degree bookkeeping), `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding order-inflation floor).
- Round-1 merged baseline crates (`crypto#7208`..`crypto#7314`, specifically `research/hecdlp_point_splitting_g6_20261204/` from PR `#6928`) and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5).

See [`PROTOCOL.md`](PROTOCOL.md) for the preregistered experimental protocol and [`RESULTS.md`](RESULTS.md) for all empirical tables and honest crossover findings from [`receipts/r2_genus6_campaign.json`](receipts/r2_genus6_campaign.json). [pcc:unverified]
