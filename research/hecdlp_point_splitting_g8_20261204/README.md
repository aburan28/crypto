# Genus-8 Hyperelliptic Divisor Splitting & Index Calculus (`g = 8`)

Standalone zero-dependency Rust (`edition = "2021"`) research crate benchmarking four Genus-8 divisor-splitting and index-calculus mechanisms on `Jac(C_8)(F_p)` (`C_8: y^2 = f_{17}(x)`), breaking past the `1 / 8! = 1 / 40,320` (`0.00248%`) degree-1 random-walk splitting wall and completing 124 coordinate-only `[d_hat] D_1 == D_2` Jacobian logarithm recoveries up to a 97-bit Jacobian (`93`-bit prime subgroup at `p = 4421`) [pcc:unverified].

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d` — Gaudry / Diem / Enge-Gaudry hyperelliptic factor bases
- `source:7941c3f458dce0001ddcd14423fa8e84` — Hyperelliptic curve index calculus with curve automorphisms
- `source:4daa0de1a067796c4272d7d48ddb30f4` — Nagao fall-degree rational divisor decomposition
- `source:0550a958dcd2a68327a2ef3fb26ad575` — Poincare-factor embedding floor
- Lab prior art: `crypto:src/cryptanalysis/genus_ladder.rs` (stopped at `MAX_GENUS = 5`), `workspace:docs/notes/higher-genus-20261121/README.md` (no Genus-8 runs; Genus-7 ran only dense `B=2` at `p = 73`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (`Phi_8` plane octic `d(8) = 8`).

## Architecture (`src/`)

- `src/bigint.rs`: Exact 256-bit unsigned integer arithmetic (`U256`), 512-bit modular reduction, deterministic Miller-Rabin primality, and Brent-Pollard order factorization for group-order setup.
- `src/field.rs`: Counted `F_p` arithmetic (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`), Montgomery batch inversion (`1 finv + 3*(k - 1) fmul`), stack polynomials (`POLY_CAP = 36`), modular composition, and Pellet-Stickelberger discriminant parity.
- `src/curve.rs`: Genus-8 Mumford divisor representation `Div8` and counted Cantor composition/reduction on `Jac(C_8)(F_p)`, plus the order-17 curve automorphism `phi_omega: (x, y) -> (omega * x, y)` on `y^2 = x^{17} + a`.
- `src/order.rs`: Dual exact Jacobian order certification engines:
  1. Kedlaya `p`-adic Monsky-Washnitzer cohomology (`L(T) = det(I_{16} - T * F)`, `deg = 16`, with Newton counts `N_1..N_8`) for general monic `y^2 = f_{17}(x)` (`p > 17`), plus `N_1..N_4` + Cartier-Manin exact window certification at wild-infinity `p = 17`.
  2. Exact cyclotomic Jacobi-sum norm `Norm_{Q(zeta_{17})/Q}(1 - pi_1)` in `Z[zeta_{17}]` for `y^2 = x^{17} + a` (`p = 1 mod 34`), scaling to >96-bit Jacobians.
- `src/splitting.rs` (**Lead G8-L1**): Frobenius composition splitter (`h_1 = x^p mod u`, `g_1 = gcd(h_1 - x, u)`, `r_1(r_1(x)) mod q_rem == x`) implementing `NaiveB1`, `PelletB1`, `Quad1Lp` (`29x`), `Quad2Lp` (`239x`), and `FullB2` (`764x`) with explicit irreducibility certification (`chi_2(q_1^2 - 4*q_0) == -1`) and canonical `+-V_0(x)` orientation.
- `src/sieve.rs` (**Leads G8-L2 & G8-L3**): Zero-group-op degree-9 function-pencil sieve `R_t(x) = (f_{17} - (v + t*u)^2)/u` with two-pass zero-allocation counting buckets, Montgomery batch inversion, tangent self-root slopes `t_self = R_0(x_j)/(2 v(x_j))`, Newton-Vieta cofactor extraction, and the Pole-Cancellation (`u(x_j) == 0`) + Collision-Pencil (`t_j == t_k`) target splitter.
- `src/linalg.rs` (**Lead G8-L4**): `Zeta17Folder` (17x equivariant folding of both degree-1 FB places and degree-2 irreducible quadratic orbits), projective-deduplicated iterative 2-core peeler, unmaterialized implicit 2-core sparse Wiedemann mod `r` (`U256`) with Kaltofen-Saunders diagonal preconditioning, and dense Gaussian elimination for the `Baseline-IC-B2-Dense` reference.
- `src/solvers.rs`: Strictly coordinate-only `solve_jacobian_logarithm(curve, d1, d2, r, method, seed)` covering all 7 benchmark arms and independent right-to-left `[d_hat] d1 == d2` checks [pcc:unverified].
- `src/main.rs`: Pure-Rust benchmark campaign binary generating `receipts/genus8_campaign.json`.

## Reproducing Locally

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g8 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g8 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g8 \
  /Users/adamburan/.cargo/bin/cargo run --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- receipts/genus8_campaign.json
```

See `PROTOCOL.md` for experimental controls and `RESULTS.md` for full numerical tables from `receipts/genus8_campaign.json`.
