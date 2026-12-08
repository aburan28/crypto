# Genus-6 Point Splitting and Hyperelliptic Curve Index Calculus (`g = 6`)

Pure-Rust (`edition = "2021"`, zero external dependencies) standalone crate implementing genus-6 imaginary hyperelliptic curve arithmetic (`Jac(C_6)` over `F_p`), native `u128` group orders and modular linear algebra, four candidate index-calculus leads (`G6-L1` through `G6-L4`), matched Cantor/Pellet/CZ and automorphism-folded Pollard-rho baselines, and end-to-end coordinate-only `[d_hat] D_1 == D_2` verification. [pcc:unverified]

## Scientific Context and Prior-Art Receipts

Genus `g = 6` (`C_6 : y^2 = f_{13}(x)`) is the first genus beyond the repository's `MAX_GENUS = 5` ladder (`crypto:src/cryptanalysis/genus_ladder.rs`) and crosses two structural thresholds:

1. **Native `u128` group-order boundary**: `#J(C_6)(F_p) = p^6 + O(p^{11/2})` exceeds `u64::MAX` above `p ~ 2000` (verified directly at `p = 2081`, where `#J(C_6)(F_2081) = 80,200,651,672,140,084,983 > 2^64`). [pcc:unverified]
2. **`1 / 720` splitting wall vs. quadratic large primes, function-pencil sieving, and plane-sextic transfer**: Random degree-6 Mumford polynomials split completely into `(1^6)` linear factors with probability `1 / 720 = 0.1389%`, causing Pellet's discriminant prefilter to pass `99.79%..99.89%` false positives. Meanwhile, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5) predicts that the polynomial-cubic `(2^6)`-isogeny `Phi_6 : J(C_6) -> J(D_6)` composed with the canonical Brill-Noether trace projection `Pi_6 : D_6 -> D'_6` embeds onto a plane sextic `d(6) = ceil(12/3) + 2 = 6` — matching `g = 5` plane degree — lowering the asymptotic index-calculus exponent from GTTD `5/3` (`1.6667`) to `3/2` (`1.5000`, `Delta alpha = -1/6`). [pcc:unverified]

### Cited KB & Repository Sources

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases `F_V` and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus methods on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding Hasse-Weil order-inflation floor.
- `crypto:src/cryptanalysis/genus_ladder.rs`: Repository `MAX_GENUS = 5` ceiling and Cantor/Pellet/CZ/Wiedemann baseline reference.
- `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`: Polynomial-cubic `(2^g)`-isogeny `Phi_g` and Brill-Noether plane projection `Pi_g`.
- `workspace:docs/notes/higher-genus-20261121/README.md`: Cyclotomic Jacobi-sum order counting and higher-genus Cantor notes.

## Crate Architecture

- `src/field.rs`: Exact operation ledger (`OpCounter` with `fmul`, `fsqr`, `fadd`, `finv`, `group_ops`, `la_fmul`, `la_finv`, and `FPM = fmul + fsqr + 10 * finv`), SplitMix64 `Rng64`, `F_p` arithmetic, deterministic Tonelli-Shanks `fp_sqrt`, Montgomery batch inversion `fp_batch_invert`, and overflow-safe `u128` arithmetic mod `r`.
- `src/poly.rs`: Op-counted `F_p[x]` polynomials, inversion-free Stickelberger/Pellet discriminant parity, Cantor-Zassenhaus complete splitting, `6 x 6` Frobenius Berlekamp kernel `ker(F - I_6)` and deterministic linear + `(1^4, 2)` / `(1^2, 2, 2)` quadratic-LP splitting, and Nagao Padé / Half-GCD approximants `(A_1, B_1), (A_2, B_2)`.
- `src/curve.rs`: Genus-6 Mumford divisors `Div6`, Cantor composition/reduction and `u128` scalar multiplication on general `y^2 = f_{13}(x)` and cyclic `y^2 = x^{13} + a`, degree-1 factor base enumeration, and zero-inversion `zeta_13` automorphism tables.
- `src/jacobi.rs`: Exact `u128` cyclotomic Jacobi-sum `#J(C_6)(F_p)` in `Z[zeta_13]` (checked above `2^64` at `p = 2081`) and BSGS-free general genus-6 Jacobian order counting combining `#C(F_{p^k})` (`k = 1..4`), `6 x 6` Cartier-Manin `det(I_6 - T * M) mod p`, Sturm root-box bounds, and incremental `[p] D` stepping. [pcc:unverified]
- `src/linalg.rs`: Signed `+-1` / general-gain `GainGraph2Lp` spanning-forest cycle eliminator (handling both balanced full rows and odd-sign anchor cycles), sparse/dense exact Gaussian elimination mod `r`, and sparse Wiedemann + Berlekamp-Massey over `u128` primes `> 2^64`.
- `src/solvers.rs`: Coordinate-only `Baseline-IC`, `Baseline-Rho` (negation + `zeta_13` orbit folding with fruitless-cycle escape), `Lead G6-L1` (Berlekamp `6x6` + signed `Quad-1LP/2LP`), `Lead G6-L2` (Nagao Padé / Half-GCD), `Lead G6-L3` (degree-7 function-pencil sieve + Montgomery batch inversion + Vieta `2LP` + two-row target bridging), and the Pellet+CZ vs. Berlekamp `6x6` microbenchmark.
- `src/phi6.rs`: `Lead G6-L4` — smooth polynomial-cubic genus-6 curve builder `C_6 : y^2 = T(h(x))/W(x)`, canonical trace differentials `[\psi_0 : ... : \psi_5]` and plane-sextic projection `Pi_6 = [\psi_0 : \psi_1 : \psi_2]`, uniqueness certification (`d5 = 0, d6 = 1`), end-to-end homomorphic discrete-logarithm recovery on `Jac(C_6)`, and large-prime (`p = 853`) pure plane-sextic Diem `2LP` line-section certification.
- `src/lib.rs`: 17 release unit and end-to-end integration tests covering algebra, order counting, Wiedemann mod `u128`, all four leads, `Phi_6` plane-sextic recovery, Diem lines, A/A, negative controls, and bitwise replay.
- `src/bin/genus6_campaign.rs`: Pure-Rust campaign runner emitting `receipts/genus6_campaign.json`.

## Reproducing Locally

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g6 \
  /Users/adamburan/.cargo/bin/cargo test --release \
  --manifest-path /Volumes/SSD990/hecdlp-g6/research/hecdlp_point_splitting_g6_20261204/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-hecdlp-g6 \
  /Users/adamburan/.cargo/bin/cargo run --release --bin genus6_campaign \
  --manifest-path /Volumes/SSD990/hecdlp-g6/research/hecdlp_point_splitting_g6_20261204/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

See [PROTOCOL.md](PROTOCOL.md) for the preregistered experimental design and [RESULTS.md](RESULTS.md) for full tables and analysis matching `receipts/genus6_campaign.json`. [pcc:unverified]
