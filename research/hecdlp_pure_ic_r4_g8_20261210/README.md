# Round-4 Pure Index-Calculus Genus-8 Frontier (`hecdlp_pure_ic_r4_g8_20261210`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`, `.gitignore` excluding `target/` and `Cargo.lock`) research crate implementing and benchmarking four Round-4 frontier **pure index-calculus** architectures for **Genus 8 (`g = 8`)** strictly on **general ordinary non-special curves** — asymmetric hyperelliptic curves `C_8: y^2 = f_{17}(x)` (`Aut(C_8) = {+/- 1}`, Cartier-Manin rank `8`) and Brill-Noether 13-nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `delta = 13` ordinary double points, geometric genus `g = C(7, 2) - 13 = 8`) — evaluated strictly **IC-vs-IC** against frozen Round-3 Pure-IC champions (`PR #7592`).

## Scope, Rules & Prior Art

- **Strictly General Ordinary Non-Special Curves**: Every hyperelliptic curve asserts `Delta(f) != 0`, `>= 4` non-zero interior coefficients, `Aut(C_8) = {+/- 1}` (excluding `y^2 = x^{17} + a` and `y^2 = x^{17} + a x`), full ordinary Cartier-Manin rank `8`, non-anomalousness (`#J != p^8`, `r != p`), MOV embedding degree `k > 12`, and `|B| / sqrt(r) < 0.50`. Programmatic elliptic/cubic guards (`validate_non_special_elliptic_j`) reject singular, `j = 0`, and `j = 1728` curves.
- **Strictly Pure Index Calculus**: Zero BSGS, Pollard `rho`, kangaroo, distinguished-point walks, Pohlig-Hellman, or MITM subroutines anywhere in `src/`. Exact `#J(C_8)(F_p)` is certified algebraically via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`); exact prime subgroups on `J(D'_8)(F_p)` are certified via relation-lattice Multi-Prime CRT Sparse Wiedemann (`src/phi8_octic.rs`).
- **Prior Art & KB Receipts**:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry, Diem, and Enge-Gaudry hyperelliptic factor bases)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
  - Round-1 genus-2..9 baselines (`isogeny-labs/crypto#7208`..`#7314`, `PR #6930`), Round-2 genus-2..9 Pure-IC champions (`isogeny-labs/crypto#7436`..`#7443`, `PR #7422`), Round-3 genus-2..9 Pure-IC champions (`PR #7592`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## Crate Layout

- `src/pellet_ntt.rs` (**Lead R4-L1**): Division-free (`0 finv`) pseudo-remainder subresultant Pellet-Stickelberger discriminant-parity prefilter (`(disc(u) / p) == (-1)^{d - r}`) + symmetric-squaring addition-chain Frobenius + scaled 2/3-prime cyclic NTT remainder tree (`|B| ~ 1024..4096`, `M in {256, 512, 1024}`) with precomputed twiddles and Bernstein-Harvey cyclic wraparound `(B * Q) mod (x^L - 1)` at `L = next_pow2(deg B)`, charging all auxiliary-prime multiplications honestly 1-for-1 as `fmul`.
- `src/phi8_adjoint_r4.rs` (**Lead R4-L2**): Brill-Noether optimal 13-node + 1-FB-point Adjoint Quartic Pencil (`deg 8 -> deg 6 -> deg 5` theoretical gonality floor) + `C(13, 5) = 1,287` 5-node rational conics (`deg 6`) + `13 * C(12, 6) = 12,012` rational nodal cubics with closed-form univariate `s`-parameterization (`0` bivariate resultants) + scaled live coordinate-only `KhuriMakdisiOctic` `J(D'_8)(F_p)` DLPs across `p in {73, 101, 127, 151, 199, 251}` (Known-Order and Order-Free `r = None`).
- `src/bi_gray_sge.rs` (**Lead R4-L3**): 2D Bi-Gray Split-Even (`Y^2 = F_{18}(X)`) Padé Norm Sieve (`256` Gray sign steps x `p` `U_8`-cancelled slopes in `0 fmul` per step with Pellet degree-4 early abort) + Exact Unimodular (`pivot in {+1, -1}`) Markowitz SGE over `Z` and `Z/rZ` with division-free reverse back-substitution and exact integer target projection.
- `src/block_wiedemann_r4.rs` (**Lead R4-L4**): Const-generic `b = 8` (`16x16` Beckermann-Labahn Matrix Berlekamp-Massey over `F_r^{8x8}[x]`) and `b = 4` Block Wiedemann with row-wise delayed modular reduction (`u128` / `U320`, `1` reduction per row per lane).
- `src/solvers.rs`: Coordinate-only `solve_r4_jacobian_logarithm` (Frozen-R3 & Round-4 arms with Zero-Walk Algebraic Tree Target Descent) plus `solve_r4_order_free_multi_target` (`r = None`, `K in {1, 4, 16, 32}`).
- `src/bin/r4_g8_campaign.rs`: Deterministic 6-track campaign runner emitting timestamp-free `receipts/r4_genus8_campaign.json` with disjoint `"solve_accounting"` and `--out <path>` replay support.

## Reproducibility Commands

Run inside `research/hecdlp_pure_ic_r4_g8_20261210/`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g8 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g8 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g8 TMPDIR=/Volumes/SSD990-2/tmp-r4 \
  /Users/adamburan/.cargo/bin/cargo run --release --bin r4_g8_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

See `PROTOCOL.md` and `RESULTS.md` for full methodology, disjoint solve ledger, and receipt tables from `receipts/r4_genus8_campaign.json` (`44,049` bytes, `316/316` disjoint live coordinate-only verified DLP recoveries [`136` known-order + `162` order-free + `18` control] + `39` non-DLP benchmark runs, sweeping `5/5` hyperelliptic primes against Frozen Round-3 champions, closing the Karatsuba NTT gap across `9/9` scaled `|FB| = 982..3999` cells at `1.025x..1.403x`, achieving `23.791x..30.123x` Order-Free `K = 32` amortization, and completing `14/14` live coordinate-only `KhuriMakdisiOctic` `J(D'_8)(F_p)` DLPs across `p in {73, 101, 127, 151, 199, 251}`) [pcc:unverified].
