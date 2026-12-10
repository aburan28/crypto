# Round-3 Pure Index-Calculus Genus-8 Frontier (`hecdlp_pure_ic_r3_g8_20261209`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) research crate implementing and benchmarking four Round-3 frontier **pure index-calculus** architectures for **Genus 8 (`g = 8`)** strictly on **general ordinary non-special curves** — asymmetric hyperelliptic curves `C_8: y^2 = f_{17}(x)` (`Aut(C_8) = {+/- 1}`, Cartier-Manin rank `8`) and Brill-Noether 13-nodal plane octics `D'_8 subset P^2` (`d(8) = 8`, `delta = 13` ordinary double points, geometric genus `g = C(7, 2) - 13 = 8`) — evaluated strictly **IC-vs-IC** against frozen Round-2 Pure-IC champions (`PR #7422`).

## Scope, Rules & Prior Art

- **Strictly General Ordinary Non-Special Curves**: Every hyperelliptic curve asserts `Delta(f) != 0`, `>= 4` non-zero interior coefficients, `Aut(C_8) = {+/- 1}` (excluding `y^2 = x^{17} + a`, `y^2 = x^{17} + a x`, and cyclic/CM folding), full ordinary Cartier-Manin rank `8`, non-anomalousness (`#J != p^8`, `r != p`), embedding degree `> 12`, and `|FB| < 0.5 * sqrt(r)`. Programmatic elliptic/cubic guards (`validate_non_special_elliptic_j`) reject singular, `j = 0`, and `j = 1728` curves.
- **Strictly Pure Index Calculus**: Zero generic collision-walk, random-walk, or subgroup-splitting code anywhere in `src/`. Exact `#J(C_8)(F_p)` is certified purely algebraically via Kedlaya's `p`-adic Monsky-Washnitzer cohomology (`src/order.rs`) and factored via trial division + Shanks's SQUFOF (`src/bigint.rs`); exact prime subgroups on `J(D'_8)(F_p)` are certified via relation-lattice Multi-Prime CRT Sparse Wiedemann (`src/phi8_octic.rs`).
- **Prior Art & KB Receipts**:
  - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry, Diem, and Enge-Gaudry hyperelliptic factor bases)
  - `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic index calculus with endomorphisms)
  - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree rational divisor decomposition)
  - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor)
  - Round-1 genus-2..9 baselines (`isogeny-labs/crypto#7208`..`#7314`, `PR #6930`), Round-2 genus-2..9 Pure-IC champions (`isogeny-labs/crypto#7436`..`#7443`, `PR #7422`, `workspace#481` `RES-hecdlp-pure-ic-round2-g2-g9-20261208`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## Crate Layout

- `src/ntt_tree.rs` (**Lead R3-L1**): Zero-dependency 2-prime NTT (`P1 = 998_244_353`, `P2 = 1_004_535_809`, Garner CRT in `u128 -> mod p`) + Newton power-series reciprocal division (`rev(B)^{-1} mod x^k`) + `O(M log^2 M)` remainder tree (`NttFactorBaseProduct`, `ntt_batch_split_odd`) + pure `O(D^2)` `schoolbook_batch_split_odd` baseline, charging every NTT butterfly, twiddle, inverse-scaling, and CRT multiply honestly 1-for-1 as `fmul`.
- `src/even_gray_sieve.rs` (**Lead R3-L2**): Fused split-even (`Y^2 = F_{18}(X)`) degree-`<= 8` Gray-code Padé norm sieve sweeping all `2^8 = 256` distinct sign patterns per 8-point tuple in `0 fmul`, `0 finv`, `1 fadd` per FB update with zero-`fmul` linear hit screening and regulator column `D_inf`.
- `src/phi8_node_pencil.rs` (**Lead R3-L3**): Node-anchored (`deg 8 -> deg 6`, `56x` yield jump) line-pencil sieve over all 13 certified ordinary double points + 2-dimensional 13-node adjoint quartic `g^1_6` pencil + explicit Khuri-Makdisi algebraic correspondence homomorphism certification + multi-rung coordinate-only `J(D'_8)` DLP solving (`p in {73, 101, 127, 151}`).
- `src/block_wiedemann.rs` (**Lead R3-L4**): Pure-Rust **Block Wiedemann (`b = 4`)** with Beckermann-Labahn iterative Matrix Berlekamp-Massey over `F_r^{4x4}[x]` cutting sequential `SpMV` passes by `3.12x..3.58x` and LA `FPM` by `7.53x..9.87x` on identical `D_cap = 3` matrices vs Frozen-R2 scalar Wiedemann.
- `src/solvers.rs`: Coordinate-only `solve_r3_jacobian_logarithm` covering all Frozen-R2 & Round-3 arms plus `solve_order_free_multi_target` (`r = None`, `K in {1, 4, 16}`).
- Foundation modules: `src/bigint.rs`, `src/field.rs`, `src/curve.rs`, `src/order.rs`, `src/splitting.rs`, `src/pade_even.rs`, `src/bernstein_tree.rs`, `src/gray_sieve.rs`, `src/linalg.rs`, `src/phi8_octic.rs`.
- `src/bin/r3_g8_campaign.rs`: Deterministic 6-track campaign runner emitting timestamp-free `receipts/r3_genus8_campaign.json` (supports `--out <path>`).

## Reproducibility Commands

Run inside `research/hecdlp_pure_ic_r3_g8_20261209/`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g8 /Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g8 /Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g8 /Users/adamburan/.cargo/bin/cargo run --release --bin r3_g8_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

## Summary of Verified Results

Full deterministic receipts live in `receipts/r3_genus8_campaign.json` (`46,233` bytes) and are analyzed in `RESULTS.md`. Across all six tracks (`252/252` live coordinate-only verified DLP recoveries on general ordinary curves up to 50-bit `#J(C_8)` / 45-bit `r` and 56-bit `r` on `J(D'_8)`), `R3-L4` Block Wiedemann (`b = 4`) cuts sequential `SpMV` passes `3.12x..3.58x` and LA `FPM` `7.53x..9.87x` on identical `D_cap = 3` matrices to beat the frozen Round-2 champion `Frozen-R2-OddGray-Dcap3-IC` on 4 of 5 primes (`1.26x` at `p = 23`, `1.45x` at `p = 43`, `1.03x` at `p = 59`, `1.25x` at `p = 71`), Order-Free (`r = None`) Multi-Target achieves `4.65x..15.12x` per-target amortization at `K = 16` (`1.31M FPM/target` at `p = 43`), `R3-L1` 2-prime NTT remainder trees beat `Frozen-R2-Schoolbook-RemTree` `1.664x..6.799x` at `M in {256, 512}` (`100%` parity `10,240/10,240`), `R3-L2` Fused Split-Even Gray Sieve achieves `0.2782..0.6617 fmul/FB` (`22.5x` faster sieve than `Frozen-R2-SplitEvenPade-IC` at `p = 43`), and `R3-L3` Node-Anchored `Phi_8` (`deg 8 -> deg 6`) cuts line-scan `FPM` `3.80x..37.43x` (`p = 73..1009`), certifies algebraic correspondence across `p in {73, 101, 127, 151}`, and solves `8/8` live coordinate-only `J(D'_8)` DLPs up to 56-bit `r = 45,017,437,085,456,177` at `p = 151` [pcc:unverified].
