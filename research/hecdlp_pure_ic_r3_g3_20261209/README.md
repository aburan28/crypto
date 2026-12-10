# Round-3 Pure Index Calculus Frontier at Genus 3 (`g = 3`)

Standalone 100% pure-Rust (`edition = "2021"`, zero external crates) research crate for Round-3 Pure Index Calculus at Genus 3 on strictly general ordinary non-special curves (`Aut(C) = {+-1}`, Cartier–Manin $p$-rank 3), live draft PR **`isogeny-labs/crypto#7587`**.

Zero non-IC group-collision, random-walk, or subgroup-decomposition routines exist anywhere in this crate; all benchmarks compare Round-3 Pure-IC leads strictly IC-vs-IC against Frozen Round-2 Pure-IC champions (`research/hecdlp_pure_ic_r2_g3_20261208/`, PR `#7417`).

## Crate Layout

- `src/ntt.rs` (**Lead R3-L1**): Zero-dependency 2-prime / 3-prime Cooley–Tukey NTT (`P1 = 998244353`, `P2 = 1004535809`, `P3 = 469762049`) with precomputed stage twiddles, exact `u128` CRT / Garner reconstruction, Newton power-series reciprocal division (`poly_div_rem_monic_ntt`), `NttRemainderTreeOracle`, and `benchmark_ntt_remtree_crossover`.
- `src/split_even_gray.rs` (**Lead R3-L2**): Fused Split-Even (`Y^2 = F_8(X)`) Gray-Code Padé Norm Sieve (`solve_split_even_gray_sieve` 2-anchor 4-state Gray-code Padé pencil with `0 fmul` rank-1 FB updates + `solve_split_even_gray_pade_deg3` 3-anchor 8-state Gray-code degree-`<= 3` Padé norm).
- `src/plane_quartic_pencil.rs` (**Lead R3-L3**): Pointed-Line (`deg 4 -> deg 3` residual!) pencil sieve (`run_pointed_line_pencil_sieve`) and zero-mul forward finite-difference deg-3 pencil (`run_pointed_line_finitediff_deg3`) on general smooth asymmetric plane quartics.
- `src/block_wiedemann.rs` (**Lead R3-L4**): Pure-Rust `b = 4` Block Wiedemann (`solve_block_wiedemann_full`) using Beckermann–Labahn Matrix Berlekamp–Massey over $\mathbb{F}_r^{4\times 4}[z]$ + Order-Free (`r = None`) Full-Kernel Multi-Target (`K in {1, 4, 16}`) Algebraic Descent (`solve_order_free_multi_target`).
- `src/field.rs`, `src/curve.rs`, `src/splitting.rs`, `src/linalg.rs`, `src/plane_quartic.rs`, `src/solvers.rs`: Ported Frozen Round-2 pure-algebraic core, curve-eligibility guards, Cartier–Manin order certification, and unified coordinate-only `solve(...)` API.
- `src/lib.rs`: Exports, `ols_log2_slope`, and 14 unit/integration tests.
- `src/bin/r3_g3_campaign.rs`: Deterministic timestamp-free JSON campaign binary supporting `--out <path>` (~9.9s).

## Reproduction Commands

```bash
# Unit & integration tests (14 tests, release mode)
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g3 /Users/adamburan/.cargo/bin/cargo test --release \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r3_g3_20261209/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

# Regenerate receipts/r3_genus3_campaign.json (or pass --out /tmp/replay.json for bitwise diff)
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g3 /Users/adamburan/.cargo/bin/cargo run --release \
  --bin r3_g3_campaign \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r3_g3_20261209/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

# Clippy + rustfmt + Pure-IC audit
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g3 /Users/adamburan/.cargo/bin/cargo clippy --all-targets \
  --manifest-path /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r3_g3_20261209/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check \
  /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r3_g3_20261209/src/*.rs \
  /Volumes/SSD990/hecdlp-g3/research/hecdlp_pure_ic_r3_g3_20261209/src/bin/*.rs
```

## Key Findings (Summary)

See [RESULTS.md](RESULTS.md) and [receipts/r3_genus3_campaign.json](receipts/r3_genus3_campaign.json) for full tables. Highlights [pcc:unverified]:
- **R3-L3 (`R3-L3a-PointedLine-PencilSieve` on Smooth Plane Quartics — Collinearity-Verified Line-Section + Planted-LA Benchmark)**: Benchmarked strictly apples-to-apples against `Frozen-R2-PlaneQuartic-Diem2LP` (both verify exact 4-point collinearity and solve a planted-assignment linear system mod $10^9 + 7$, without $\operatorname{Jac}(Q_4)$ group-law arithmetic, target descent, or $[\hat d] D_1 = D_2$ verification), `R3-L3a` reduces plane-quartic relation FPM by **`2.82x..3.55x`** (`120,967` vs `428,787` FPM at `p = 2053`) and total benchmark FPM by **`1.60x..1.71x`** (`366,388` vs `612,633` FPM at `p = 2053`, $\beta_{\mathrm{tot}} = 0.7698$, $R^2 = 0.9972$, $\beta_{\mathrm{rel}} = 0.7058$). Because the hyperelliptic arms perform full coordinate-only $[\hat d] D_1 = D_2$ target descent while the plane-quartic benchmark uses planted-LA completion, relative end-to-end DLP costs against hyperelliptic solvers remain unresolved pending genuine $\operatorname{Jac}(Q_4)$ arithmetic and descent.
- **R3-L4 (`b = 4` Block Wiedemann + Order-Free Multi-Target `K in {1, 4, 16}`)**: Cuts sequential `SpMV` Krylov depth by `1.59x..2.16x` at `p = 127..521` (flatter LA slope $\beta_{\mathrm{LA}} = 1.0766$ vs `1.2182`), recovers the full FB+LP discrete-log table in one solve, and achieves **`9.80x..13.86x` per-target FPM amortization** at `K = 16` with `r = None` (`71,330 FPM/target` at `p = 521`, `1.96x` below known-order single-target `Frozen-R2-OddGrayCodeSieve-GTTD`'s `139,497` FPM, descent `797 FPM/target`).
- **R3-L2 (`R3-L2a-SplitEvenGraySieve` & `R3-L2b-SplitEvenGrayPadeDeg3`)**: `R3-L2a-SplitEvenGraySieve-GTTD` beats `Frozen-R2-SplitEvenPade-D3` across all 5 primes (`1.10x..1.76x` total FPM, `2.55x..3.04x` lower split FPM at `p = 127..521`), and `R3-L2b` beats Round-2 `R2-L1-PadeDeg3Norm` and `Frozen-R2-ZeroCZ-BatchWalk` with zero group steps, while honestly quantifying the remaining `1.47x` gap vs `Frozen-R2-OddGrayCodeSieve-GTTD`.
- **R3-L1 (`R3-L1-NTT-RemainderTree`)**: Achieves `100%` classification parity (`3,408/3,408` candidates across `|FB| in {128, 256, 512, 1024}`, `M in {16, 64, 256, 512}`), beats Karatsuba on degree-1024 polynomial multiplication (`test_11`) and at `|FB| = 1024, M = 16` (`1.044x`), while documenting honestly that under 2-prime NTT `fmul` charging, unrolled degree-3 `ZeroCZ` (`13.2..42.4 FPM/cand`) remains `~170x` cheaper per candidate at `g = 3, |FB| <= 1024`.

## References

- KB receipts: `source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Repo prior art: `research/hecdlp_point_splitting_g3_20261204/` (PR `#6925`), `research/hecdlp_pure_ic_r2_g3_20261208/` (PR `#7417`, `crypto#7436..#7443`, `workspace#481`).
