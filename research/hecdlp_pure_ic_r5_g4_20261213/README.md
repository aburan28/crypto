# Round-5 Pure-IC Genus-4 (`g = 4`) Point-Splitting & HECDLP (`hecdlp_pure_ic_r5_g4_20261213`)

Standalone zero-dependency pure-Rust crate (`edition = "2021"`, `#![forbid(unsafe_code)]`, empty `[dependencies]`) extending Frozen Round-4 (`PR #8103`) across strictly general, asymmetric, ordinary, non-special Genus-4 hyperelliptic curves $C_4 : y^2 = f_9(x)$ and irreducible 2-nodal Recillas-Smith plane quintics $D'_4 \subset \mathbb{P}^2$ up to `p = 2053` (`43`-bit prime subgroup $r = 8{,}634{,}197{,}733{,}643$, `44`-bit $\#\operatorname{Jac}(C_4)(\mathbb{F}_{2053}) = 17{,}268{,}395{,}467{,}286$). [pcc:unverified]

## 1. Pure-IC Exclusivity, Non-Special Curve Guards, & Prior Art

- **Strict Ordinary Asymmetric Curve Admission (`j != 0, 1728`, `Aut = {+-1}`)**: Every hyperelliptic nonic $f_9(x)$ is programmatically validated by `Curve4::new_general_ordinary` (`src/curve.rs`) to be monic squarefree with $\ge 4$ nonzero interior coefficients across even and odd degrees and full $4 \times 4$ Cartier-Manin / Hasse-Witt rank $4$; every Recillas-Smith $\Phi_4$ cover cubic $h(x) = x^3 + a x + b$ asserts $j(E_h) \notin \{0, 1728\}$ (`j in {119, 178, 94, 393, 186, 1597}`); every prime subgroup asserts $\#\operatorname{Jac} \neq p^4$, $r \neq p$, MOV embedding degree $k > 12$, and $|\mathcal{B}|/\sqrt{r} < 0.50$ (`[0.000038, 0.060807]`). [pcc:unverified]
- **100% Pure Index Calculus & Zero Group Walks (`0 JOPS`)**: Zero non-index-calculus collision, stride-table, or subgroup-decomposition methods appear anywhere in the crate, and `relation_ops.jops == 0` and `descent_ops.jops == 0` are asserted across all solver arms. All field multiplications are charged at `1 mul = 1 fmul` under `FPM = fmul + fsqr + 10 * finv`, with strictly IC-vs-IC benchmarking against Frozen Round 4 (`PR #8103`). [pcc:unverified]
- **Prior-Art Citations**: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, `source:2d3669196affd19d5c651097061df1a6`, and prior rounds `PR #6926` (Round 1), `PR #7418` (Round 2), `PR #7588` (Round 3), and `PR #8103` (Frozen Round 4).

## 2. Round-5 Algorithmic Advances

1. **Sign-Split `+-1` Zero-Multiply CSR `U256` Delayed-Reduction Adaptive `b = 4 / 8 / 16` Block Wiedemann (`src/block_wiedemann_b8.rs`)**:
   - `SignSplitCsrMatrix` partitions sparse rows into contiguous `+1`, `-1`, `+2`, `-2` unit-incidence lists (`0 fmul`, `100.00%` of raw nonzeros across all `6/6` real `Jac(C_4)` matrices) and heavy `(col, w)` entries, paired with zero-multiply `{+-1}` row-mixing preconditioner `C`, zero-multiply `{+-1}` left projection `U^T`, and an explicit `32 x 32` Beckermann-Labahn Popov `sigma`-basis generator (`b = 16`).
   - On identical `D_cap = 0` matrices across `p in {83, 131, 257, 509, 1031, 2053}` (`100%` 5-way FB log parity), `R5-SGE+SignSplit-AdaptiveBW` beats `Frozen-R4-SGE+BW8` across `6/6` primes (`1.144x..2.435x`) and `Scalar-b1` across `6/6` primes (`3.970x..8.522x`), while `R5-SignSplit-BW16-Raw` cuts sequential `SpMV` passes `9.000x..14.971x` vs `Scalar-b1` (`1,572 -> 105` passes at `p = 2053`). [pcc:unverified]
2. **Fused `2D Bi-Gray Split-Even + D_cap = 3 + Markowitz SGE + Sign-Split BW` & `OddGray` 6-Rung Scaling Ladder (`p = 83..2053`, `src/bi_gray_sieve.rs`, `src/odd_sieve_zerowalk.rs`)**:
   - Closes Round 4's `D_cap = 0` linear-algebra tail at `p >= 509`: `R5-Fused-BiGray-Dcap3-SGE-SignSplitBW-IC` beats `Frozen-R4-BiGraySplitEven-IC` across `6/6` rungs (`1.029x..1.440x`; OLS exponent `0.8628 -> 0.8098`), and `R5-OddGray-Dcap3-SGE-SignSplitBW-IC` beats `Frozen-R4-OddGray-SGE-BW8-IC` across `6/6` rungs (`1.066x..1.711x`, `4,392,836` median FPM at `p = 2053` `43`-bit `r`; OLS exponent `1.0744 -> 0.9980`). [pcc:unverified]
3. **Scaled `Phi_4` Zero-Mul Cremona 2-Node Conic `deg 5 -> 3 -> 2` Ladder (`p = 131..2053`, `src/phi4_cremona_conic.rs`) & Unimodular-SGE Order-Free Multi-Target**:
   - `R5-Phi4-Cremona2Node-Dcap3-SGE-SignSplitBW-IC` achieves `48.31%..55.29%` quadratic split yield (`2.50x..3.13x` over single-node `deg 3`) and beats `Frozen-R4-Phi4-Cremona2Node-IC` across `6/6` rungs (`1.115x..1.866x` total FPM, `1.138x..2.449x` LA FPM; `56,728,258 -> 48,444,997` median FPM at `p = 2053`).
   - Order-Free (`r = None`) direct `[A_FB | B_LP]` Unimodular `+-1` `Z`-SGE (`20.00%..72.58%` integer column shrink) + Sign-Split BW certifies `245/245` disjoint targets (`p = 83..1031`, `K in {1, 4, 16, 32}`, `0 JOPS` descent), reaching `15.64x..24.79x` amortization at `K = 32` (`2,665,685.69 FPM/target` at `p = 1031`). [pcc:unverified]

## 3. Reproducible Commands

From worktree root `/Volumes/SSD990-2/r5-worktrees/hecdlp-g4`:

```bash
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g4 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  /Users/adamburan/.cargo/bin/cargo test \
  --manifest-path research/hecdlp_pure_ic_r5_g4_20261213/Cargo.toml \
  --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g4 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  /Users/adamburan/.cargo/bin/cargo run \
  --manifest-path research/hecdlp_pure_ic_r5_g4_20261213/Cargo.toml \
  --bin r5_g4_campaign --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
```

See [PROTOCOL.md](PROTOCOL.md), [RESULTS.md](RESULTS.md), and [receipts/r5_genus4_campaign.json](receipts/r5_genus4_campaign.json) (`378/378` disjoint coordinate-only DLP solves + `12` non-DLP runs, `0`-byte `--out` replay diff). [pcc:unverified]
