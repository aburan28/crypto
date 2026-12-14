# Round-5 Pure-IC Genus-9 Frontier Suite (`hecdlp_pure_ic_r5_g9_20261213`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) implementation and benchmark campaign for Round-5 Pure Index Calculus (Pure-IC) on strictly ordinary, asymmetric, non-special genus-9 curves (`Aut(C_9) = {\pm 1}`, Cartier-Manin rank $9$, cubic cover $j(h) \not\equiv 0, 1728 \pmod p$, MOV $k > 12$, $4|\mathcal{B}|^2 < r$, zero Pollard $\rho$/BSGS/kangaroo/MITM/Pohlig-Hellman subroutines) [pcc:unverified].

## Key Round-5 Advances (Verified Against `receipts/r5_genus9_campaign.json`)

- **Disjoint Coordinate-Only Solve Ledger**: **`95/95` disjoint coordinate-only DLP recoveries** (`36` known-order + `54` order-free + `5` control) plus `5` non-DLP benchmark runs, `16/16` release unit tests, `0` clippy warnings, clean `rustfmt`, `0` non-IC grep hits, and **`0`-byte bitwise `--out` JSON replay diff** [pcc:unverified].
- **`R5-L2` Pre-Factored Minimal-$d_0 = 19$ `FastKmJac9` (`src/fast_km_jac9.rs`)**:
  - Cuts minimal-$d_0 = 19$ (`dim = (11, 30, 49)`) group operations **`3.0223x`** vs frozen Round-4 `KhuriMakdisiJac9` (`4,197,064 -> 1,388,712` FPM at `p = 59`, setup `5,754` FPM, `100%` exact class parity) [pcc:unverified].
  - Slashes standalone coordinate-only `J(D'_9)(F_{59})` DLP cost **`9.09x`** vs Round-4's `3.694B` FPM (`406,357,535` FPM known-order; `660,255,308` FPM in **Order-Free `r = None`** mode recovering the exact `40`-bit prime order `r = 729,108,493,991` purely from `D'_9` relations with zero `C_9` fallback) [pcc:unverified].
  - Extends live standalone `FastKmJac9` `J(D'_9)(F_p)` DLP across **4 primes `p in {59, 73, 101, 139}`** up to **`65`-bit `#J = 24,765,324,178,922,634,076`** (`p = 139`, `232,547,004` FPM) and **`50`-bit prime subgroup `r = 848,567,654,481,979`** (`p = 101`, `207,656,126` FPM, `|B|/sqrt(r) = 0.000004`) [pcc:unverified].
  - 2-hit 12-node adjoint quartic (`dim = 3`) bucketing across `p in {59, 101, 151, 251}` harvests `979..4,540` degree-5 buckets and `176..318` degree-$\le 3$ buckets at `27.64..31.69` FPM per degree-$\le 5$ section [pcc:unverified].
- **`R5-L3 / R5-L4` Sign-Split `+-1` Zero-Mul CSR Delayed `b = 8` BW & 6-Rung Hyperelliptic Ladder (`src/signsplit_bw8.rs`, `src/solver.rs`)**:
  - Extends the strictly ordinary hyperelliptic `Jac(C_9)` scaling ladder to **6 rungs `p in {19, 23, 29, 37, 47, 53}`** (up to `52`-bit `#Jac = 3,825,606,348,782,575` and `45`-bit prime `r = 21,860,607,707,329` at `p = 53`) [pcc:unverified].
  - Beats `Frozen-R4-BiGray-MarkowitzSGE-BW8-IC` on **`6/6` rungs** (`1.0319x..1.2874x` total FPM; **`4.0004x..6.3099x` LA FPM** — `25,120,959 -> 4,604,775` LA FPM at `p = 53`, `5.4554x` faster LA, `635 -> 345` active cols, `244 -> 93` SpMV passes, `7,900,416` zero-mul SpMV ops, `84.41%` unit `+-1` entries) and beats `Frozen-R3-OddPencilSieve-IC` **`1.4778x..2.5626x`** [pcc:unverified].
  - Lowers the 6-rung empirical OLS log-log exponent vs $p$ from `1.5526` (`Frozen-R3-OddPencil`) and `1.3015` (`Frozen-R4-BiGray`) to **`1.0787`** (`R5-L3`, vs $\#J$: `0.1672 -> 0.1408 -> 0.1161`) [pcc:unverified].
  - Wins **`4/4` identical-matrix `D_cap = 4` ablations** (`p in {19, 23, 29, 37}`) by **`1.6783x..1.7206x` LA FPM** and **`1.3793x..1.4186x` SpMV passes** on bit-identical core matrices [pcc:unverified].
  - Order-Free (`r = None`) multi-target Unimodular-SGE CRT certifies `53/53` disjoint targets at `p = 19` (`K in {1, 4, 16, 32}`) with **`27.7619x` amortization** at `K = 32` (`1,970,815.75` FPM/target) [pcc:unverified].
- **Controls**: Paired independent-seed A/A at `p = 19` gives ratio **`0.9934`** (`31,117,733` vs `31,323,631` FPM); deterministic replay `true`; `3/3` negative solver controls and `5/5` policy guard rejections pass [pcc:unverified].

## Module Layout

- `src/fast_km_jac9.rs`: `R5-L2` pre-factored `FastKmJac9` (`CompactRref` pivot swaps, sparse basis tables, signed-flip `scalar_mul`, projective-slope `inv_table` sieve), 2-hit 12-node adjoint quartic bucketing, and standalone multi-prime / order-free `J(D'_9)` DLP solver.
- `src/signsplit_bw8.rs`: `R5-L3/L4` 3-way sign-split `+1/-1/heavy` CSR & transpose-CSR, sparse `{+1, -1}` Coppersmith left projections, Pass-1 Krylov caching, `16 x 16` Beckermann-Labahn `b = 8` (adaptive `b = 4`) Block Wiedemann, and weight-10 unimodular Markowitz SGE.
- `src/solver.rs`: Unified Pure-IC solver harness (`R5-L3`, `R5-L4`, frozen Round-3/Round-4 arms, Order-Free multi-target CRT).
- `src/u256.rs`, `src/field.rs`, `src/poly.rs`, `src/jacobian.rs`, `src/order.rs`, `src/splitting.rs`, `src/ntt.rs`, `src/even_pade.rs`, `src/pellet_ntt.rs`, `src/phi9_octic.rs`, `src/phi9_r4.rs`, `src/bigray_sge.rs`, `src/wiedemann.rs`, `src/block_wiedemann.rs`, `src/block_wiedemann_b8.rs`: Exact genus-9 arithmetic, Kedlaya point counting, Pellet/NTT splitting, $\Phi_9$ plane octics, and frozen Round-3/4 baselines.
- `src/bin/r5_g9_campaign.rs`: Deterministic campaign runner emitting `receipts/r5_genus9_campaign.json`.

## Reproducing All Gates & Receipts

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g9
export TMPDIR=/Volumes/SSD990-2/tmp-r5

rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
cargo clippy --all-targets --jobs 2 -- -D warnings
cargo test --release --jobs 2
cargo run --release --bin r5_g9_campaign --jobs 2 -- --out receipts/r5_genus9_campaign.json
```

## Prior Art & Citations

- KB receipts: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`.
- Lab notes: `crypto:src/cryptanalysis/genus_ladder.rs`, `workspace:docs/notes/higher-genus-20261121/README.md`, `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.
- Prior rounds: Round-1 (`PR #6931`), Round-2 (`PR #7423`), Round-3 (`PR #7593`), Round-4 (`PR #8108`).
- Full tables and analysis: see [PROTOCOL.md](PROTOCOL.md), [RESULTS.md](RESULTS.md), and [receipts/r5_genus9_campaign.json](receipts/r5_genus9_campaign.json).
