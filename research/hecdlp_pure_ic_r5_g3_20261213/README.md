# Round-5 Pure Index Calculus Genus-3 Frontier (`hecdlp_pure_ic_r5_g3_20261213`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) Round-5 pure Index Calculus (IC) suite for genus-3 (`g = 3`) hyperelliptic (`Jac(C_3)(F_p)`) and non-hyperelliptic smooth plane-quartic (`Jac(Q_4)(F_p)`) discrete logarithms on strictly general ordinary non-special curves (`Aut(C_3) = {+-1}`, `Aut(Q_4) = {id}`, rank-3 Cartier–Manin / Hasse–Witt, `|B| / sqrt(r) < 0.50`, `0` walk group ops) [pcc:unverified].

## Headline Achievements (`receipts/r5_genus3_campaign.json`)

1. **`CompactQuarticJac3` (`src/compact_quartic_jac.rs`) — `10.286x..12.278x` Faster Non-Hyperelliptic Verification Over Round 4**:
   - Exact group isomorphism with Round-4 `QuarticJacobian3` (`D_0 = 2K`) using pre-factored Lagrange-RREF `V_2 = [I_14 | M_2]`, `V_3 * bpf_0` `I_8` Schur-complement block elimination (`8 x 14` vs `16 x 22`), zero-eval Lagrange ratio cancellation on the first `22` points, and signed-`addflip` NAF `scalar_mul` (`0` `neg` calls inside the loop) [pcc:unverified].
   - Slashes live `[d_hat] D_1 == D_2` verification FPM by **`10.286x..12.278x`** and end-to-end DLP FPM by **`5.199x..8.634x`** across `p in {73, 127, 257, 521}` (`497,739.00` vs `5,217,991.00` verify FPM at `p = 521`) [pcc:unverified].
2. **First 6-Rung Live Non-Hyperelliptic `Jac(Q_4)(F_p)` Scaling Ladder (`p = 73..2053`)**:
   - Extends live coordinate-only zero-walk `[d_hat] D_1 == D_2` DLP on certified `p`-rank 3 smooth plane quartics up to **`p = 1031`** (`1,668,677.00` total FPM, `1,141,967.00` pre-verify FPM) and **`p = 2053`** (`2,731,418.00` total FPM, `2,320,219.00` pre-verify FPM) with exact `3 x 3` Hasse–Witt certification via `2^25`-capable NTT primes (`NTT_P3`, `NTT_P4`) [pcc:unverified].
   - Fits empirical pre-verify OLS slope **`beta_pre_verify = 0.9600` (`R^2 = 0.99916`)** (`beta_rel = 0.8729`, `R^2 = 0.99644`; `beta_total = 0.5485`, `R^2 = 0.98782`), matching hyperelliptic `R5-L3a` **`beta_total = 0.9584` (`R^2 = 0.98529`)** with a `6.87x` total (`5.84x` pre-verify) constant factor at `p = 2053` [pcc:unverified].
   - `R5-L2b` 2-hit 3-anchor+tangent conic slope-bucketing (`deg 8 -> 4 -> 2` zero-Frobenius Pellet `quad_pellet_jacobi`) certifies `54.50..307.00` exact 8-point conic relations and solves `10/10` live `Q_4` DLPs across `p = 73..2053`, while honestly measuring `1.37x..1.57x` higher total FPM than pure pointed-line `R5-L2a` due to degree-8 resultant cost [pcc:unverified].
3. **Sign-Split `+1/-1/+2/-2/gen` Zero-Mul CSR Adaptive `b = 4 / b = 8` Block Wiedemann (`src/r5_bw_signsplit.rs`) Closes Round 4's `K = 1` Scalar Gap**:
   - **`R5-L3a-OddGray-SignSplitCSR-BW-b4`** wins `#1` overall across `p in {521, 1031, 2053, 4099}`, reaching **`951,713.33` total FPM (`774,916.00` LA FPM)** at `p = 4099` (`beta_total = 0.9584`, `R^2 = 0.98529`) — **`1.307x` faster total (`1.376x` faster LA)** than `Frozen-R4-L3b` Scalar (`1,243,461.00`), **`2.070x` faster total (`2.314x` faster LA)** than `Frozen-R4-L4a` `b = 8` (`1,969,925.00`), and **`1.543x` faster total** than `Frozen-R4-L3a` `BiGraySplitEven-GTTD` (`1,468,734.67`), with `92.76%` zero-mul CSR entries, `47.31x` fewer modular reductions (`3,999,356.67 -> 84,543.33`), and `5.22x` fewer sequential SpMV passes than scalar (`762.67 -> 146.00`) [pcc:unverified].
   - **`R5-L3b-OddGray-SignSplitCSR-BW-b8`** cuts `Frozen-R4-L4a` `b = 8` by `1.295x` total / `1.334x` LA (`1,520,743.00` vs `1,969,925.00` at `p = 4099`) on the same `75.00` sequential passes (`10.17x` fewer passes than scalar) [pcc:unverified].
   - Order-Free Unimodular `Z`-SGE Multi-Target (`K in {1, 4, 16, 32}`) verifies `318/318` targets across `p in {127, 257, 521}` (`23.08%..37.88%` `Z`-SGE drop, **`25.213x`** amortization at `p = 521, K = 32`: `45,647.48 FPM/target`) [pcc:unverified].

## Build, Test & Deterministic Replay

```bash
CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g3 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo test --release --manifest-path research/hecdlp_pure_ic_r5_g3_20261213/Cargo.toml

CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g3 TMPDIR=/Volumes/SSD990-2/tmp-r5 \
  cargo run --release --bin r5_g3_campaign --manifest-path research/hecdlp_pure_ic_r5_g3_20261213/Cargo.toml \
  -- --out /Volumes/SSD990-2/tmp-r5/replay.json

diff -u research/hecdlp_pure_ic_r5_g3_20261213/receipts/r5_genus3_campaign.json /Volumes/SSD990-2/tmp-r5/replay.json
```

Campaign runtime is `17.05s` (`12/12` tests in `0.62s`, `462/462` disjoint DLP solves, `0`-byte replay diff) [pcc:unverified]. See `PROTOCOL.md` and `RESULTS.md` for full tables, controls, and citations (`source:2d3669196affd19d5c651097061df1a6`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`; `PR #6925`, `PR #7417`, `PR #7587`, `PR #8102`).
