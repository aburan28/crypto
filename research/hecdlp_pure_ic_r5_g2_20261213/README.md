# Round-5 Pure Index Calculus for Genus-2 Hyperelliptic Curves (`hecdlp_pure_ic_r5_g2_20261213`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, `#![forbid(unsafe_code)]`) Round-5 Pure Index Calculus benchmark crate for ordinary non-special genus-2 curves `y^2 = f_5(x)` over prime fields `F_p`, extending Round 4 (`PR #8101`), Round 3 (`PR #7586`), Round 2 (`PR #7416`), and Round 1 (`PR #6923`).

## What Is New in Round 5
1. **8-Rung Scaling Ladder up to `p = 32771` (`31`-bit Prime `r = 1,084,907,867`) + OLS Log-Log Exponent Fits**: Extends Round 4's `p = 16411` (`28`-bit `r`) ceiling to `p = 32771` (`cofactor = 1`, `|B|/sqrt(r) = 0.018 < 0.50`) with exact OLS log-log empirical FPM scaling exponents (`beta_vs_p`, `beta_vs_r`, `R^2`, 95% CI). [pcc:unverified]
2. **Branchless Sign-Split `+-1` Zero-Multiply CSR Delayed-Reduction `b = 4 / 8 / 16` Block Wiedemann (`R5-L1/L3`)**: Splits CSR rows into `+1`, `-1`, and heavy `(col, coeff)` slices (`99.7%..100.0%` unit entries across all 8 rungs), cutting per-pass `SpMV` `fmul` by `10.72x..10.99x` (`100%` vector parity) and driving `32x32` Beckermann-Labahn `b = 16` Matrix BM down to `49` sequential Krylov passes at `p = 32771` (`36.20x` fewer than scalar `b = 1`). [pcc:unverified]
3. **2-Hit `1LP` Collision-Graph Unimodular Pre-Contraction + Unit-Preferring Markowitz SGE (`R5-L2`)**: Contracts colliding `1LP` vertices at `0 fmul` before SGE (`55.6%..58.8%` immediate 2-core column drop, `1,409 -> 581` at `p = 32771`), shrinking reduced Wiedemann core width by `15.7%` vs Round-4 SGE (`434 -> 366`) and lowering end-to-end total FPM across all `8/8` rungs (`1.132x..1.299x` vs `Frozen-R4-BiGray-SGE-DelayedB4-IC`). [pcc:unverified]
4. **Dynamic `U1024`/`U2048` Order-Free (`r = None`) `K = 32` Multi-Target Descent (`R5-L4`)**: Scales Unimodular `+-1` `Z`-SGE + CRT rational reconstruction to `31`-bit `r` at `p = 32771` (`U2048`, up to 60 CRT primes) and amortizes `K = 32` targets up to `28.75x` known-order (`56,374 FPM/target`) and `31.93x` order-free (`4,442,014 FPM/target`) at `p = 16411` with `0` walk steps. [pcc:unverified]

## Crate Layout
- `src/field.rs` — `F_p` / `Z/rZ` counted arithmetic, const-generic `BigUint<W>` (`U1024`, `U2048`) multi-prime CRT rational reconstruction, and OLS log-log exponent regression.
- `src/invariants.rs` — Ordinary non-special genus-2 curve validator (`j != 0, 1728`, `Aut = {+-1}`, Cartier-Manin rank `2`, non-anomalous, MOV `k > 12`) and exact Weil `#J(C_2)(F_p)` order finder.
- `src/curve.rs` — Explicit affine Harley arithmetic on `Jac(C_2)(F_p)` and Mumford representation.
- `src/pellet_ntt.rs` — Zero-Frobenius Pellet-Stickelberger discriminant-parity oracle and Samuelson-Berkowitz subresultant.
- `src/bigray_even_sieve.rs` — 2D Bi-Gray Split-Even `Y^2 = F_6(X)` Padé norm relation harvester (`0` walk steps).
- `src/tree_descent.rs` — 2-level algebraic `L(4 D_inf)`/`1LP` zero-walk target descent.
- `src/linalg.rs` — `SignSplitCsrMatrix`, `R5TwoHit1LpContractMarkowitzSge`, `b = 1/4/8/16` delayed-reduction Block Wiedemann, and `U1024`/`U2048` Order-Free CRT certifier.
- `src/solver.rs` — Coordinate-only single-target (`6` arms), multi-target (`K = 1..32`), and 5-way identical-matrix LA ablation drivers.
- `src/lib.rs` — Public `solve` / `solve_multi_target` API and `14` unit/e2e/control/replay tests.
- `src/bin/r5_g2_campaign.rs` — Reproducible 8-rung JSON receipt emitter (`receipts/r5_g2_campaign.json`).

## Reproducibility Commands
```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r5-g2
export TMPDIR=/Volumes/SSD990-2/tmp-r5

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check src/*.rs src/bin/*.rs
/Users/adamburan/.cargo/bin/cargo clippy --all-targets --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 -- -D warnings
/Users/adamburan/.cargo/bin/cargo test --release --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0
/Volumes/SSD990-2/cargo-target-r5-g2/release/r5_g2_campaign --out receipts/r5_g2_campaign.json
```

See [PROTOCOL.md](PROTOCOL.md) for gates and [RESULTS.md](RESULTS.md) for complete receipt tables. [pcc:unverified]
