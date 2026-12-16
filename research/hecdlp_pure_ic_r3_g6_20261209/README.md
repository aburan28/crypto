# Round-3 Pure Index Calculus Frontier on General Ordinary Genus-6 Curves (`g = 6`, PR `#7590`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) benchmark and solver crate for strictly pure index-calculus (IC-vs-IC) hyperelliptic curve discrete logarithm (`HECDLP`) on general asymmetric ordinary non-special genus-6 Jacobians `Jac(C_6)` and non-special polynomial-cubic `Phi_6` 4-nodal plane sextics `D'_6` over prime fields `F_p`.

## Scope & Mandatory Rules

- **Strictly General Ordinary Non-Special Curves Only**: Every hyperelliptic curve `C_6 : y^2 = f_{13}(x)` is checked by `assert_ordinary_general_g6` for squarefreeness, asymmetric non-isotrivial depressed coefficients (`Aut(C_6) = {+-1}` — excluding `x^{13} + a` and `x^{13} + a x`), ordinary Cartier-Manin `p`-rank `6`, non-anomalous group order (`#J != p^6`, `r != p`), and embedding degree `> 12`. Every `Phi_6` cover `h(x) = x^3 + a x + b` is checked by `assert_nonspecial_elliptic` (`Delta != 0`, `a != 0` [`j != 0`], `b != 0` [`j != 1728`]).
- **Strictly Pure Index Calculus Only (IC-vs-IC)**: Zero generic collision-walk, baby-giant, kangaroo, meet-in-the-middle, or subgroup-splitting routines exist anywhere in `src/` (`0` matches under `grep -rn -iE 'pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b' src/`). Exact `u128` Jacobian orders `#J(C_6)(F_p)` are computed purely algebraically via Kedlaya `p`-adic cohomology (`src/kedlaya.rs`), or bypassed entirely by `R3-L4` Order-Free Multi-Prime CRT (`r = None`).
- **Coordinate-Only APIs & Honest Accounting**: Every solver takes only public coordinates `(curve, d1, d2_or_targets, r_or_none, seed)` with zero access to the secret scalar, checks `|FB| < 0.5 * sqrt(r)`, verifies `[d_hat] D_1 == D_2` directly on `Jac(C_6)`, and charges every cold setup, NTT butterfly, twiddle, CRT reconstruction, Newton-reciprocal multiply, sieve op, 2-core contraction, Krylov `SpMV`, Matrix Berlekamp-Massey step, and descent step honestly in `FPM = fmul + fsqr + 10 * finv`. [pcc:unverified]

## Prior Art & KB Receipts

- `source:4b5890d7ce9410cf4c1f9a5b264e617d`: Linear Gaudry/Diem factor bases and Frobenius-orbit quotients.
- `source:7941c3f458dce0001ddcd14423fa8e84`: Index calculus on hyperelliptic Jacobians with effective endomorphisms.
- `source:4daa0de1a067796c4272d7d48ddb30f4`: Nagao first-fall-degree audit and explicit algebraic degree bookkeeping.
- `source:0550a958dcd2a68327a2ef3fb26ad575`: Cross-genus Poincare-factor embedding order-inflation floor.
- Prior merged rounds: Round 1 (`research/hecdlp_point_splitting_g6_20261204/`, PR `#6928` / `crypto#7208..#7314`) and Round 2 (`research/hecdlp_pure_ic_r2_g6_20261208/`, PR `#7420` / `crypto#7436..#7443`), plus `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5).

## Crate Layout

- `src/field.rs`: Prime-field arithmetic over `F_p`, `u128` modular arithmetic modulo `r`, deterministic `Rng64`, and exact `OpCounter`.
- `src/poly.rs`: Dense `F_p[x]` polynomial arithmetic, Frobenius `x^p mod u`, Berlekamp `6 x 6` kernel splitting, and Cantor-Zassenhaus fallback.
- `src/curve.rs`: General ordinary `Jac(C_6)` Cantor arithmetic, Cartier-Manin rank-6 check, non-special guards, and split-even `Y^2 = F_{14}(X)` birational isomorphism.
- `src/kedlaya.rs`: Pure-algebraic Kedlaya Monsky-Washnitzer `p`-adic cohomology computing exact `u128` `#J(C_6)(F_p)` up to 60-bit orders (`p = 997`).
- `src/ntt.rs`: **`R3-L1`** 2-prime NTT (`998,244,353` & `1,004,535,809`, `u128` CRT -> `mod p`), Newton power-series reciprocal `poly_div_rem_ntt`, and `SubproductTreeNtt` vs `SubproductTreeSchoolbook`.
- `src/linalg.rs`: `GainGraph2Lp`, `D_cap` 2-core contraction, scalar Wiedemann, **`R3-L4`** Coppersmith Block Wiedemann (`b = 4`) with iterative Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey over `F_r^{4 x 4}[x]`, and Order-Free CRT kernel recovery.
- `src/solvers.rs`: Frozen Round-2 baselines (`Frozen-R2-SplitEvenPade-IC`, `Frozen-R2-OddGrayCodeSieve-IC`), **`R3-L1`** NTT crossover & remainder-tree solver, **`R3-L2`** fused split-even `deg <= 6` Gray-code Padé norm sieve, and **`R3-L4`** Block Wiedemann benchmark & Order-Free multi-target (`K in {1, 4, 16}`) descent.
- `src/phi6.rs`: **`R3-L3`** exact `O(p)` rational-node finder (`gcd_Y(F, F_Y)` + Hessian check), node-anchored (`deg 6 -> deg 4`) & pointed-line (`deg 6 -> deg 5`) `1 fmul/pt` bucket sieve, sub-threshold node-anchored adjoint conic pencil (`2H - D_N`), `S_Phi` algebraic target pushforward, and verbatim `Frozen-R2-Phi6-ChordScan` baseline.
- `src/bin/r3_g6_campaign.rs`: Five-suite campaign runner emitting strictly deterministic timestamp-free JSON via `--out <path>`.
- `receipts/r3_genus6_campaign.json`: Full deterministic campaign receipt (`259` verified coordinate-only recoveries). [pcc:unverified]

## Headline Results (`receipts/r3_genus6_campaign.json`, `259/259` Verified)

- **`R3-L1` (2-Prime NTT + Newton-Reciprocal Remainder Tree)**: `100%` (`16/16` cells, `8,192` candidate splits) exact classification parity across `p in {101, 251, 509, 997}`, `M in {16, 64, 256, 512}`. Under honest auxiliary-prime `1 mul = 1 fmul` charging, NTT beats `Frozen-R2-Schoolbook-RemTree` by `1.0757x..3.6440x` at `M in {64, 256, 512}` (`p = 101, 251`), `1.1808x..1.8966x` at `M in {256, 512}` (`p = 509`), and `1.1998x` at `M = 512` (`p = 997`), while honestly trailing direct degree-6 `Frozen-R2-Frobenius-Quad2LP` (`0.0515x..0.7039x`) at `|FB| <= 525`. [pcc:unverified]
- **`R3-L2` (Fused Split-Even `deg <= 6` Gray-Code Padé Norm Sieve)**: Achieves `0` inner-loop `fmul` (`0.2357..0.2703` amortized `fmul/FB` including setup), beats Round-2 champion `Frozen-R2-OddGrayCodeSieve-IC` on `4/5` rungs (`2.5886x` at `p = 53`, `2.0765x` at `p = 67`, `2.3927x` at `p = 79`, `1.2173x` at `p = 101`) and ties within `0.22%` at `p = 131` (`4,138,144` vs `4,129,209` FPM, `0.9978x`), while outperforming `Frozen-R2-SplitEvenPade-IC` across all `5/5` rungs by `2.4928x..5.6005x`. [pcc:unverified]
- **`R3-L3` (Node-Anchored `deg 6 -> deg 4` & Pointed-Line `deg 6 -> deg 5` `Phi_6` Plane-Sextic Sieve)**: Clears Round 2's `p = 720` straight-line starvation barrier at both `p = 251` (`30,123,366` median FPM) and `p = 509` (`30,335,644` median FPM, beating `R3-L2` `32,255,318`), cuts `Phi_6` relation-harvesting FPM on `p in {733, 853, 997}` by `812.16x..929.63x` vs `Frozen-R2-Phi6-ChordScan` (`249,227,371 -> 268,094` FPM at 60-bit `#J` `p = 997`, `0.38%` of E2E cost), cuts paired seed-1 total E2E FPM by `3.56x..4.06x` (median `3.70x..4.36x` vs seed-1 chord scan) and `SpMV` passes by `3.90x..3.95x`, and narrows the E2E ratio vs `Frozen-R2-OddGrayCodeSieve-IC` from Round 2's `3.62x` down to `1.36x` (`69,838,552` vs `51,208,287` FPM) at `p = 997`. [pcc:unverified]
- **`R3-L4` (Block Wiedemann `b = 4` & Order-Free `r = None` Multi-Target `K in {1, 4, 16}`)**: Cuts sequential `SpMV` passes `2.8286x..3.3529x` on identical `D_cap = 3` Suite-2 `Jac(C_6)` matrices (`5/5` exact proportionality; honest sequential LA FPM ratio `0.7339x..0.9120x` rising monotonically with dimension, reaching `3.90x..3.95x` pass reduction on `Phi_6` matrices), and recovers exact prime `r` plus `126/126` targets across `p in {29, 31, 37}` with `9.56x..11.09x` per-target cost amortization at `K = 16`. [pcc:unverified]

## Reproduction Commands

```bash
CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g6 /Users/adamburan/.cargo/bin/cargo test --release \
  --manifest-path /Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

CARGO_TARGET_DIR=/Volumes/SSD990/cargo-target-r3-g6 /Users/adamburan/.cargo/bin/cargo run --release \
  --manifest-path /Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/Cargo.toml \
  --bin r3_g6_campaign --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out /Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/receipts/r3_genus6_campaign.json
```

See [PROTOCOL.md](file:///Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/PROTOCOL.md) for preregistered controls and [RESULTS.md](file:///Volumes/SSD990/hecdlp-g6/research/hecdlp_pure_ic_r3_g6_20261209/RESULTS.md) for full tables and error/negative-crossover analysis.
