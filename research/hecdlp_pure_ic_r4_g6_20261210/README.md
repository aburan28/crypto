# Round-4 Pure-IC Genus-6 Point Splitting and HECDLP (`hecdlp_pure_ic_r4_g6_20261210`)

Standalone zero-dependency pure-Rust (`edition = "2021"`, empty `[dependencies]`) Round-4 research crate advancing pure index calculus (IC-vs-IC) on general asymmetric ordinary non-special genus-6 hyperelliptic Jacobians `Jac(C_6)` and non-special polynomial-cubic `(2^6)`-isogeny 4-nodal plane sextics `Phi_6 : Jac(C_6) -> J(D'_6)` (`d(6) = 6`) over prime fields `F_p`, evaluated strictly head-to-head against frozen Round-3 (`PR #7590`) and Round-2 (`PR #7420`) champions. All empirical findings in this crate carry standing `[pcc:unverified]`. [pcc:unverified]

## 1. Hard Scientific and Non-Special Curve Guards

1. **Strictly General Ordinary Non-Special Curves Only**: Every hyperelliptic curve `C_6 : y^2 = f_{13}(x)` is validated by `assert_ordinary_general_g6` (`src/curve.rs`) for squarefreeness, asymmetric depressed monic degree-13 structure (`Aut(C_6) = {+-1}`, rejecting `y^2 = x^{13} + a`, `y^2 = x^{13} + a x`, and extra-automorphism families), ordinary Cartier-Manin `p`-rank `6` (`det(M_CM) != 0 mod p`), non-anomalous order (`#J != p^6`, `r != p`), MOV embedding degree `k > 12`, and `|FB| / sqrt(r) in [0.000083, 0.088742] < 0.50`. Every `Phi_6` cubic cover `h(x) = x^3 + a x + b` enforces `assert_nonspecial_elliptic` (`4 a^3 + 27 b^2 != 0`, `a != 0` [`j != 0`], `b != 0` [`j != 1728`]). [pcc:unverified]
2. **Strictly Pure Index Calculus & Zero-Walk Algebraic Target Descent**: Zero generic collision-walk, baby-giant, kangaroo, distinguished-point, meet-in-the-middle, or subgroup-decomposition routines exist anywhere in `src/` (`0` matches under `grep -rn -iE 'pollard|bsgs|baby_step|giant_step|kangaroo|pohlig|mitm|\brho\b' src/`). Every Round-4 solver takes only public coordinates `(curve, d1, d2_or_targets, r_or_none, seed)`, performs zero-walk algebraic target decomposition (`descent_group_ops == 0`), and verifies `[d_hat] D_1 == D_2` directly on `Jac(C_6)`. [pcc:unverified]
3. **Cited KB & Prior-Round Lineage**:
   - `source:4b5890d7ce9410cf4c1f9a5b264e617d` (linear Gaudry/Diem factor bases and orbit quotients).
   - `source:7941c3f458dce0001ddcd14423fa8e84` (index calculus on hyperelliptic Jacobians with effective endomorphisms).
   - `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao first-fall-degree audit and degree bookkeeping).
   - `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare-factor embedding order-inflation floor).
   - Merged prior rounds: Round 1 (`research/hecdlp_point_splitting_g6_20261204/`, `PR #6928`), Round 2 (`research/hecdlp_pure_ic_r2_g6_20261208/`, `PR #7420`), Round 3 (`research/hecdlp_pure_ic_r3_g6_20261209/`, `PR #7590`), and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (Theorems 3–5).

## 2. Crate Layout

- `src/field.rs`: Exact `OpCounter` (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10 * finv`, `group_ops`, `la_fmul`, `la_mods`), deterministic `Rng64`, zero-`fmul` integer Jacobi symbol `jacobi_u64`, and 256-bit delayed-reduction accumulator `U256Acc`.
- `src/curve.rs`: General ordinary `HypCurve6`, Cantor `Jac(C_6)` arithmetic, Cartier-Manin `6 x 6` Hasse-Witt rank oracle, `SplitEvenModel6` (`Y^2 = F_{14}(X)`), and Half-GCD Padé degree-`<= 6` norm extraction.
- `src/kedlaya.rs`: Pure-Rust Kedlaya Monsky-Washnitzer `p`-adic cohomology point counter certifying exact `u128` `#J(C_6)(F_p)` up to 60-bit group orders (`1,002,719,713,829,403,040` at `p = 997`). [pcc:unverified]
- `src/poly.rs`: **`R4-L1a`** symmetric monic squaring (`d(d+1)/2` muls), division-free (`0 finv`) pseudo-remainder subresultant Pellet-Stickelberger discriminant-parity oracle (`deg 2..6`), fixed-`p` 3-bit sliding-window addition-chain Frobenius (`AdditionChainFrob`), and `SubproductTreeKaratsuba`. [pcc:unverified]
- `src/ntt.rs`: **`R4-L1b`** cold-charged `NttPlanR4` (precomputed twiddles, automatic 2-prime/3-prime Garner CRT over `{998244353, 1004535809, 167772161}`, cyclic Bernstein-Harvey Newton-reciprocal division reusing `NTT(g)`) and `SubproductTreeNttR4`. [pcc:unverified]
- `src/linalg.rs`: **`R4-L3b` & `R4-L4a/b`** Cavallar column-degree Markowitz SGE (`sge_markowitz_mod_r`) with exact reverse back-substitution, strictly unimodular `+-1` Markowitz SGE over `Z` (`sge_markowitz_unimodular_z`), `CsrDelayedMatrix` row-wise `U256Acc` delayed modular reduction, const-generic `8 x 8` and `16 x 16` Beckermann-Labahn `sigma`-basis Matrix Berlekamp-Massey (`b = 4` and `b = 8`), and Order-Free (`r = None`) multi-prime CRT order recovery. [pcc:unverified]
- `src/phi6.rs`: **`R4-L2`** universal Riemann-Hurwitz 4-node locus `N_x(x) = gcd(D_y, D_y')` (`deg 4`), 4-node conic pencil `C_0 + t C_1 = 0` (`deg 6 -> deg 3`) with precomputed reduced resultant `R(x; t) = Res_y(C_t, F) / N_x^2` and Pellet `deg 3` prefilter, 3-node conic pencils, 1-node `deg 4` lines, pointed `deg 5` lines, and zero-walk `S_Phi` arithmetic-progression target descent (`C_offset` gauge cancellation, `descent_group_ops == 0`). [pcc:unverified]
- `src/solvers.rs`: **`R4-L3` & `R4-L4`** 2D Bi-Gray split-even `Y^2 = F_{14}(X)` sieve with `O(1)` division-free barycentric Vieta `0LP/1LP/2LP` cofactor extraction (`0` polynomial interpolations/divisions, `0 finv`), 5-way identical-matrix LA ablation, zero-walk `Jac(C_6)` tree descent, and Order-Free (`r = None`) Unimodular-SGE multi-target (`K in {1, 4, 16, 32}`) solver. [pcc:unverified]
- `src/bin/r4_g6_campaign.rs`: Deterministic timestamp-free campaign runner with `--out <path>` flag and disjoint `solve_accounting` emitter (`receipts/r4_genus6_campaign.json`, `40,771` bytes). [pcc:unverified]

## 3. Reproducible Verification Commands

Always direct Cargo build artifacts and temp files to `/Volumes/SSD990-2` to preserve disk headroom:

```bash
export CARGO_TARGET_DIR=/Volumes/SSD990-2/cargo-target-r4-g6
export TMPDIR=/Volumes/SSD990-2/tmp-r4
mkdir -p "$TMPDIR"

/Users/adamburan/.cargo/bin/rustfmt --edition 2021 --check \
  research/hecdlp_pure_ic_r4_g6_20261210/src/*.rs \
  research/hecdlp_pure_ic_r4_g6_20261210/src/bin/*.rs

/Users/adamburan/.cargo/bin/cargo clippy --all-targets \
  --manifest-path research/hecdlp_pure_ic_r4_g6_20261210/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- -D warnings

/Users/adamburan/.cargo/bin/cargo test --release \
  --manifest-path research/hecdlp_pure_ic_r4_g6_20261210/Cargo.toml \
  --jobs 2 --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0

/Users/adamburan/.cargo/bin/cargo run --release \
  --manifest-path research/hecdlp_pure_ic_r4_g6_20261210/Cargo.toml \
  --bin r4_g6_campaign --jobs 2 \
  --config profile.test.debug=0 --config profile.dev.debug=0 --config profile.release.debug=0 \
  -- --out /Volumes/SSD990-2/tmp-r4/verify_r4_g6.json

cmp -s research/hecdlp_pure_ic_r4_g6_20261210/receipts/r4_genus6_campaign.json \
  /Volumes/SSD990-2/tmp-r4/verify_r4_g6.json
rm -f /Volumes/SSD990-2/tmp-r4/verify_r4_g6.json
```

## 4. Headline Summary (`receipts/r4_genus6_campaign.json`)

- **Disjoint Solve Ledger**: `224 / 224` verified coordinate-only `[d_hat] D_1 == D_2` recoveries (`52` known-order + `159` order-free + `13` control [`9` paired A/A + `4` replay]) + `24` non-DLP benchmark runs, `0` failures, and `0` group-walk steps on every Round-4 solver. [pcc:unverified]
- **`R4-L2` (`Phi_6` 4-Node Conic Pencil `deg 6 -> 3` + Markowitz SGE + Delayed `b = 8` BW + Zero-Walk `S_Phi` Descent) Overtakes Hyperelliptic `OddGray` End-to-End**: Beats `Frozen-R3-Phi6` across **4/4** rungs `p in {251, 509, 733, 997}` (`3.0573x`, `1.9248x`, `2.2807x`, `2.3612x`) and crosses **below** hyperelliptic `Frozen-R2-OddGrayCodeSieve-IC` end-to-end on `p = 509` (`14,622,858` vs `17,971,659` FPM, `1.2290x`), `p = 733` (`20,604,202` vs `32,139,364` FPM, `1.5598x`), and `p = 997` (`60`-bit `#J = 1,002,719,713,829,403,040`: `32,312,827` vs `51,312,753` FPM, `1.5880x`), plus `8,768,376` FPM on the 4-rational-node `p = 251` showcase (`sge 276 -> 212`, `0` descent group ops). [pcc:unverified]
- **`R4-L3` (2D Bi-Gray Split-Even Sieve + `O(1)` Barycentric Vieta `0LP/1LP/2LP`)**: Beats both `Frozen-R2-OddGrayCodeSieve-IC` (`4.5958x`, `2.8590x`, `2.2316x`) and `Frozen-R3-FusedGrayPade6` (`1.7062x`, `2.8719x`, `3.1810x`) across **3/3** general ordinary rungs `p in {73, 131, 251}` (`0.0382..0.0684 fmul/FB`, `0` descent group ops). [pcc:unverified]
- **`R4-L1` (`0 finv` Pellet-Stickelberger + Scaled 2/3-Prime Cyclic-Newton NTT)**: `12/12` `deg 3..6` Pellet cells (`100%` parity, `46.9%..53.5%` rejection, `1.2804x..1.7167x` speedup); `9/9` scaled NTT cells (`9,216/9,216` 5-way parity) beat both `Frozen-R3-NTT` (`1.8262x..1.9739x`) and `Karatsuba-RemTree` (`1.4134x..2.2803x`). [pcc:unverified]
- **`R4-L4` (CSR Delayed-Reduction `b = 8` BW + Order-Free `r = None` `K = 32` Multi-Target)**: `100%` 5-way nullvector proportionality across `p in {73, 131, 251}`, cutting `SpMV` passes `4.5000x..6.4839x` vs `Scalar b=1` (`402 -> 62` at `p = 251`) and LA FPM `2.3058x..2.6111x` (`b = 8`) / `5.4189x..5.6876x` (`Delayed b = 4`) vs `Frozen-R3 b=4`; Order-Free (`r = None`) recovers exact `r` and `159/159` targets across `p in {29, 31, 37}`, `K in {1, 4, 16, 32}` (`26.4329x..29.8619x` per-target amortization at `K = 32`). [pcc:unverified]
