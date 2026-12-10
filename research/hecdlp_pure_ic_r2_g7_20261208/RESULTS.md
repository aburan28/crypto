# Round-2 Genus-7 Pure Index Calculus Results

All measurements below come verbatim from `receipts/r2_genus7_campaign.json` produced by `cargo run --release --bin r2_g7_campaign` on strictly ordinary general asymmetric genus-7 curves (`Cartier-Manin rank = 7`, `Aut(C_7) = {+-1}`, zero `j = 0, 1728`, zero `y^2 = x^{15} + a`, zero non-IC code) [pcc:unverified]. Exact group orders `#J(C_7)(F_p)` for live E2E HECDLP rungs are certified via pure-algebraic Kedlaya Monsky–Washnitzer `p`-adic cohomology (`src/kedlaya.rs`) [pcc:unverified].

## 1. Live Coordinate-Only E2E HECDLP Ladder (`p = 41`, `r = 482767`, `3` Seeds Each)

The six methods share one target at `p = 41`. Each method ran three times with different random seeds. The medians describe variation on that target.

Every run takes ONLY divisor coordinates `(D_1, D_2)` with zero access to the secret scalar `d` and verifies `[d_hat] D_1 == D_2` on `Jac(C_7)(F_{41})` [pcc:unverified].

| Pure-IC Arm | Seeds Verified | Median Total FPM | Median Relation FPM | Median LinAlg FPM | Median Relations |
|---|---:|---:|---:|---:|---:|
| `Frozen-R1-Quad2LP-IC` | `3/3` | `13,314,478` | `12,713,346` | `87,033` | `315` |
| `Frozen-R1-OddPencilSieve-IC` | `3/3` | `16,763,913` | `15,015,986` | `95,504` | `155` |
| `R2-L1-SplitEvenPadeSieve` | `3/3` | `27,979,303` | `25,576,028` | `91,460` | `154` |
| `R2-L2-BernsteinTree-M16` | `3/3` | `14,328,834` | `13,583,140` | `96,860` | `300` |
| `R2-L3-GrayCodeSieve` | `3/3` | `21,248,859` | `16,754,059` | `90,410` | `154` |
| `R2-L4-BoundedDcap-3` | `3/3` | `13,411,178` | `12,713,346` | `116,976` | `315` |

### Live Order-Free Multi-Prime CRT (`R2-L4-OrderFree-CRT`, `r_opt = None`, `p = 17`)

On the Kedlaya-certified ordinary general curve over `F_{17}`, `R2-L4-OrderFree-CRT` received `r_opt = None` (zero group order passed), collected `21` pure `0LP` integer relations, and recovered `[d_hat] D_1 == D_2` in `51,673,725` total FPM [pcc:unverified].

## 2. Real Harvested `Jac(C_7)(F_{41})` 2-Core Relation Matrix `D_cap` Sweep (`R2-L4`)

Sweeping `D_cap in {0, 2, 3, 4}` on a real harvested `Quad-2LP` 2-core matrix from `Jac(C_7)(F_{41})` (`87` 2-core LP columns, `648` raw nonzeros) [pcc:unverified]:

| `D_cap` | LP Cols Before | LP Cols After | Raw NNZ | Operator NNZ | LinAlg FPM | Speedup vs `D_cap=0` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `87` | `87` | `648` | `648` | `535,161` | `1.00x` |
| `2` | `87` | `17` | `648` | `428` | `132,506` | `4.04x` |
| `3` | `87` | `4` | `648` | `399` | `86,912` | `6.16x` |
| `4` | `87` | `1` | `648` | `401` | `78,862` | `6.79x` |

Bounded-degree contraction (`D_cap = 3..4`) cuts Sparse Wiedemann linear-algebra FPM by `6.16x` to `6.79x` on real `Jac(C_7)` 2-core matrices while keeping operator nonzeros below raw nonzeros [pcc:unverified].

## 3. Multi-Prime Pure-IC Microbenchmarks (`p in {31, 47, 61, 89}`)

### R2-L1: Split Even-Model Puiseux + Padé Residual Norm (`Y^2 = F_{16}(X)`)

The exact principal-divisor identity `D_odd(u_ev) + D_odd(r_pade) + (9 + 2 deg(B) - deg(r_pade)) [P_{x0}] == 0` holds identically on `Jac(C_7)` (verified in `test_03` and live `R2-L1-SplitEvenPadeSieve` E2E solves at `p = 41`) [pcc:unverified]. Across `200` random trials per rung (`40`-trial median FPM): `p = 31` (`28,234` FPM, setup `447`), `p = 47` (`29,559` FPM, setup `583`), `p = 61` (`32,038` FPM, setup `613`), `p = 89` (`33,218` FPM, setup `867`) [pcc:unverified].

### R2-L2: Bernstein Subproduct / Remainder-Tree Batch Oracle (`M in {8, 16, 32, 64}`) vs `Frozen-R1-Quad2LP-IC`

| `p` | `|FB_1|` | Tree Setup FPM | `Frozen-R1` (256 divs) | `M = 8` | `M = 16` | `M = 32` | `M = 64` | Hits Matched |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `31` | `19` | `153` | `100,064` | `94,253` | `137,927` | `224,166` | `395,322` | `8` |
| `47` | `27` | `327` | `111,419` | `112,195` | `158,424` | `249,468` | `433,312` | `10` |
| `61` | `36` | `561` | `120,248` | `126,994` | `173,478` | `265,606` | `451,144` | `7` |
| `89` | `53` | `1,262` | `129,637` | `158,167` | `206,127` | `300,399` | `492,022` | `6` |

At small primes (`p <= 89`), `M = 8` beats `Frozen-R1-Quad2LP-IC` at `p = 31` (`94,253` vs `100,064` FPM, `1.06x`), whereas quadratic schoolbook polynomial multiplication makes `M >= 16` slower than `Frozen-R1-Quad2LP-IC` (`0.63x` to `0.26x`), establishing a clean negative/crossover finding until NTT-scale `|FB|` is reached [pcc:unverified].

### R2-L3: Rank-1 Gray-Code Amortization & Brill–Noether 8-Nodal Plane Septic `Phi_7` Diem `2LP`

| `p` | Fresh Horner (32 swaps) | Gray-Code (32 swaps) | Gray Speedup | `Phi_7` Ordinary Nodes | Smooth FB | Lines Tested | Relations | FPM / Rel | Diem `Delta_alpha` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `31` | `4,256` | `3,922` | `1.09x` | `8` | `27` | `287` | `9` | `11,647.89` | `-0.114286` |
| `47` | `6,048` | `5,264` | `1.15x` | `8` | `33` | `467` | `5` | `35,581.80` | `-0.114286` |
| `61` | `8,064` | `6,732` | `1.20x` | `8` | `37` | `634` | `1` | `252,446.00` | `-0.114286` |
| `89` | `11,872` | `9,599` | `1.24x` | `8` | `59` | `1,378` | `7` | `86,179.29` | `-0.114286` |

Gray-code evaluation saves up to `1.24x` (`9,599` vs `11,872` FPM at `p = 89`) on the `u_fam(x_m)` evaluation step, while the first pure-Rust 8-nodal plane septic `Phi_7` (`p_g = C(6,2) - 8 = 7`, `Delta_alpha = -4/35 = -0.114286`) harvests real Diem `2LP` line-section relations across all four primes [pcc:unverified].

## 4. Controls & Reproducibility

- **Same-curve / same-target paired-seed A/A control (`p = 41`, `3` seeds each)**: `ratio_a_over_b = 1.1210` [pcc:unverified].
- **Negative controls**: `6/6` cleanly rejected (`j = 0`, `j = 1728`, isotrivial `y^2 = x^{15} + 3`, off-curve `D_2`, identity `D_1`, anomalous `r = p`) [pcc:unverified].
- **Deterministic replay**: bitwise exact (`o1.witness == o2.witness && o1.phase_ops == o2.phase_ops && o1.candidates_tested == o2.candidates_tested`) [pcc:unverified].
- **Prior art / KB receipts**: `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:0550a958dcd2a68327a2ef3fb26ad575`, Round-1 `crypto#6929` (merged in `crypto#7208..7314`) [pcc:unverified].
