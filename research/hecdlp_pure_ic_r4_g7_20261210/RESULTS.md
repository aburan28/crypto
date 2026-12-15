# Round-4 Genus-7 Pure Index Calculus Results

All figures below match `receipts/r4_genus7_campaign.json` verbatim (`cargo run --release --bin r4_g7_campaign`) on strictly ordinary general asymmetric genus-7 curves (`Cartier-Manin rank = 7`, zero non-IC code, zero group walks) [pcc:unverified].

## Disjoint Solve Accounting (`solve_accounting`)

- **Disjoint known-order solves**: `17` (`5` Kedlaya multi-rung E2E + `12` head-to-head across `4` arms x `3` seeds at `p = 41`) [pcc:unverified].
- **Disjoint order-free solves**: `55` (`53` across `K = 1 + 4 + 16 + 32` on `Jac(C_7)(F_{17})` with `r = None` + `2` live coordinate-only `KmJacobian7` DLPs on `J(D'_7)(F_{127})`) [pcc:unverified].
- **Disjoint control solves**: `8` (`6` A/A paired-seed + `2` bitwise replay) [pcc:unverified].
- **Total disjoint DLP solves**: `80` (`30` non-DLP benchmark runs) [pcc:unverified].

## 1. R4-L1: Division-Free Pellet–Stickelberger Prefilter & Scaled 2-Prime NTT Remainder Tree

On `1024` mixed random `Jac(C_7)(F_p)` divisors (`sample_mixed_random_divisor`), division-free Pellet–Stickelberger (`0 fmul` binary Jacobi + subresultant discriminant) rejects `47.2%`–`48.3%` before Frobenius, and 2-prime NTT beats Schoolbook across all three scaled primes at `M = 1024` with `100%` parity and `1 mul = 1 fmul` accounting [pcc:unverified].

| `p` | `|FB_1|` | Pellet Rejected (`/ 1024`) | Pellet FPM | `M = 256` SB / NTT | `M = 512` SB / NTT | `M = 1024` SB / NTT | `M = 1024` NTT vs SB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1009` | `505` | `495` (`48.3%`) | `99,167` | `10,087,529` / `20,092,987` (`0.502x`) | `16,477,835` / `20,737,243` (`0.795x`) | `29,269,185` / `21,427,238` | `1.366x` (`22/22` parity) |
| `2053` | `1045` | `487` (`47.6%`) | `99,278` | `13,970,685` / `27,892,570` (`0.501x`) | `20,378,885` / `28,536,828` (`0.714x`) | `33,195,285` / `29,226,825` | `1.136x` (`28/28` parity) |
| `4099` | `2080` | `483` (`47.2%`) | `99,299` | `21,392,897` / `34,930,330` (`0.612x`) | `27,810,049` / `35,574,588` (`0.782x`) | `40,644,353` / `36,264,585` | `1.121x` (`24/24` parity) |

## 2. R4-L2: 8-Node Adjoint Cubic Pencil (`deg 7 -> deg 5 -> deg 4`) & Live Coordinate-Only `KmJacobian7` DLP

At `p = 127`, `solve_km_jacobian7_dlp` harvests a full-rank `119`-dimensional (`m_eval - 1 = 119`) Bezout-exact `Pic^0(D'_7)` integer relation basis from 8-node adjoint cubics, node-anchored lines, 7-node cubics, canonical 8-node adjoint quartics `W_4 = H^0(O(4) - sum N_k)`, and `V_1 = H^0(D_0)`, decomposes `D_1` and `D_2` coordinate-only via 11-point 2D-pencil interpolation (`19` exact smooth zeros), and solves `2/2` live unknown-order targets (`d in {19, 37}`) via 6-prime (`366`-bit) Garner CRT (`km_recovered_ord_mult = 852865943330263930197640592265397319`, `3,622,814,337` FPM) [pcc:unverified].

| `p` | `R3` Node-Line FPM/Rel (`hits`) | `R4` Adjoint Cubic FPM/Rel (`deg 5` / `4hit`) | `KmJacobian7` Verified | Live `KmJacobian7` DLPs (`Pic^0` Rank) |
|---:|---:|---:|---:|---:|
| `31` | `228.00` (`6`) | `0.00` (`0` / `1`) | `false` | `0` (`0`) |
| `47` | `1,704.00` (`1`) | `0.00` (`0` / `0`) | `false` | `0` (`0`) |
| `61` | `0.00` (`0`) | `0.00` (`0` / `1`) | `false` | `0` (`0`) |
| `89` | `735.00` (`4`) | `1,051.67` (`3` / `0`) | `false` | `0` (`0`) |
| `127` | `376.00` (`12`) | `5,037.00` (`1` / `1`) | `true` | `2/2` (`119`, `3,622,814,337` FPM) |

## 3. R4-L3 & R4-L4: Zero-Walk Kedlaya Ladder, Markowitz SGE + Beckermann–Labahn Delayed BW, & Order-Free `K = 32`

- **Kedlaya multi-rung zero-walk live E2E (`p in {17, 23, 31, 41, 53}`)**: `5/5` solved via 8-tuple polynomial reduction + deterministic FB-tree target descent (`p = 17, #J = 622220606, r = 12637`: `13,110,940` FPM; `p = 23, #J = 4212521840, r = 52656523`: `20,642,570` FPM; `p = 31, #J = 41447964029, r = 24510919`: `6,578,941` FPM; `p = 41, #J = 268627007344, r = 482767`: `11,255,716` FPM; `p = 53, #J = 1296614859400, r = 44887`: `25,478,409` FPM) [pcc:unverified].
- **Markowitz SGE + Split-Incidence CSR Delayed-Reduction BW on real `Jac(C_7)(F_{41})` 2-core**: compresses `111 -> 32` columns (`71.2%` shrink, `79` columns eliminated), cutting sequential `SpMV` passes from `28` to `25` and reducing linear-algebra cost `2.717x` from `173,237` FPM (Frozen-R3 BW `b = 4`) to `63,751` FPM (`< 78,024` FPM, pure Beckermann–Labahn Matrix BM with zero Gaussian fallback; adaptive `b = 8` path directly asserted at `n = 64` in `test_06`) [pcc:unverified].
- **Head-to-head at `p = 41` (`r = 482767`, `3` seeds each, `12/12` solved)**: `R4-L4-Markowitz-DelayedBW-D4` ranks `#1` at `11,145,774` median total FPM (`91,068` LA FPM, `2.928x` lower LA FPM than `R3-L4`), ahead of `R2-L4-BoundedDcap-3` (`11,306,547` total / `251,556` LA), `R3-L4-BlockWiedemann-b4-D3` (`11,321,276` total / `266,617` LA), and `R4-L3-2D-BiGray-SplitEvenSieve` (`27,871,306` total / `29,495` LA) [pcc:unverified].
- **Zero-Walk Order-Free (`r = None`) Multi-Target Unimodular-SGE CRT on `Jac(C_7)(F_{17})` (`53/53` solved)**: `K = 1` (`126,437,565.00` FPM/target, `cold_basis_fpm = 125,920,126`), `K = 4` (`31,843,404.25` FPM/target, `3.971x`), `K = 16` (`8,315,377.00` FPM/target, `15.205x`), and `K = 32` (`4,308,242.34` FPM/target, `137,863,755` total FPM, `29.348x` per-target amortization) [pcc:unverified].

## 4. Controls & Reproducibility

- **Same-curve / same-target paired-seed A/A (`p = 41`, `3` seeds)**: `ratio_a_over_b = 0.8965` [pcc:unverified].
- **Negative controls**: `6/6` cleanly rejected [pcc:unverified].
- **Deterministic replay**: `0`-byte bitwise `--out` replay diff (`deterministic_replay_exact = true`) [pcc:unverified].
