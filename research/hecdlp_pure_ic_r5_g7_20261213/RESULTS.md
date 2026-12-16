# Round-5 Genus-7 Pure Index Calculus Results

All figures below match `receipts/r5_g7_campaign.json` verbatim (`cargo run --release --bin r5_g7_campaign`, `36.2s` wall clock) on strictly ordinary general asymmetric genus-7 curves (`Cartier-Manin rank = 7`, `#![forbid(unsafe_code)]`, zero non-IC code, zero group walks) [pcc:unverified].

## Disjoint Solve Accounting (`solve_accounting`)

- **Disjoint known-order solves**: `21` (`4` live Known-Order `FastKmJac7` `J(D'_7)` across `p in {89, 107, 127, 149}` + `5` Kedlaya `Jac(C_7)` `p in {17, 23, 31, 41, 53}` + `12` `p = 41` head-to-head) [pcc:unverified].
- **Disjoint order-free solves**: `58` (`4` live Order-Free `FastKmJac7` `J(D'_7)` across `p in {89, 107, 127, 149}` + `1` Frozen-R4 `KmJacobian7` `p = 127` baseline + `53` across `K = 1 + 4 + 16 + 32` on `Jac(C_7)(F_{17})`) [pcc:unverified].
- **Disjoint control solves**: `8` (`6` paired-seed A/A + `2` bitwise replay) [pcc:unverified].
- **Total disjoint DLP solves**: `87` (`17` non-DLP benchmark runs) [pcc:unverified].

## 1. R5-L2a: Minimal-Degree `d_0 = 15 = 2g + 1` Pre-Factored Kamal–Khuri–Makdisi `FastKmJac7` Multi-Prime `J(D'_7)` DLP Ladder

Shrinking base divisor degree from `d_0 = 19` (`dim = (13, 32, 51)`, `m_eval = 120`) to minimal `d_0 = 15` (`dim = (9, 24, 39)`, `m_eval = 80`), pre-factoring static `v2_pivs` / `v2_free` / `v3_pivs`, and dividing out the primitive cofactor lattice index `g_cof = gcd_c |adj(A)[0, c]|` solves **`8/8` live coordinate-only `FastKmJac7` DLPs** (4 Order-Free + 4 Known-Order) across `p in {89, 107, 127, 149}` while recovering exact `44..50`-bit `#J(D'_7)(F_p)` orders (`r5_l2_fast_km_beta_p = -0.1580`) [pcc:unverified].

| `p` | `dims` / `m_eval` | `Pic^0` Rank | Single `add` FPM | Order-Free DLP FPM | Known-Order DLP FPM | Exact Recovered `#J(D'_7)` Order | `2`-Hit / `deg 3` / Pellet Rej |
|---:|---|---:|---:|---:|---:|---:|---:|
| `89` | `[9, 24, 39]` / `80` | `86` | `243,453` | `95,488,222` | `82,933,874` | `17,018,855,523,998` | `19` / `15` / `7` |
| `107` | `[9, 24, 39]` / `80` | `109` | `241,602` | `67,460,333` | `141,314,244` | `91,434,858,607,494` | `30` / `28` / `8` |
| `127` | `[9, 24, 39]` / `80` | `135` | `239,451` | `66,529,191` | `69,179,207` | `628,178,208,985,523` | `38` / `34` / `11` |
| `149` | `[9, 24, 39]` / `80` | `139` | `233,125` | `88,966,521` | `48,207,204` | `838,584,391,384,486` | `38` / `0` / `0` |

### Direct Head-to-Head on Exact Same 8-Nodal Septic `D'_7 / F_{127}` (`r5_vs_r4_km_p127`)
- **Single `add` FPM**: `2,837,704` (Frozen-R4 `KmJacobian7`, `d_0 = 19, [13, 32, 51], m_eval = 120`) vs **`239,451`** (R5 `FastKmJac7`, `d_0 = 15, [9, 24, 39], m_eval = 80`) — **`11.851x` speedup** [pcc:unverified].
- **Cold Order-Free Live DLP FPM**: `889,956,399` (Frozen-R4) vs **`66,529,191`** (R5 `FastKmJac7`) — **`13.377x` speedup** [pcc:unverified].
- **Cold Known-Order Live DLP FPM**: **`69,179,207`** (R5 `FastKmJac7`) — **`12.865x` speedup** vs Frozen-R4 Order-Free baseline (`48,207,204` at `p = 149`) [pcc:unverified].

## 2. R5-L1: Division-Free Pellet–Stickelberger & Scaled 2-Prime NTT (`M = 1024`, `1 mul = 1 fmul`)

| `p` | `|FB_1|` | Pellet Rejected (`/ 1024`) | Pellet FPM | `M = 1024` Hits (`100%` Parity) | Schoolbook FPM | 2-Prime NTT FPM | NTT vs SB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1009` | `505` | `510` (`49.8%`) | `99,179` | `23` | `29,270,513` | `21,438,902` | `1.365x` |
| `2053` | `1045` | `531` (`51.9%`) | `99,274` | `21` | `33,178,655` | `29,217,740` | `1.136x` |
| `4099` | `2080` | `539` (`52.6%`) | `99,300` | `31` | `40,643,734` | `36,290,943` | `1.120x` |

## 3. R5-L3 & R5-L4: Zero-Walk Kedlaya Ladder, Sign-Split `+-1` CSR Delayed `b = 4 / 8 / 16` BW, & `K = 32` Order-Free CRT

- **Zero-walk Kedlaya multi-rung live E2E (`p in {17, 23, 31, 41, 53}`, `r5_kedlaya_beta_p = 0.2244`)**: `5/5` solved (`p = 17, r = 12637`: `13,110,940` total / `33,186` LA; `p = 23, r = 52656523`: `20,642,570` / `41,571`; `p = 31, r = 24510919`: `6,578,941` / `62,541`; `p = 41, r = 482767`: `11,255,716` / `78,438`; `p = 53, r = 44887`: `25,478,409` / `109,496` FPM) [pcc:unverified].
- **Head-to-head at `p = 41` (`3` seeds each, `12/12` solved)**: `R4-L4-Markowitz-DelayedBW-D4` ranks `#1` at `10,762,489` median total FPM (`82,073` LA FPM, `2.513x` lower LA than `R3-L4`), ahead of `R3-L4-BlockWiedemann-b4-D3` (`10,886,620` / `206,278`), `R2-L4-BoundedDcap-3` (`10,891,441` / `210,846`), and `R4-L3-2D-BiGray-SplitEvenSieve` (`29,814,476` / `30,678`) [pcc:unverified].
- **Real `Jac(C_7)(F_{41})` 2-core Markowitz SGE & Adaptive `b = 8 / 16` Sign-Split CSR Delayed BW**: compresses `111 -> 32` cols (`71.2%` shrink, `79` eliminated) and cuts LA `2.717x` (`173,237 -> 63,751` FPM, `28 -> 25` passes); adaptive `b = 8` (`ncols = 64`: `25` passes, `173,594` FPM) and `b = 16` (`ncols = 128`: `25` passes, `1,300,585` FPM) solve directly via pure Beckermann–Labahn Matrix BM (`0` Gaussian fallback) [pcc:unverified].
- **Zero-Walk Unimodular `Z`-SGE Order-Free (`r = None`) Multi-Target CRT (`Jac(C_7)(F_{17})`, `53/53` solved)**: `K = 1` (`126,437,565.00` FPM/target), `K = 4` (`31,843,404.25`), `K = 16` (`8,315,377.00`), and `K = 32` (`4,308,242.34` FPM/target, `137,863,755` total, `29.348x` amortization) [pcc:unverified].

## 4. Controls & Reproducibility

- **Same-curve / same-target paired-seed A/A (`p = 41`, `3` seeds)**: `ratio_a_over_b = 0.8965` [pcc:unverified].
- **Negative controls**: `6/6` cleanly rejected [pcc:unverified].
- **Deterministic replay**: `0`-byte bitwise `--out` replay diff (`deterministic_replay_exact = true`) [pcc:unverified].
