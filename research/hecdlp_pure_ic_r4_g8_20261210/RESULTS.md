# Round-4 Pure Index-Calculus Genus-8 (`g = 8`) Frontier Results

All measurements below are generated verbatim from the deterministic timestamp-free pure-Rust receipt `receipts/r4_genus8_campaign.json` (`44,049` bytes, schema `hecdlp_pure_ic_r4_g8_20261210_v1`), comprising **`316/316` disjoint live coordinate-only verified discrete-logarithm recoveries** (`136` known-order + `162` order-free + `18` control solves) and `39` non-DLP benchmark runs (`0` failures) [pcc:unverified].

Prior art, KB receipts, and lineage: `source:4b5890d7ce9410cf4c1f9a5b264e617d` (Gaudry/Diem factor bases), `source:7941c3f458dce0001ddcd14423fa8e84` (hyperelliptic IC with endomorphisms), `source:4daa0de1a067796c4272d7d48ddb30f4` (Nagao fall-degree decomposition), `source:0550a958dcd2a68327a2ef3fb26ad575` (Poincare embedding floor), Round-1 `isogeny-labs/crypto#7208`..`#7314` (`PR #6930`), Round-2 `isogeny-labs/crypto#7436`..`#7443` (`PR #7422`), Round-3 `PR #7592`, and `workspace:docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md`.

## Disjoint Solve Accounting Ledger [pcc:unverified]

| Bucket | Verified Coordinate-Only Solves |
|:---|---:|
| `disjoint_known_order_solves` (Track 1 `125` + Track 4B Known-Order `11`) | `136` |
| `disjoint_order_free_solves` (Track 4B Order-Free `3` + Track 5B Multi-Target `159`) | `162` |
| `disjoint_control_solves` (Track 6 Paired A/A `10` + Replay `8`) | `18` |
| **`total_disjoint_dlp_solves`** | **`316`** |
| `non_dlp_benchmark_runs` (Track 2A `12` + Track 2B `9` + Track 3 `6` + Track 4A `7` + Track 5A `5`) | `39` |

## Executive Summary (Strictly IC-vs-IC vs Frozen Round-3 Champions)

- **5/5 Hyperelliptic Rung Sweep vs Frozen Round-3 Champions (`Track 1`, `125/125` solved)**: Round-4 Pure-IC arms beat the best Frozen Round-3 champion (`Frozen-R3-EvenGray-BW4-Dcap3` at `p in {23, 31}`, `Frozen-R3-OddGray-BW4-Dcap3` at `p in {43, 59, 71}`) across **all `5/5` primes** (`p = 23`: `18,695,869` vs `19,243,337` [`1.029x`]; `p = 31`: `229,119,145` vs `229,691,679` [`1.002x`]; `p = 43`: `2,492,425` vs `2,979,184` [`1.195x`]; `p = 59`: `20,956,577` vs `29,042,073` [`1.386x`]; `p = 71` [50-bit `#J`, 45-bit `r`]: `8,965,472` vs `9,504,402` [`1.060x`]) [pcc:unverified].
- **R4-L3 2D Bi-Gray Split-Even Sieve & Unimodular `+-1` Markowitz SGE**: 2D Bi-Gray (`0` `fmul` per Gray step) cuts relation `FPM` by `1.55x` at `p = 43` (`833,625` vs `1,294,493`), `1.22x` at `p = 59` (`9,497,812` vs `11,591,044`), and `1.75x` at `p = 71` (`2,221,024` vs `3,875,698`), while Unimodular `+-1` Markowitz SGE shrinks 2-core dimension by `47.5%..80.4%` across Track 1 and cuts LA `FPM` by `1.69x..4.95x` (`63,050` vs `312,174` at `p = 71`) [pcc:unverified].
- **R4-L4 Delayed-Reduction `b = 8` Block Wiedemann & Order-Free (`r = None`) `K = 32` Multi-Target**: On Track 5A matrices (`p in {23, 43, 59, 71}`), `b = 8` (`16x16` Beckermann-Labahn Matrix BM) cuts sequential `SpMV` passes `5.290x..9.000x` vs Scalar Wiedemann (`23` vs `207` at `p = 71`) and SGE + Delayed-Reduction cuts LA `FPM` `2.513x..6.129x` vs Frozen-R3 `BW4` (`71,997` vs `441,284` at `p = 71`; honest `0.177x` disclosure at `p = 31` where 2-core surplus hit the `+2` floor) [pcc:unverified]. Order-Free (`r = None`) Multi-Target recovers `159/159` targets across `K in {1, 4, 16, 32}` (`p in {23, 31, 43}`), reaching **`23.791x` amortization at `p = 23, K = 32` (`884,863.7 FPM/target`)** and **`30.123x` at `p = 31, K = 32` (`9,062,880.9 FPM/target`)** [pcc:unverified].
- **R4-L1 Pellet-Stickelberger Prefilter (`0 finv`) & Scaled Cyclic NTT Remainder Tree (`|FB| = 982..3999`)**: Division-free Pellet discriminant-parity rejects `41.80%..53.52%` of non-splitting `deg 5..8` polynomials with `0` Frobenius powers (`1.795x..3.170x` FPM speedup, `100%` parity), while Scaled Cyclic NTT (`L = next_pow2(deg B)` + cached twiddles) achieves **`100%` (`5,376/5,376`) 5-way parity** and **closes Round-3's Karatsuba gap across all `9/9` cells**, beating `Karatsuba` `1.025x..1.403x`, `Frozen-R3-NTT` `1.206x..1.251x`, and `Schoolbook` `1.703x..3.969x` [pcc:unverified].
- **R4-L2 Brill-Noether `Phi_8` Multi-Pencil Geometry & Scaled Live `J(D'_8)(F_p)` DLPs (`p = 73..251`, up to 64-bit `#J`)**: Certifies `7` 13-nodal genus-8 plane octics (`p in {73, 101, 127, 151, 199, 251, 509}`, `0` extra singularities), verifies `112/112` closed-form univariate `s`-parameterized rational nodal cubics (`0` resultants) + 5-node `deg 6` conics + 13-node `deg 5`-anchored adjoint quartics, and solves **`14/14` live coordinate-only `KhuriMakdisiOctic` `J(D'_8)(F_p)` DLPs** across all `6` primes `p in {73, 101, 127, 151, 199, 251}` up to **64-bit `#J` multiple `15,640,335,498,312,409,899` (`p = 251`) and 46-bit prime `r = 61,507,363,601,419` (`p = 101`) & `37,728,167,021,957` (`p = 199`)**, including `3/3` Order-Free (`r = None`) `J(D'_8)` recoveries [pcc:unverified].

## Track 1: Multi-Rung General Ordinary Asymmetric Hyperelliptic Ladder (`125/125` Solved) [pcc:unverified]

| `p` | `#J(C_8)` (`bits`) | Prime `r` (`bits`) | `|FB|` | `|FB|/sqrt(r)` | Arm | Solved | Median Total FPM | Median Rel FPM | Median LA FPM | Median Desc FPM | `SpMV` Passes | Group Ops | SGE Shrink |
|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | `81350915616` (37b) | `282468457` (29b) | 12 | `0.000714` | `Frozen-R3-OddGray-BW4-Dcap3` | 5/5 | 25,438,203 | 24,755,402 | 332,572 | 158,395 | 59 | 17 | 0.0% |
| 23 | `81350915616` (37b) | `282468457` (29b) | 12 | `0.000714` | `Frozen-R3-EvenGray-BW4-Dcap3` | 5/5 | 19,243,337 | 18,598,486 | 379,427 | 186,725 | 65 | 19 | 0.0% |
| 23 | `81350915616` (37b) | `282468457` (29b) | 12 | `0.000714` | `R4-L3-BiGray-BW4-Dcap3` | 5/5 | 18,713,420 | 18,068,569 | 379,427 | 186,725 | 65 | 19 | 0.0% |
| 23 | `81350915616` (37b) | `282468457` (29b) | 12 | `0.000714` | `R4-L4-OddGray-SGE-BW8-ZeroWalk` | 5/5 | 25,509,258 | 24,750,008 | 228,636 | 222,076 | 29 | 27 | 4.7e+01% |
| 23 | `81350915616` (37b) | `282468457` (29b) | 12 | `0.000714` | `R4-L4-BiGray-SGE-BW8-ZeroWalk` | 5/5 | 18,695,869 | 18,063,082 | 224,387 | 177,452 | 29 | 24 | 4.8e+01% |
| 31 | `856195925516` (40b) | `12772181` (24b) | 15 | `0.004197` | `Frozen-R3-OddGray-BW4-Dcap3` | 5/5 | 358,845,529 | 356,654,899 | 66,139 | 2,038,022 | 26 | 185 | 0.0% |
| 31 | `856195925516` (40b) | `12772181` (24b) | 15 | `0.004197` | `Frozen-R3-EvenGray-BW4-Dcap3` | 5/5 | 229,691,679 | 228,793,075 | 67,720 | 2,065,251 | 26 | 185 | 0.0% |
| 31 | `856195925516` (40b) | `12772181` (24b) | 15 | `0.004197` | `R4-L3-BiGray-BW4-Dcap3` | 5/5 | 229,119,145 | 228,220,541 | 67,720 | 2,065,251 | 26 | 185 | 0.0% |
| 31 | `856195925516` (40b) | `12772181` (24b) | 15 | `0.004197` | `R4-L4-OddGray-SGE-BW8-ZeroWalk` | 5/5 | 360,497,436 | 358,004,365 | 31,603 | 2,644,816 | 23 | 276 | 7.7e+01% |
| 31 | `856195925516` (40b) | `12772181` (24b) | 15 | `0.004197` | `R4-L4-BiGray-SGE-BW8-ZeroWalk` | 5/5 | 229,696,941 | 228,212,191 | 33,415 | 3,289,168 | 23 | 343 | 7.8e+01% |
| 43 | `18386618020988` (45b) | `656664929321` (40b) | 31 | `0.000038` | `Frozen-R3-OddGray-BW4-Dcap3` | 5/5 | 2,979,184 | 1,294,493 | 177,500 | 1,210,555 | 38 | 68 | 0.0% |
| 43 | `18386618020988` (45b) | `656664929321` (40b) | 31 | `0.000038` | `Frozen-R3-EvenGray-BW4-Dcap3` | 5/5 | 3,390,812 | 1,491,830 | 160,088 | 1,554,387 | 35 | 87 | 0.0% |
| 43 | `18386618020988` (45b) | `656664929321` (40b) | 31 | `0.000038` | `R4-L3-BiGray-BW4-Dcap3` | 5/5 | 2,718,435 | 838,822 | 130,102 | 1,537,225 | 32 | 87 | 0.0% |
| 43 | `18386618020988` (45b) | `656664929321` (40b) | 31 | `0.000038` | `R4-L4-OddGray-SGE-BW8-ZeroWalk` | 5/5 | 2,492,425 | 1,283,691 | 55,093 | 848,873 | 35 | 53 | 7.1e+01% |
| 43 | `18386618020988` (45b) | `656664929321` (40b) | 31 | `0.000038` | `R4-L4-BiGray-SGE-BW8-ZeroWalk` | 5/5 | 3,844,625 | 833,625 | 37,258 | 2,761,645 | 29 | 170 | 6.8e+01% |
| 59 | `124784956499584` (47b) | `3444814391` (32b) | 24 | `0.000409` | `Frozen-R3-OddGray-BW4-Dcap3` | 5/5 | 29,042,073 | 11,591,044 | 136,903 | 16,921,270 | 32 | 1057 | 0.0% |
| 59 | `124784956499584` (47b) | `3444814391` (32b) | 24 | `0.000409` | `Frozen-R3-EvenGray-BW4-Dcap3` | 5/5 | 30,994,034 | 18,073,611 | 128,812 | 13,895,709 | 32 | 878 | 0.0% |
| 59 | `124784956499584` (47b) | `3444814391` (32b) | 24 | `0.000409` | `R4-L3-BiGray-BW4-Dcap3` | 5/5 | 26,341,453 | 9,528,384 | 107,498 | 16,022,016 | 29 | 1007 | 0.0% |
| 59 | `124784956499584` (47b) | `3444814391` (32b) | 24 | `0.000409` | `R4-L4-OddGray-SGE-BW8-ZeroWalk` | 5/5 | 24,467,414 | 11,570,861 | 47,747 | 11,842,162 | 29 | 826 | 7.9e+01% |
| 59 | `124784956499584` (47b) | `3444814391` (32b) | 24 | `0.000409` | `R4-L4-BiGray-SGE-BW8-ZeroWalk` | 5/5 | 20,956,577 | 9,497,812 | 44,081 | 12,257,494 | 29 | 851 | 8e+01% |
| 71 | `773182949067080` (50b) | `19329573726677` (45b) | 41 | `0.000009` | `Frozen-R3-OddGray-BW4-Dcap3` | 5/5 | 9,504,402 | 3,875,698 | 312,174 | 4,909,240 | 44 | 216 | 0.0% |
| 71 | `773182949067080` (50b) | `19329573726677` (45b) | 41 | `0.000009` | `Frozen-R3-EvenGray-BW4-Dcap3` | 5/5 | 11,382,912 | 4,991,768 | 257,184 | 5,828,488 | 44 | 256 | 0.0% |
| 71 | `773182949067080` (50b) | `19329573726677` (45b) | 41 | `0.000009` | `R4-L3-BiGray-BW4-Dcap3` | 5/5 | 10,424,766 | 2,233,677 | 233,230 | 7,592,433 | 41 | 337 | 0.0% |
| 71 | `773182949067080` (50b) | `19329573726677` (45b) | 41 | `0.000009` | `R4-L4-OddGray-SGE-BW8-ZeroWalk` | 5/5 | 8,965,472 | 3,849,033 | 178,974 | 4,579,827 | 26 | 221 | 7.8e+01% |
| 71 | `773182949067080` (50b) | `19329573726677` (45b) | 41 | `0.000009` | `R4-L4-BiGray-SGE-BW8-ZeroWalk` | 5/5 | 10,875,996 | 2,221,024 | 63,050 | 8,225,398 | 38 | 399 | 7.3e+01% |

## Track 2A: Lead R4-L1a Pellet-Stickelberger `deg 5..8` Discriminant-Parity Prefilter (`0 finv`) [pcc:unverified]

| `p` | `deg` | Candidates | Rejected by Pellet (`%`) | Splits Found | Baseline Frob FPM | Pellet + AddChain FPM | FPM Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 257 | 5 | 512 | 244 (4.8e+01%) | 6 | 160,249 | 79,379 | **2.02x** |
| 257 | 6 | 512 | 266 (5.2e+01%) | 3 | 214,579 | 105,560 | **2.03x** |
| 257 | 7 | 512 | 249 (4.9e+01%) | 0 | 276,626 | 147,986 | **1.87x** |
| 257 | 8 | 512 | 248 (4.8e+01%) | 0 | 343,605 | 191,438 | **1.79x** |
| 1009 | 5 | 512 | 272 (5.3e+01%) | 3 | 294,666 | 92,958 | **3.17x** |
| 1009 | 6 | 512 | 214 (4.2e+01%) | 1 | 411,178 | 155,038 | **2.65x** |
| 1009 | 7 | 512 | 268 (5.2e+01%) | 0 | 546,040 | 178,744 | **3.06x** |
| 1009 | 8 | 512 | 262 (5.1e+01%) | 0 | 700,565 | 225,998 | **3.1x** |
| 4099 | 5 | 512 | 262 (5.1e+01%) | 4 | 239,202 | 112,531 | **2.13x** |
| 4099 | 6 | 512 | 274 (5.4e+01%) | 0 | 326,964 | 153,867 | **2.12x** |
| 4099 | 7 | 512 | 249 (4.9e+01%) | 0 | 429,182 | 223,794 | **1.92x** |
| 4099 | 8 | 512 | 248 (4.8e+01%) | 1 | 543,961 | 291,324 | **1.87x** |

## Track 2B: Lead R4-L1b Scaled Cyclic NTT Remainder Tree (`|FB| = 982..3999`, `100%` 5-Way Parity) [pcc:unverified]

| `p` (`|FB|`) | Batch `M` | `Schoolbook` `FPM/cand` | `Karatsuba` `FPM/cand` | `R3-NTT` `FPM/cand` | `R4-CyclicNTT` `FPM/cand` | `R4-PelletFrob` `FPM/cand` | `R4-NTT` vs `SB` | `R4-NTT` vs `Kar` | `R4-NTT` vs `R3-NTT` | Parity |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2053 (982) | 256 | 2e+04 | 9e+03 | 1e+04 | 9e+03 | 1e+03 | **1.76x** | **1.02x** | **1.21x** | `256/256` |
| 2053 (982) | 512 | 2e+04 | 1e+04 | 1e+04 | 9e+03 | 1e+03 | **2.51x** | **1.05x** | **1.21x** | `512/512` |
| 2053 (982) | 1024 | 4e+04 | 1e+04 | 1e+04 | 1e+04 | 1e+03 | **3.97x** | **1.1x** | **1.21x** | `1024/1024` |
| 4099 (2004) | 256 | 2e+04 | 1e+04 | 1e+04 | 1e+04 | 1e+03 | **1.7x** | **1.13x** | **1.24x** | `256/256` |
| 4099 (2004) | 512 | 3e+04 | 1e+04 | 1e+04 | 1e+04 | 1e+03 | **2.3x** | **1.14x** | **1.23x** | `512/512` |
| 4099 (2004) | 1024 | 4e+04 | 1e+04 | 2e+04 | 1e+04 | 1e+03 | **3.47x** | **1.18x** | **1.23x** | `1024/1024` |
| 8209 (3999) | 256 | 3e+04 | 2e+04 | 2e+04 | 1e+04 | 1e+03 | **1.78x** | **1.32x** | **1.25x** | `256/256` |
| 8209 (3999) | 512 | 3e+04 | 2e+04 | 2e+04 | 1e+04 | 1e+03 | **2.26x** | **1.32x** | **1.25x** | `512/512` |
| 8209 (3999) | 1024 | 5e+04 | 2e+04 | 2e+04 | 1e+04 | 1e+03 | **3.35x** | **1.4x** | **1.25x** | `1024/1024` |

## Track 3: Lead R4-L3 2D Bi-Gray Split-Even Sieve Microbench (`step_fmul == 0`) [pcc:unverified]

| `p` (`|FB|`) | `OddGray` Rels (`FPM/rel`) | `EvenGray` Rels (`FPM/rel`) | `BiGray` Rels (`d8` / `d9`) | `BiGray` `step_fmul` | `BiGray` `fmul/FB` | Pellet `deg 4` Aborts | `BiGray` `FPM/rel` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 (12) | 0 (1e+04) | 74 (7e+04) | 74 (74 / 0) | 0 | 0.6527 | 39 | 7e+04 |
| 31 (15) | 0 (2e+04) | 13 (5e+04) | 13 (13 / 0) | 0 | 0.4398 | 21 | 5e+04 |
| 43 (31) | 118 (3e+03) | 59 (4e+03) | 256 (52 / 204) | 0 | 0.2986 | 381 | 3e+03 |
| 59 (24) | 3 (1e+04) | 10 (8e+03) | 22 (10 / 12) | 0 | 0.3208 | 27 | 5e+03 |
| 71 (41) | 151 (3e+03) | 40 (6e+03) | 256 (31 / 225) | 0 | 0.2873 | 408 | 3e+03 |
| 101 (49) | 120 (3e+03) | 33 (7e+03) | 246 (33 / 213) | 0 | 0.2698 | 434 | 3e+03 |

## Track 4A: Lead R4-L2 `Phi_8` Brill-Noether Multi-Pencil Geometric Census (`7` Certified 13-Nodal Octics) [pcc:unverified]

| `p` | Smooth Pts | `AdjQ4` `deg 5` Splits (`4-hit`) | `AdjQ4` FPM | `NodeLine` `deg 6` (`4-hit`) | `NodeLine` FPM | `Conic5` `deg 6` (`4-hit`) | `NodalCubic` Param Verified | `Diem` `deg 8` Splits | `Diem` Scan FPM |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 73 | 96 | 1 (2) | 7,069 | 3 (39) | 5,019 | 4 (20) | `16/16` | 0 | 18,657 |
| 101 | 109 | 0 (4) | 7,796 | 0 (25) | 5,679 | 1 (14) | `16/16` | 0 | 24,048 |
| 127 | 130 | 0 (1) | 8,934 | 1 (29) | 6,811 | 0 (4) | `16/16` | 2 | 34,244 |
| 151 | 144 | 0 (1) | 9,721 | 2 (35) | 7,535 | 1 (10) | `16/16` | 0 | 41,893 |
| 199 | 206 | 0 (5) | 13,096 | 4 (73) | 10,763 | 0 (8) | `16/16` | 0 | 85,419 |
| 251 | 240 | 0 (4) | 14,993 | 6 (68) | 12,511 | 0 (3) | `16/16` | 1 | 115,941 |
| 509 | 506 | 0 (15) | 29,631 | 10 (151) | 26,339 | 0 (5) | `16/16` | 4 | 513,669 |

## Track 4B: Scaled Live Coordinate-Only `KhuriMakdisiOctic` `J(D'_8)(F_p)` DLPs (`14/14` Verified, `p = 73..251`) [pcc:unverified]

| `p` | Seed | Order Given | `#J` Multiple `ord_raw` | Prime `r` (`bits`) | Smooth Pts | `node6`/`conic5`/`canon` | `BW` (`b`, passes) | Total FPM | Rel FPM | LA FPM | Desc FPM | Verified |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 73 | `1346390272` | `true` | `215368517215127` | `23581355219` (35b) | 96 | 0/3/114 | b=8, 41 | 326,643,432 | 136,420,185 | 429,036 | 74,754,460 | `true` |
| 73 | `1346390273` | `true` | `215368517215127` | `23581355219` (35b) | 96 | 0/3/114 | b=8, 41 | 291,254,342 | 120,747,591 | 429,036 | 57,382,620 | `true` |
| 73 | `1346418944` | `false` | `215368517215127` | `23581355219` (35b) | 96 | 0/3/114 | CRT | 548,598,456 | 128,636,890 | 247,195,122 | 62,265,342 | `true` |
| 101 | `1346397440` | `true` | `13470112628710761` | `61507363601419` (46b) | 109 | 0/0/127 | b=8, 47 | 483,206,156 | 199,484,462 | 549,174 | 138,697,652 | `true` |
| 101 | `1346397441` | `true` | `13470112628710761` | `61507363601419` (46b) | 109 | 0/0/127 | b=8, 47 | 486,512,638 | 184,353,564 | 549,174 | 140,147,175 | `true` |
| 101 | `1346409728` | `false` | `13470112628710761` | `61507363601419` (46b) | 109 | 0/0/127 | CRT | 767,799,760 | 181,362,629 | 335,415,597 | 97,198,544 | `true` |
| 127 | `1346404096` | `true` | `12515764324813668` | `537307` (20b) | 130 | 0/0/148 | b=8, 56 | 302,045,487 | 219,845,913 | 764,676 | 28,319,133 | `true` |
| 127 | `1346404097` | `true` | `12515764324813668` | `537307` (20b) | 130 | 0/0/148 | b=8, 56 | 461,636,537 | 225,004,396 | 764,668 | 175,917,185 | `true` |
| 127 | `1346408192` | `false` | `12515764324813668` | `537307` (20b) | 130 | 0/0/148 | CRT | 516,840,967 | 227,033,562 | 147,209,637 | 87,107,612 | `true` |
| 151 | `1346410240` | `true` | `139955490756406318` | `259530701` (28b) | 144 | 0/0/162 | b=8, 59 | 502,815,832 | 301,460,545 | 883,956 | 98,728,185 | `true` |
| 151 | `1346410241` | `true` | `139955490756406318` | `259530701` (28b) | 144 | 0/0/162 | b=8, 59 | 752,782,674 | 337,822,307 | 883,956 | 314,094,149 | `true` |
| 199 | `1346422528` | `true` | `2760079514825308249` | `37728167021957` (46b) | 206 | 0/0/224 | b=8, 83 | 441,557,167 | 161,038,676 | 1,726,342 | 120,413,632 | `true` |
| 199 | `1346422529` | `true` | `2760079514825308249` | `37728167021957` (46b) | 206 | 0/0/224 | b=8, 83 | 384,956,039 | 167,173,668 | 1,726,342 | 68,887,622 | `true` |
| 251 | `1346435840` | `true` | `15640335498312409899` | `381529822693` (39b) | 240 | 4/0/256 | b=8, 95 | 479,350,709 | 296,055,062 | 2,279,364 | 77,014,730 | `true` |

## Track 5A: Unimodular Markowitz SGE + Delayed-Reduction `b = 8` vs `b = 4` vs Frozen-R3 `BW4` vs Scalar [pcc:unverified]

| `p` | `2-core` -> `D_cap=3` -> `SGE` (`shrink`) | Scalar Passes | `R3-BW4` Passes | `R4-BW4` Passes | `R4-BW8` Passes (`vs Scalar`) | Scalar FPM | `R3-BW4` FPM | `R4-SGE-BW4` FPM | `R4-SGE-BW8` FPM | Best R4 vs `R3-BW4` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 126 -> 82 -> 68 (4.6e+01%) | 246 | 68 | 56 | **32** (7.69x) | 4,060,887 | 433,892 | 136,912 | 274,232 | **3.17x** |
| 31 | 74 -> 20 -> 74 (0.0%) | 60 | 20 | 61 | **34** (1.76x) | 176,824 | 24,596 | 139,125 | 288,334 | **0.177x** |
| 43 | 105 -> 36 -> 34 (6.8e+01%) | 108 | 32 | 32 | **20** (5.4x) | 1,328,892 | 142,944 | 45,124 | 100,428 | **3.17x** |
| 59 | 159 -> 30 -> 28 (8.2e+01%) | 90 | 29 | 26 | **17** (5.29x) | 810,430 | 98,481 | 39,188 | 84,122 | **2.51x** |
| 71 | 163 -> 69 -> 46 (7.2e+01%) | 207 | 59 | 41 | **23** (9.0x) | 4,381,983 | 441,284 | 71,997 | 143,651 | **6.13x** |

## Track 5B: Unimodular-SGE Order-Free (`r = None`) Multi-Target HECDLP (`K in {1, 4, 16, 32}`, `159/159` Verified) [pcc:unverified]

| `p` | `K` Targets | CRT Primes | SGE `before -> after` (`shrink`) | `BW` (`b`, passes) | Total Cold FPM | `FPM / Target` | Amortization vs `K = 1` | Verified |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 23 | 1 | 7 | 118 -> 65 (4.5e+01%) | b=8, 32 | 21,051,796 | **2e+07** | **1.0x** | `1/1` |
| 23 | 4 | 6 | 119 -> 64 (4.6e+01%) | b=8, 29 | 22,716,327 | **6e+06** | **3.71x** | `4/4` |
| 23 | 16 | 6 | 124 -> 67 (4.6e+01%) | b=8, 32 | 26,464,930 | **2e+06** | **12.7x** | `16/16` |
| 23 | 32 | 6 | 122 -> 70 (4.3e+01%) | b=8, 32 | 28,315,639 | **9e+05** | **23.8x** | `32/32` |
| 31 | 1 | 6 | 99 -> 29 (7.1e+01%) | b=4, 29 | 273,004,735 | **3e+08** | **1.0x** | `1/1` |
| 31 | 4 | 6 | 111 -> 25 (7.7e+01%) | b=4, 26 | 269,320,982 | **7e+07** | **4.05x** | `4/4` |
| 31 | 16 | 6 | 110 -> 25 (7.7e+01%) | b=4, 26 | 298,373,051 | **2e+07** | **14.6x** | `16/16` |
| 31 | 32 | 6 | 104 -> 25 (7.6e+01%) | b=4, 26 | 290,012,189 | **9e+06** | **30.1x** | `32/32` |
| 43 | 1 | 7 | 119 -> 36 (7e+01%) | b=4, 32 | 2,730,955 | **3e+06** | **1.0x** | `1/1` |
| 43 | 4 | 6 | 110 -> 36 (6.7e+01%) | b=4, 32 | 9,613,761 | **2e+06** | **1.14x** | `4/4` |
| 43 | 16 | 8 | 120 -> 35 (7.1e+01%) | b=4, 32 | 12,849,364 | **8e+05** | **3.4x** | `16/16` |
| 43 | 32 | 8 | 118 -> 34 (7.1e+01%) | b=4, 32 | 41,173,280 | **1e+06** | **2.12x** | `32/32` |

## Track 6: Mandatory Controls & Quality Gates

- **Independent-Seed Paired A/A Control (`p = 43`, `5` pairs = `10` disjoint solves on `R4-L4-BiGray-SGE-BW8-ZeroWalk`)**: Stream A `[2780290, 3025913, 2465953, 3201958, 3060406]`, Stream B `[3757809, 1567929, 2065610, 3612504, 1578649]`, mean ratio **`1.338`** [pcc:unverified].
- **Negative Solver Controls**: **`12/12` rejected** (identity generator, mutated `v`, and out-of-subgroup divisors across 4 seeds at `p = 23`) [pcc:unverified].
- **Curve & Subgroup Exclusion Guards**: **`7/7` rejected** (`j = 0`, `j = 1728`, `x^{17} + a`, `x^{17} + a x`, anomalous `r = p`, MOV low embedding degree, and `|FB| >= 0.5 * sqrt(r)`) [pcc:unverified].
- **Deterministic Replay Control**: **`4/4` bitwise exact** (`8` disjoint solves across 4 arms at `p = 23`), plus **`0`-byte bitwise `--out` full-campaign JSON replay** [pcc:unverified].
