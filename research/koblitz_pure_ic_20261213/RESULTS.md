# Results: Binary Koblitz Curve Pure Index Calculus (`koblitz_pure_ic_20261213`)

Every number below is transcribed verbatim from `receipts/koblitz_pure_ic_campaign.json` (`25,939` bytes, SHA-256 `25d06f5b5a98a71f3e0c42a266892c97951012cbf598d9082a1c3a9fda566b92`, `0`-byte bitwise `--out` replay). `[pcc:unverified]`

## 1. Disjoint Solve Accounting

- Known-Order coordinate-only `[d_hat] G == Q` recoveries: `51`
- Order-Free (`r = None`) Unimodular `Z`-SGE CRT recoveries: `58`
- Paired A/A control recoveries (`ratio = 1.000000`): `6`
- **Total disjoint coordinate-only DLP recoveries (`0` walk steps):** **`115`**
- Separated non-DLP algebraic/density benchmark runs: `61`
- Negative eligibility controls rejected: `4` (plus `2` MOV rejections in unit tests `test_09`)

## 2. Track K1: Chain-Free Symmetrized `S_4 / S_5` vs Chained-`S_3`

| `n` | `ell` | Chained-`S_3` (`vars / d_solv / max_cols / xor_ops / status`) | Chain-Free `S_4(x)` (`vars / input_deg / status`) | Chain-Free `S_4(e_1,e_2,e_3)` (`vars / d_solv / max_cols / xor_ops / status`) | `S_5` Certified |
|---:|---:|---|---|---|---|
| `11` | `2` | `8 / 3 / 93 / 2,431 / UNSAT` | `6 / 6 / CAP_REACHED` | `6 / 2 / 22 / 197 / SOLVED_UNIQUE` | `true` |
| `11` | `3` | `11 / 4 / 562 / 273,786 / CAP_REACHED` | `9 / 6 / CAP_REACHED` | `6 / 2 / 22 / 197 / SOLVED_UNIQUE` | `true` |
| `13` | `2` | `8 / 3 / 93 / 1,336 / UNSAT` | `6 / 6 / CAP_REACHED` | `6 / 2 / 22 / 216 / SOLVED_UNIQUE` | `true` |
| `17` | `2` | `8 / 3 / 93 / 3,486 / UNSAT` | `6 / 6 / CAP_REACHED` | `6 / 2 / 22 / 213 / SOLVED_UNIQUE` | `true` |

## 3. Track K2: `2E`-Coset Trace-Bit Confinement (`Tr(x) = a`)

| `n` | `a` | Sample Pts | Unaligned `2E` Roots / Total | Unaligned Frac | Trace-Confined `2E` Roots / Total | Alignment Lift |
|---:|---:|---:|---:|---:|---:|---:|
| `13` | `0` | `10` | `58 / 90` | `0.644444` | `90 / 90` (`1.000000`) | `1.5517x` |
| `17` | `1` | `16` | `120 / 240` | `0.500000` | `240 / 240` (`1.000000`) | `2.0000x` |
| `19` | `1` | `20` | `188 / 380` | `0.494737` | `380 / 380` (`1.000000`) | `2.0213x` |
| `23` | `0` | `24` | `282 / 552` | `0.510870` | `552 / 552` (`1.000000`) | `1.9574x` |
| `23` | `1` | `24` | `282 / 552` | `0.510870` | `552 / 552` (`1.000000`) | `1.9574x` |
| `37` | `0` | `28` | `372 / 756` | `0.492063` | `756 / 756` (`1.000000`) | `2.0323x` |
| `41` | `0` | `32` | `480 / 992` | `0.483871` | `992 / 992` (`1.000000`) | `2.0667x` |

## 4. Track K3: Type-II ONB vs Polynomial Basis & `ECC2K-130` (`n = 131`) Density Audit

### Weil Descent (`S_3`, `d_solv = 2` Invariant Across All `6/6` Cells)

| `n` | `ell` | ONB Complexity | Poly Prefix (`mon / d_solv / xor`) | ONB Isomorphic (`mon / d_solv / xor`) | ONB Cyclotomic (`mon / d_solv / xor`) |
|---:|---:|---:|---|---|---|
| `11` | `3` | `21` | `85 / 2 / 203` | `98 / 2 / 185` | `99 / 2 / 208` |
| `23` | `3` | `45` | `152 / 2 / 211` | `200 / 2 / 219` | `214 / 2 / 284` |
| `23` | `4` | `45` | `351 / 2 / 512` | `272 / 2 / 533` | `317 / 2 / 603` |
| `29` | `3` | `57` | `272 / 2 / 309` | `220 / 2 / 329` | `261 / 2 / 312` |
| `29` | `4` | `57` | `183 / 2 / 602` | `370 / 2 / 558` | `361 / 2 / 652` |
| `41` | `3` | `81` | `367 / 2 / 354` | `336 / 2 / 416` | `344 / 2 / 366` |

### `ECC2K-130` (`n = 131`, `2n + 1 = 263` Prime, ONB-II Complexity `261`)

| `ell` | Poly Quad Terms | ONB-II Quad Terms | Poly Avg/Eq | ONB-II Avg/Eq | Poly Nonzero Eqs | ONB-II Nonzero Eqs | Poly / ONB-II Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `16` | `256` | `496` | `1.954` | `3.786` | `31` | `117` | `0.5161` |
| `24` | `576` | `1,128` | `4.397` | `8.611` | `47` | `131` | `0.5106` |
| `33` | `1,089` | `2,145` | `8.313` | `16.374` | `65` | `131` | `0.5077` |
| `44` | `1,936` | `3,828` | `14.779` | `29.221` | `87` | `131` | `0.5057` |
| `65` | `4,225` | `8,385` | `32.252` | `64.008` | `129` | `131` | `0.5039` |

## 5. Track K4: Target-Free Relative Macaulay Reuse & Fixed-`n` Surplus Separation

### Target-Free Reuse (`16` Unseen Targets, `16/16` Verdict Parity)

| `n` | `ell` | Precomp Pivots / XORs | Fresh Total XORs | Reused Online XORs | Reused Cold Total XORs | Online Speedup | Cold Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `11` | `2` | `13 / 15` | `84,354` | `21,457` | `21,472` | `3.9313x` | `3.9286x` |
| `13` | `2` | `13 / 15` | `91,270` | `27,175` | `27,190` | `3.3586x` | `3.3567x` |
| `17` | `2` | `13 / 15` | `105,296` | `41,967` | `41,982` | `2.5090x` | `2.5081x` |

### Fixed-`n` Surplus Separation (`m = 2`, `ell_full = 5`, `d_solv = 2` Everywhere)

| `n` | Guess Bits | Active `ell` | Surplus `2*ell - n` | Vars | Max Cols | XOR Ops | Status |
|---:|---:|---:|---:|---:|---:|---:|---|
| `19` | `0` | `5` | `-9` | `10` | `56` | `980` | `SOLVED_UNIQUE` |
| `19` | `1` | `4` | `-11` | `8` | `37` | `458` | `SOLVED_UNIQUE` |
| `19` | `2` | `3` | `-13` | `6` | `22` | `132` | `SOLVED_UNIQUE` |
| `23` | `0` | `5` | `-13` | `10` | `56` | `949` | `SOLVED_UNIQUE` |
| `23` | `1` | `4` | `-15` | `8` | `37` | `516` | `SOLVED_UNIQUE` |
| `23` | `2` | `3` | `-17` | `6` | `22` | `132` | `SOLVED_UNIQUE` |

## 6. Track K5: Cold End-to-End Zero-Walk Koblitz Pure-IC Ladder (`n = 19..37`)

| `n` | `a` | Prime `r` | Arm | Orbits `K` (`|B|/sqrt(r)`) | Harvest FPM | LA `fmul` | `SpMV` Passes | Cold E2E FPM | `delta` (2026/384) | Verified |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| `19` | `1` | `262,543` | `Baseline-Prefix-Unfolded-ScalarBW1` | `6 (0.445)` | `6,473` | `216,262` | `687` | `223,099` | `0.00043421` | `3/3` |
| `19` | `1` | `262,543` | `Prefix-OrbitFolded-ScalarBW1` | `6 (0.445)` | `6,473` | `3,006` | `39` | `9,843` | `0.00043421` | `3/3` |
| `19` | `1` | `262,543` | `Trace2E-OrbitFolded-ScalarBW1` | `6 (0.445)` | `6,474` | `4,134` | `39` | `10,994` | `0.00043421` | `3/3` |
| `23` | `0` | `2,095,853` | `Baseline-Prefix-Unfolded-ScalarBW1` | `14 (0.445)` | `42,763` | `1,878,874` | `1,935` | `1,922,270` | `0.00007682` | `3/3` |
| `23` | `0` | `2,095,853` | `Prefix-OrbitFolded-ScalarBW1` | `14 (0.445)` | `39,533` | `18,815` | `87` | `58,981` | `0.00007682` | `3/3` |
| `23` | `0` | `2,095,853` | `Trace2E-OrbitFolded-ScalarBW1` | `14 (0.445)` | `28,731` | `18,292` | `87` | `47,554` | `0.00007682` | `3/3` |
| `23` | `0` | `2,095,853` | `Trace2E-OrbitFolded-SGE-DelayedBW4` | `14 (0.445)` | `28,731` | `55,250` | `69` | `84,512` | `0.00007682` | `3/3` |
| `23` | `1` | `4,196,903` | `Prefix-OrbitFolded-ScalarBW1` | `18 (0.404)` | `41,965` | `29,263` | `111` | `71,729` | `0.00009864` | `3/3` |
| `23` | `1` | `4,196,903` | `Trace2E-OrbitFolded-ScalarBW1` | `18 (0.404)` | `30,154` | `27,265` | `111` | `58,064` | `0.00009864` | `3/3` |
| `23` | `1` | `4,196,903` | `Trace2E-OrbitFolded-SGE-DelayedBW4` | `18 (0.404)` | `30,154` | `79,865` | `83` | `110,664` | `0.00009864` | `3/3` |
| `31` | `0` | `1,439,393` | `Prefix-OrbitFolded-ScalarBW1` | `9 (0.465)` | `24,469` | `7,160` | `57` | `32,445` | `0.00000026` | `3/3` |
| `31` | `0` | `1,439,393` | `Trace2E-OrbitFolded-ScalarBW1` | `9 (0.465)` | `19,950` | `9,577` | `57` | `30,046` | `0.00000026` | `3/3` |
| `31` | `0` | `1,439,393` | `Trace2E-OrbitFolded-SGE-DelayedBW4` | `9 (0.465)` | `19,950` | `31,328` | `53` | `51,797` | `0.00000026` | `3/3` |
| `37` | `0` | `230,603,167` | `Prefix-OrbitFolded-ScalarBW1` | `64 (0.312)` | `649,954` | `294,713` | `387` | `945,537` | `0.00000003` | `3/3` |
| `37` | `0` | `230,603,167` | `Trace2E-OrbitFolded-ScalarBW1` | `64 (0.312)` | `412,102` | `269,371` | `387` | `682,616` | `0.00000003` | `3/3` |
| `37` | `0` | `230,603,167` | `Trace2E-OrbitFolded-SGE-DelayedBW8` | `64 (0.312)` | `412,102` | `1,215,035` | `197` | `1,628,280` | `0.00000003` | `3/3` |

### Order-Free (`r = None`) Unimodular `Z`-SGE Multi-Prime CRT (`58/58` Verified)

- `n = 19, a = 1` (`recovered_order = 262,543`): `K = 1` (`5,204,572` FPM), `K = 4` (`5,204,941` FPM), `K = 16` (`5,206,936` FPM), `K = 32` (`5,209,585` FPM = `162,799.5` FPM/target, **`31.97x` amortization**).
- `n = 23, a = 1` (`recovered_order = 4,196,903`): `K = 1` (`41,134,188` FPM), `K = 4` (`41,134,708` FPM = `10,283,677` FPM/target, **`4.00x` amortization**).
