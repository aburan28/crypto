# Round-5 Unified Multi-Genus (`g = 2..9`) Pure-IC Campaign Results

All figures below are transcribed directly from the deterministic receipt
`receipts/r5_unified_g2_g9_campaign.json` (`38,118` bytes, `0`-byte bitwise replay diff, `seed = 539365907`,
`17/17` release tests passing, `0` clippy warnings, `0` non-IC grep hits). [pcc:unverified]

## 1. Disjoint Solve Accounting (`solve_accounting`)

| Category | Count | Details |
| --- | ---: | --- |
| `disjoint_known_order_solves` | `9` | `g = 2..9` (`8` Unimodular-SGE) + `g = 4` Modular-SGE forced `b = 8` |
| `disjoint_order_free_solves` | `61` | `g = 2..9` (`8` single-target) + `g = 3` multi-target sweep `K = 1 + 4 + 16 + 32 = 53` |
| `disjoint_control_solves` | `3` | Paired A/A determinism controls at `g = 2, 5, 7` (`100%` exact dlog/FPM/JOPS match) |
| **`total_disjoint_dlp_solves`** | **`73`** | **`73/73` coordinate-only `[d_hat] D_1 == D_2` verified, `0` walk steps, `0` dense fallback** |
| `non_dlp_benchmark_runs` | `23` | `8` Pellet/SB/NTT parity (`g = 2..9`) + `8` Bi-Gray FD (`g = 2..9`) + `7` Adjoint drop (`g = 3..9`) |
| Negative guard rejections | `8/8` | `j = 0`, `j = 1728`, singular cubic, special Aut, parity symmetry, anomalous, low-MOV, `4*|B|^2 >= r` |

All counts above are strictly disjoint and represent live zero-walk Pure-IC runs. [pcc:unverified]

## 2. Live Known-Order Zero-Walk Solves Across `g = 2..9`

| Label | `g` | `p` | Subgroup `r` (bits) | `|B|` | `|B|/sqrt(r)` | SGE `N -> N_core` (shrink) | FB Rec. | BW `b` (passes) | Cold FPM | Cold JOPS |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: | ---: |
| `known_order_g2` | 2 | 157 | `13,093` (14b) | 36 | `0.3158` | `36 -> 23` (`36.1%`) | `100%` | `b = 4` (23) | `134,969` | `19` |
| `known_order_g3` | 3 | 79 | `96,779` (17b) | 38 | `0.1222` | `38 -> 32` (`15.8%`) | `100%` | `b = 4` (29) | `103,832` | `23` |
| `known_order_g4` | 4 | 43 | `838,039` (20b) | 25 | `0.0273` | `25 -> 25` (`0.0%`) | `100%` | `b = 4` (26) | `250,444` | `28` |
| `known_order_g5` | 5 | 29 | `813,623` (20b) | 13 | `0.0144` | `38 -> 13` (`65.8%`) | `100%` | `b = 4` (17) | `1,045,748` | `27` |
| `known_order_g6` | 6 | 23 | `59,803,291` (26b) | 9 | `0.0012` | `121 -> 44` (`63.6%`) | `100%` | `b = 4` (38) | `5,066,613` | `44` |
| `known_order_g7` | 7 | 23 | `421,548,947` (29b) | 11 | `0.0005` | `121 -> 61` (`49.6%`) | `100%` | `b = 4` (53) | `18,192,003` | `39` |
| `known_order_g8` | 8 | 23 | `5,863,903,477` (33b) | 12 | `0.0002` | `142 -> 78` (`45.1%`) | `100%` | `b = 8` (35) | `31,424,653` | `50` |
| `known_order_g9` | 9 | 23 | `24,713,882,777` (35b) | 16 | `0.0001` | `130 -> 77` (`40.8%`) | `100%` | `b = 8` (35) | `32,776,280` | `48` |
| `known_order_modular_sge_b8_g4` | 4 | 43 | `838,039` (20b) | 25 | `0.0273` | `25 -> 25` (`0.0%`) | `100%` | `b = 8` (17) | `337,591` | `26` |

Every Known-Order solve recovered `100%` of factor-base logarithms via reverse back-substitution,
enforced `0` group-walk steps and `0` dense fallback, and satisfied `|B|/sqrt(r) < 0.50`
(`0.0001..0.3158`). Adaptive `b = 8` (`16x16` Beckermann-Labahn Matrix BM) engaged automatically at
`g = 8` (`N_core = 78`) and `g = 9` (`N_core = 77`). [pcc:unverified]

## 3. Live Order-Free (`r = None`) CRT Solves & `K = 1..32` Amortization

| Label | `g` | `p` | Discovered `r` (bits) | CRT Primes | Targets `K` | BW `b` | Cold FPM | FPM / Target | Cold JOPS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `order_free_g2` | 2 | 157 | `13,093` (14b) | 4 | `1/1` | 4 | `184,659` | `184,659.0` | `52` |
| `order_free_g3` | 3 | 79 | `96,779` (17b) | 4 | `1/1` | 4 | `237,074` | `237,074.0` | `48` |
| `order_free_g4` | 4 | 43 | `838,039` (20b) | 4 | `1/1` | 4 | `357,742` | `357,742.0` | `60` |
| `order_free_g5` | 5 | 29 | `813,623` (20b) | 4 | `1/1` | 4 | `1,135,770` | `1,135,770.0` | `58` |
| `order_free_g6` | 6 | 23 | `59,803,291` (26b) | 4 | `1/1` | 4 | `5,450,236` | `5,450,236.0` | `109` |
| `order_free_g7` | 7 | 23 | `421,548,947` (29b) | 4 | `1/1` | 4 | `19,127,955` | `19,127,955.0` | `122` |
| `order_free_g8` | 8 | 23 | `5,863,903,477` (33b) | 6 | `1/1` | 8 | `32,769,657` | `32,769,657.0` | `89` |
| `order_free_g9` | 9 | 23 | `24,713,882,777` (35b) | 6 | `1/1` | 8 | `35,229,622` | `35,229,622.0` | `100` |
| `order_free_multi_target_g3_K1` | 3 | 79 | `96,779` (17b) | 4 | `1/1` | 4 | `271,571` | `271,571.0` | `46` |
| `order_free_multi_target_g3_K4` | 3 | 79 | `96,779` (17b) | 4 | `4/4` | 4 | `287,330` | `71,832.5` | `115` |
| `order_free_multi_target_g3_K16` | 3 | 79 | `96,779` (17b) | 4 | `16/16` | 4 | `342,756` | `21,422.2` | `360` |
| `order_free_multi_target_g3_K32` | 3 | 79 | `96,779` (17b) | 4 | `32/32` | 4 | `436,909` | `13,653.4` | `730` |

Order-Free CRT recovered exact subgroup orders up to the `35`-bit prime `24,713,882,777` at `g = 9`
without prior `#J` or `r` input, and achieved `19.89x` per-target FPM amortization from `K = 1`
(`271,571` FPM/target) to `K = 32` (`13,653.4` FPM/target) at `g = 3`. [pcc:unverified]

## 4. Parity, 2D Bi-Gray Finite-Difference Axis, & Adjoint Degree-Drop Verification

- **Pellet / Samuelson-Berkowitz / 2- & 3-Prime Cyclic NTT Parity (`g = 2..9`)**: `24/24` (`100%`)
  exact batch classification parity across all `8` genera (`192/192` divisors matching across
  division-free subresultant Pellet, division-free Samuelson-Berkowitz, 2-prime cyclic NTT, and
  3-prime Garner CRT cyclic NTT). [pcc:unverified]
- **2D Bi-Gray Finite-Difference Shift Axis (`g = 2..9`)**: `16/16` (`100%`) exact norm parity
  across all `8` genera (`128/128` shift steps) with strictly `0` field multiplications per Gray
  step (`bigray_gray_step_fmul == 0`) and `0` field multiplications per shift step
  (`fd_step_fmul == 0`). [pcc:unverified]
- **Generic Multi-Node Adjoint Plane-Pencil Degree Drop (`g = 3..9`)**: Exact
  `m * d - 2 * k - a` degree drop verified across all `7` genera (`g = 3, 4`: `1*5 - 2*1 - 1 = 2`;
  `g = 5, 6`: `2*6 - 2*4 - 1 = 3`; `g = 7`: `3*7 - 2*8 - 1 = 4`; `g = 8`: `4*8 - 2*13 - 1 = 5`;
  `g = 9`: `4*8 - 2*12 - 2 = 6`) on live ordinary nodal curves with every prescribed double point
  verified (`F = F_x = F_y = 0`, non-degenerate Hessian). [pcc:unverified]
- **Paired A/A Determinism Controls (`g = 2, 5, 7`)**: `3/3` exact bit-identical `d_hat`, `cold_fpm`,
  and `cold_jops` across repeated independent solves (`142,333`, `1,081,380`, and `15,896,737` FPM).
  [pcc:unverified]
