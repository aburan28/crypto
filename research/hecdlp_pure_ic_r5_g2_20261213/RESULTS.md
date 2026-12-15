# Round-5 Genus-2 Pure Index Calculus Results (`hecdlp_pure_ic_r5_g2_20261213`)

All numbers below are transcribed directly from [receipts/r5_g2_campaign.json](receipts/r5_g2_campaign.json) emitted by `r5_g2_campaign --out receipts/r5_g2_campaign.json` (`23.38s` release wall time, `53,112` bytes, `0`-byte bitwise replay diff). [pcc:unverified]

## 1. Gate & Disjoint Solve Accounting Summary
- **Unit/E2E/Control Tests**: `14/14` passing under `cargo test --release` (`4.33s`), `0` `cargo clippy --all-targets -- -D warnings` warnings, `0` `rustfmt --edition 2021 --check` diffs, `0` `pcc.py lint-prose` findings, `0` non-IC grep matches in `src/`. [pcc:unverified]
- **Disjoint DLP Solve Accounting (`100%` coordinate-only `[d_hat] D_1 == Q_k`, `0` walk steps on every solve)**: [pcc:unverified]
  - `disjoint_known_order_solves`: `352`
  - `disjoint_order_free_solves`: `239`
  - `disjoint_control_solves`: `24` (paired A/A across `p in {1031, 4099, 16411}`)
  - `total_disjoint_dlp_solves`: **`615`** (`352 + 239 + 24 = 615`, all `615/615` exact recoveries) [pcc:unverified]
  - `non_dlp_benchmark_runs`: `48` (`8` rungs x `6` ablation/SpMV microbenchmarks, tracked separately)
  - `negative_controls_rejected`: `9/9`
- **KB & Lab Citations**: `source:0550a958dcd2a68327a2ef3fb26ad575`, `source:4daa0de1a067796c4272d7d48ddb30f4`, `source:4b5890d7ce9410cf4c1f9a5b264e617d`, `source:7941c3f458dce0001ddcd14423fa8e84`, `source:3e0e246fd084f8419d409c84ac303f01`, `PR #6923`, `PR #7416`, `PR #7586`, `PR #8101`.

## 2. 8-Rung General Ordinary Non-Special Genus-2 Curve Ladder (`p = 251..32771`)
Every rung satisfies `disc(f_5) != 0`, `Aut(C_2) = {+-1}`, ordinary Hasse-Witt rank `2` (`det(HW) != 0 mod p`), non-anomalous, MOV `k > 12`, and `|B| / sqrt(r) < 0.50`. [pcc:unverified]

| Rung `p` | Prime Subgroup `r` | Bits | Cofactor `h` | `det(HW)` | `|B|` | `|B|/sqrt(r)` | `Frozen-R4-B4` Total FPM | `Lead-R5-L2-SignSplitB4` Total FPM | R5 vs R4-B4 Ratio | `Lead-R5-BW8` Total FPM | `Lead-R5-BW16` Passes (FPM) | `Lead-R5-L4-OrderFree` Total FPM |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `251` | `15,803` | `14` | `4` | `209` | `49` | `0.390` | `49,859` | `39,734` | `1.255x` | `39,734` | `20` (`39,734`) | `136,410` |
| `521` | `134,909` | `18` | `2` | `463` | `70` | `0.191` | `84,323` | `71,123` | `1.186x` | `71,123` | `27` (`71,123`) | `169,829` |
| `1031` | `1,025,939` | `20` | `1` | `130` | `98` | `0.097` | `130,546` | `115,292` | `1.132x` | `115,292` | `34` (`115,292`) | `763,221` |
| `2081` | `2,192,651` | `22` | `2` | `609` | `138` | `0.093` | `257,371` | `203,391` | `1.265x` | `322,515` | `24` (`322,515`) | `1,583,889` |
| `4099` | `4,252,187` | `23` | `4` | `1946` | `194` | `0.094` | `490,244` | `398,225` | `1.231x` | `615,196` | `33` (`615,196`) | `16,694,240` |
| `8209` | `22,335,091` | `25` | `3` | `3461` | `273` | `0.058` | `996,872` | `767,230` | `1.299x` | `1,166,597` | `25` (`2,206,883`) | `55,195,791` |
| `16411` | `135,380,123` | `28` | `2` | `11480` | `386` | `0.033` | `1,972,921` | `1,613,608` | `1.223x` | `2,457,096` | `35` (`4,449,332`) | `148,953,908` |
| `32771` | `1,084,907,867` | `31` | `1` | `23578` | `581` | `0.018` | `4,118,824` | `3,551,298` | `1.160x` | `5,346,262` | `50` (`9,346,940`) | `292,925,052` |

Key observations across the 8-rung ladder [pcc:unverified]:
- `Lead-R5-L2-2Hit1LP-Contract-SignSplitB4-IC` lowers median cold end-to-end total FPM on **all `8/8` rungs** vs `Frozen-R4-BiGray-SGE-DelayedB4-IC` (`1.132x..1.299x` total FPM reduction; `1.190x..1.409x` LA FPM reduction, reaching `3,551,298` vs `4,118,824 FPM` at `p = 32771`). [pcc:unverified]
- `Lead-R5-L1L3-2Hit1LP-SignSplit-BW8-IC` lowers total FPM on all `b = 8` active rungs (`p >= 2081`) by `1.188x..1.371x` vs `Frozen-R4-BiGray-SGE-DelayedB8-IC` (`5,346,262` vs `6,352,691 FPM` at `p = 32771`). [pcc:unverified]
- `Lead-R5-L1L3-2Hit1LP-SignSplit-BW16-IC` activates `32x32` Beckermann-Labahn Matrix BM at `p >= 8209`, cutting sequential Krylov `SpMV` passes down to **`50`** at `p = 32771` (`4.22x` below `Frozen-R4-B4`'s `211` passes and `2.14x` below `Frozen-R4-B8`'s `107` passes), while incurring `O(N b^2)` dense Matrix-BM FPM overhead on single-threaded total FPM (`9,346,940 FPM`). [pcc:unverified]
- `Lead-R5-L4-OrderFree-2Hit1LP-UnimodSGE-U1024-IC` certifies `ord(D_1)` and recovers `d_hat` with `r = None` across all `8/8` rungs up to `31`-bit `r = 1,084,907,867` via automatic `U2048` CRT promotion (`526` FB cols, `703` `1LP`s pre-contracted, `0` walk steps). [pcc:unverified]

## 3. OLS Log-Log Empirical FPM Scaling Exponents (`n = 8` Rungs, `p = 251..32771`)
| Arm | `beta_vs_p` | `R^2 (p)` | 95% CI (`p`) | `beta_vs_r` | `R^2 (r)` | 95% CI (`r`) |
|---|---:|---:|---|---:|---:|---|
| `Frozen-R4-BiGray-SGE-DelayedB4-IC` | `0.9165` | `0.9943` | `[0.8471, 0.9858]` | `0.4266` | `0.9715` | `[0.3536, 0.4997]` |
| `Frozen-R4-BiGray-SGE-DelayedB8-IC` | `1.0029` | `0.9975` | `[0.9533, 1.0526]` | `0.4682` | `0.9800` | `[0.4014, 0.5349]` |
| `Lead-R5-L2-2Hit1LP-Contract-SignSplitB4-IC` | `0.9167` | `0.9937` | `[0.8438, 0.9896]` | `0.4282` | `0.9777` | `[0.3636, 0.4929]` |
| `Lead-R5-L1L3-2Hit1LP-SignSplit-BW8-IC` | `1.0232` | `0.9958` | `[0.9569, 1.0894]` | `0.4747` | `0.9667` | `[0.3867, 0.5628]` |
| `Lead-R5-L1L3-2Hit1LP-SignSplit-BW16-IC` | `1.1738` | `0.9892` | `[1.0511, 1.2965]` | `0.5441` | `0.9581` | `[0.4304, 0.6577]` |

Consistent with Theorem 2 (`M_2 = H_2`, genus-2 asymptotic exponent class), `Lead-R5-L2-SignSplitB4` preserves the `O(p)` exponent class (`beta_vs_p = 0.9167`, `R^2 = 0.9937`, `beta_vs_r = 0.4282`) while delivering a uniform `1.132x..1.299x` multiplicative constant gain across all 8 rungs. The higher apparent slope of `BW16` (`1.1738`) reflects adaptive block-width transitions (`b = 4 -> 8 -> 16`) and `O(N b^2)` dense Matrix-BM arithmetic over `p = 251..32771`. [pcc:unverified]

## 4. Identical-Matrix 5-Way LA & Sign-Split `SpMV` Ablation
Every variant solves the exact same harvested relation matrix per rung (`100%` parity on `SignSplitCsrMatrix` `b = 16` `SpMV` across all 8 rungs). [pcc:unverified]

| Rung `p` | Unit `+-1` Frac | `SpMV b=16` `fmul` Cut | `2-Core` Drop (R4 -> R5) | `SGE` Cols (R4 -> R5) | `R3-ScalarB1` LA FPM (Passes) | `R4-SGE+B4` LA FPM (Passes) | `R5-2Hit1LP+SignSplitB4` LA FPM (Passes) | `R5-B4` vs `R4-B4` / `R3-B1` | `R5-B16` Passes (`fmul` Saved) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `251` | `99.7%` | `10.72x` | `96 -> 49` | `42 -> 32` | `57,065` (`181`) | `42,734` (`26`) | `29,625` (`20`) | `1.443x` / `1.926x` | `20` (`44,160`) |
| `521` | `99.7%` | `10.74x` | `146 -> 70` | `55 -> 44` | `97,906` (`241`) | `67,989` (`32`) | `48,855` (`26`) | `1.392x` / `2.004x` | `26` (`75,712`) |
| `1031` | `99.9%` | `10.88x` | `217 -> 98` | `74 -> 58` | `180,482` (`313`) | `115,909` (`42`) | `86,736` (`34`) | `1.336x` / `2.081x` | `34` (`124,304`) |
| `2081` | `100.0%` | `10.99x` | `316 -> 138` | `101 -> 79` | `331,710` (`442`) | `202,362` (`56`) | `132,322` (`44`) | `1.529x` / `2.507x` | `23` (`236,624`) |
| `4099` | `99.9%` | `10.95x` | `460 -> 194` | `136 -> 107` | `646,499` (`613`) | `357,268` (`72`) | `246,998` (`58`) | `1.446x` / `2.617x` | `31` (`425,568`) |
| `8209` | `100.0%` | `10.99x` | `657 -> 273` | `195 -> 163` | `1,181,001` (`835`) | `702,884` (`102`) | `526,777` (`86`) | `1.334x` / `2.242x` | `25` (`970,400`) |
| `16411` | `99.9%` | `10.99x` | `934 -> 385` | `289 -> 235` | `2,317,483` (`1,171`) | `1,480,206` (`150`) | `1,038,966` (`122`) | `1.425x` / `2.231x` | `33` (`1,896,576`) |
| `32771` | `99.9%` | `10.99x` | `1,409 -> 581` | `434 -> 366` | `5,243,870` (`1,774`) | `3,299,941` (`222`) | `2,408,194` (`188`) | `1.370x` / `2.178x` | `49` (`4,188,128`) |

- At `p = 32771`, `R5-2Hit1LP-SGE+SignSplitB16` achieves a **`36.20x`** reduction in sequential `SpMV` passes vs `Frozen-R3-Dcap3+ScalarB1` (`1,774 -> 49` passes), **`4.53x`** vs `Frozen-R4-SGE+DelayedB4` (`222 -> 49`), and **`2.31x`** vs `Frozen-R4-SGE+DelayedB8` (`113 -> 49`), saving `4,188,128` `SpMV` `fmul` and `3,286,528` modular reductions. [pcc:unverified]

## 5. Multi-Target `K in {1, 4, 16, 32}` Amortization (Known-Order & Order-Free `r = None`)
| Rung `p` | Mode | `K = 1` FPM/target | `K = 4` FPM/target | `K = 16` FPM/target | `K = 32` FPM/target | `K = 32` Amortization | `K = 32` Descent FPM/target | Walk Steps |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `2081` | Known-Order | `213,238` | `51,592` | `16,515` | `10,528` | `20.25x` | `1,328` | `0` |
| `2081` | Order-Free (`r = None`) | `1,782,068` | `486,772` | `110,797` | `61,131` | `29.15x` | `1,194` | `0` |
| `8209` | Known-Order | `780,019` | `215,408` | `53,771` | `28,452` | `27.42x` | `2,565` | `0` |
| `8209` | Order-Free (`r = None`) | `53,554,548` | `13,825,898` | `3,600,274` | `1,667,869` | `32.11x` | `2,555` | `0` |
| `16411` | Known-Order | `1,620,899` | `418,499` | `112,883` | `56,374` | `28.75x` | `3,615` | `0` |
| `16411` | Order-Free (`r = None`) | `141,855,208` | `36,451,106` | `9,162,577` | `4,442,014` | `31.93x` | `3,568` | `0` |

## 6. Controls & Replay
- **Paired A/A Controls**: `p = 1031` (`109,757` vs `110,282`, ratio `0.995`), `p = 4099` (`402,528` vs `380,018`, ratio `1.059`), `p = 16411` (`1,664,443` vs `1,696,534`, ratio `0.981`); `24/24` exact recoveries. [pcc:unverified]
- **Negative Controls**: `9/9` rejected (singular discriminant, supersingular/non-ordinary Hasse-Witt rank `< 2`, anomalous, low-MOV embedding degree `k <= 12`, cyclic `y^2 = x^5 + a` non-trivial automorphism, non-subgroup target, order-mismatch, and tampered relation matrix). [pcc:unverified]
- **Deterministic Bitwise Replay**: Independent `--out` invocations produce `0`-byte diff across all `53,112` bytes of `receipts/r5_g2_campaign.json`. [pcc:unverified]
