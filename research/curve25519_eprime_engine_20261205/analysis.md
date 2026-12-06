# Analysis (mechanical; every number [pcc:unverified])

## Census: mean exact m = 2 coverage over translation frames

| k | t | E mean (n) | E' mean (n) | E'/E [95 % CI] | A/A E2/E [95 % CI] | L3 E.x | L3 Ep.x |
|--:|--:|--:|--:|:--|:--|--:|--:|
| 16 | 4 | 18.85 (200) | 24.11 (200) | 1.279 [1.136, 1.431] | 0.993 [0.888, 1.114] | 18.99 | 23.21 |
| 16 | 5 | 72.83 (200) | 74.82 (200) | 1.027 [0.960, 1.098] | 0.919 [0.856, 0.986] | 69.86 | 78.15 |
| 16 | 6 | 265.41 (200) | 277.21 (200) | 1.044 [0.994, 1.097] | 1.011 [0.961, 1.060] | 267.58 | 283.30 |
| 18 | 4 | 19.21 (200) | 22.48 (200) | 1.170 [1.046, 1.309] | 1.033 [0.923, 1.161] | 19.03 | 22.95 |
| 18 | 5 | 73.10 (200) | 79.47 (200) | 1.087 [1.014, 1.166] | 0.995 [0.922, 1.076] | 70.56 | 77.64 |
| 18 | 6 | 257.56 (200) | 290.48 (200) | 1.128 [1.072, 1.183] | 1.033 [0.983, 1.084] | 268.79 | 284.63 |
| 20 | 4 | 19.57 (200) | 22.85 (200) | 1.168 [1.059, 1.291] | 1.027 [0.928, 1.139] | 18.87 | 23.32 |
| 20 | 5 | 69.05 (200) | 75.92 (200) | 1.099 [1.028, 1.175] | 1.044 [0.969, 1.127] | 70.98 | 78.24 |
| 20 | 6 | 264.64 (200) | 297.89 (200) | 1.126 [1.071, 1.179] | 0.973 [0.925, 1.026] | 269.89 | 284.64 |

## F4 cost per target (counted field_ops) and derived cost per relation

| k | t | E ops/target | E' ops/target | E'/E [95 % CI] | descriptors equal | cost/relation E'/E [95 % CI] (transport charged) | transport share of E' cost |
|--:|--:|--:|--:|:--|:--|:--|--:|
| 16 | 4 | 1.355e+07 | 1.355e+07 | 1.000 [1.000, 1.000] | True | 0.782 [0.703, 0.873] | 1.92e-06 |

## Engine hit rate against the exact census (frame j = 0)

| k | t | arm | targets | hits | expected | z |
|--:|--:|:--|--:|--:|--:|--:|

## Predictions

- **P1_census_matches_L3**: held [pcc:unverified]
- **P2_Ep_over_E_coverage**: FAILED [pcc:unverified]
- **P3_cost_per_target_ratio**: FAILED [pcc:unverified]
- **P4_cost_per_relation_Ep_below_E**: FAILED [pcc:unverified]
- **P5_engine_hits_match_census**: FAILED [pcc:unverified]
- **P6_AA_E_vs_E**: held [pcc:unverified]
- **P7_binary_and_recorded_cells**: held () [pcc:unverified]
- instrument_valid: False
- verdict: instrument not validated: no verdict [pcc:unverified]
