# Analysis (mechanical; every number [pcc:unverified])

## Census: mean exact m = 2 coverage over translation frames

| k | t | E mean (n) | E' mean (n) | E'/E [95 % CI] | A/A E2/E [95 % CI] | L3 E.x | L3 Ep.x |
|--:|--:|--:|--:|:--|:--|--:|--:|
| 16 | 4 | 16.00 (20) | 22.00 (20) | 1.375 [1.059, 1.820] | 1.275 [0.984, 1.686] | 18.99 | 23.21 |
| 16 | 5 | 67.80 (20) | 71.10 (20) | 1.049 [0.815, 1.342] | 1.122 [0.904, 1.408] | 69.86 | 78.15 |
| 16 | 6 | 264.60 (20) | 282.70 (20) | 1.068 [0.922, 1.226] | 0.982 [0.861, 1.118] | 267.58 | 283.30 |
| 18 | 4 | 20.60 (20) | 23.80 (20) | 1.155 [0.824, 1.580] | 0.820 [0.599, 1.119] | 19.03 | 22.95 |
| 18 | 5 | 84.40 (20) | 64.90 (20) | 0.769 [0.633, 0.959] | 0.891 [0.713, 1.123] | 70.56 | 77.64 |
| 18 | 6 | 295.90 (20) | 290.90 (20) | 0.983 [0.851, 1.123] | 0.930 [0.816, 1.054] | 268.79 | 284.63 |
| 20 | 4 | 14.70 (20) | 21.40 (20) | 1.456 [1.114, 1.913] | 1.190 [0.870, 1.577] | 18.87 | 23.32 |
| 20 | 5 | 71.30 (20) | 75.10 (20) | 1.053 [0.863, 1.279] | 1.039 [0.845, 1.295] | 70.98 | 78.24 |
| 20 | 6 | 267.80 (20) | 297.90 (20) | 1.112 [0.946, 1.309] | 1.031 [0.903, 1.176] | 269.89 | 284.64 |

## F4 cost per target (counted field_ops) and derived cost per relation

| k | t | E ops/target | E' ops/target | E'/E [95 % CI] | descriptors equal | cost/relation E'/E [95 % CI] (transport charged) | transport share of E' cost |
|--:|--:|--:|--:|:--|:--|:--|--:|
| 16 | 4 | 1.355e+07 | 1.355e+07 | 1.000 [1.000, 1.000] | True | 0.727 [0.545, 0.907] | 1.92e-06 |
| 16 | 5 | 2.396e+08 | 2.396e+08 | 1.000 [1.000, 1.000] | True | 0.954 [0.756, 1.217] | 1.09e-07 |
| 16 | 6 | 3.768e+09 | 3.768e+09 | 1.000 [1.000, 1.000] | True | 0.936 [0.819, 1.076] | 6.90e-09 |
| 18 | 4 | 1.157e+07 | 1.157e+07 | 1.000 [1.000, 1.000] | True | 0.866 [0.635, 1.174] | 2.51e-06 |
| 18 | 5 | 2.023e+08 | 2.023e+08 | 1.000 [1.000, 1.000] | True | 1.300 [1.065, 1.572] | 1.43e-07 |
| 18 | 6 | 3.031e+09 | 3.031e+09 | 1.000 [1.000, 1.000] | True | 1.017 [0.884, 1.169] | 9.57e-09 |
| 20 | 4 | 1.157e+07 | 1.157e+07 | 1.000 [1.000, 1.000] | True | 0.687 [0.526, 0.871] | 2.77e-06 |
| 20 | 5 | 2.023e+08 | 2.023e+08 | 1.000 [1.000, 1.000] | True | 0.949 [0.775, 1.141] | 1.58e-07 |
| 20 | 6 | 3.031e+09 | 3.031e+09 | 1.000 [1.000, 1.000] | True | 0.899 [0.758, 1.057] | 1.06e-08 |

## Engine hit rate against the exact census (frame j = 0)

| k | t | arm | targets | hits | expected | z |
|--:|--:|:--|--:|--:|--:|--:|
| 16 | 4 | E | 200 | 1 | 0.3 | 1.31 |
| 16 | 4 | Ep | 200 | 1 | 0.4 | 0.85 |
| 16 | 5 | E | 200 | 1 | 0.9 | 0.13 |
| 16 | 5 | Ep | 200 | 0 | 1.5 | -1.21 |

## Predictions

- **P1_census_matches_L3**: held [pcc:unverified]
- **P2_Ep_over_E_coverage**: FAILED [pcc:unverified]
- **P3_cost_per_target_ratio**: held [pcc:unverified]
- **P4_cost_per_relation_Ep_below_E**: FAILED [pcc:unverified]
- **P5_engine_hits_match_census**: held [pcc:unverified]
- **P6_AA_E_vs_E**: held [pcc:unverified]
- **P7_binary_and_recorded_cells**: FAILED or missing () [pcc:unverified]
- instrument_valid: False
- verdict: instrument not validated: no verdict [pcc:unverified]
