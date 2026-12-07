# Post-hoc diagnostics (not frozen; arm `Q_diem_2lp+alg+sge(8,3)`)

| q | attempts (sorted, 1 per run) | mean la_mul | mean la_mul per attempt |
|--:|---|--:|--:|
| 4099 | [1, 1, 1, 1, 2, 2] | 4.04e+05 | 3.06e+05 |
| 8209 | [1, 1, 2, 4, 5, 7] | 2.15e+06 | 6.39e+05 |
| 16411 | [1, 1, 2, 3, 3, 4] | 2.95e+06 | 1.24e+06 |
| 32771 | [1, 1, 1, 3, 4, 5] | 5.55e+06 | 2.26e+06 |
| 65537 | [1, 2, 2, 3, 3, 5] | 1.11e+07 | 4.14e+06 |
| 131101 | [3, 4, 7, 8, 19] | 6.23e+07 | 8.09e+06 |

| quantity | window | exponent [run 95%] |
|---|---|---|
| attempts | all | 0.350 [0.178, 0.506] |
| attempts | main | 0.279 [0.021, 0.532] |
| attempts | to65537 | 0.159 [-0.031, 0.330] |
| la_mul | all | 1.268 [1.107, 1.407] |
| la_mul | main | 1.164 [0.941, 1.403] |
| la_mul | to65537 | 1.095 [0.900, 1.276] |
| la_per_attempt | all | 0.931 [0.900, 0.958] |
| la_per_attempt | main | 0.907 [0.870, 0.935] |
| la_per_attempt | to65537 | 0.934 [0.883, 0.974] |
| total3 | all | 1.032 [0.936, 1.128] |
| total3 | main | 1.012 [0.869, 1.168] |
| total3 | to65537 | 0.900 [0.799, 1.010] |
| total3_one_attempt | all | 0.916 [0.862, 0.973] |
| total3_one_attempt | main | 0.904 [0.824, 0.997] |
| total3_one_attempt | to65537 | 0.850 [0.779, 0.923] |
