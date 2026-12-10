# Matroid point configurations

- Closure: **NEGATIVE** in the original report.
- The producer recorded 20 configurations, four each at 101, 103, 107, 109 and 113. [pcc:unverified]

The predictor counts bases in a model that defines rank as the number of distinct x-coordinates. The mean number of bases was 1.1. All 20 configurations contain eight points, so the response `sqrt(pi * 8 / 2)` has the same value, 3.5449077018110318, in every row. [Saved configurations](closure_result.json)

Pearson correlation is undefined when either variable has zero variance. The producer assigns 0.0 in that case, and its threshold gives the historical negative label. The observations leave the relationship between the model and measured discrete-log work unresolved. [Producer](run.py)
