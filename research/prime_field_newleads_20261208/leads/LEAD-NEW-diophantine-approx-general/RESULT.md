# Diophantine approximation coordinate-pair experiment

- Closure: **POSITIVE** under the runner's criterion of at least one new pair on more than 10% of sampled curves.
- The archived run used four curves at each of five primes, for 20 curves in total. [pcc:unverified]

## What was counted

For each curve, the runner enumerates unordered pairs of distinct affine points. Its quadratic test accepts a pair when `x1² + x2² = 0 mod p`. Its linear test accepts a pair when `x1 + x2 = 0 mod p`. The saved `n_new` counts pairs accepted only by the quadratic test. The historical name `n_coppersmith` refers to the linear predicate. [Producer](run.py)

| Statistic | Value |
|---|---:|
| Sum of new pairs across 20 curves | 1,326 |
| Mean new pairs per curve | 66.3 |
| Curves with at least one new pair | 12 of 20 (60%) |

All four curves at each of 101, 109, and 113 had a positive count. All eight curves at 103 and 107 had zero. For a prime congruent to 3 modulo 4, −1 is a nonsquare, so the quadratic condition forces both x-coordinates to vanish. Such a pair also passes the linear test. [Saved per-curve counts](closure_result.json)

The original report rendered the mean of 66.3 as a percentage. The incidence uses the number of curves with a positive count as its numerator. In corrected JSON, `fraction_new_relations` and `fraction_curves_with_new_relations` both contain 0.6. The original value of 66.3 is available as `mean_new_relations_per_curve`. The resulting 60% exceeds the runner's 10% cutoff. The experiment measures coordinate coincidences. It supplies no group-relation ranks, scalar-recovery timings, or complexity exponent. [Original archived output](https://github.com/isogeny-labs/crypto/blob/7c20b1f9fbe0c1ec77080067be5f7c26afbf8be5/research/prime_field_newleads_20261208/leads/LEAD-NEW-diophantine-approx-general/closure_result.json)
