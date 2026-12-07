# Decomposition-finder benchmark (m = 6), 2026-12-04

Question: how close is a practical 6-sum finder to the n^{1/6} oracle budget that
cube-root IC needs (m=6, B=n^{1/6}, oracle <= n^{1/6})?

Method: prime-order curves y^2=x^3-3x+1 at p = 2^20, 2^24, 2^28, 2^32; factor base
= first B points with small x; B = ceil(3 p^{1/6}) so that the 6-multiset coverage
C(B+5,6) ~ p (B = p^{1/6} alone covers only ~1/720 of the group). MITM 3+3:
build all 3-sums, then for a random target scan the table and test R-s in table.

| bits | p | B | 3-sum table | ops per decomposition | found |
|---:|---:|---:|---:|---:|---:|
| 20 | 524,353 | 27 | 3,646 | 5,018 | 18/20 |
| 24 | 8,388,619 | 43 | 14,138 | 21,025 | 16/20 |
| 28 | 134,217,877 | 68 | 54,727 | 71,684 | 18/20 |
| 32 | 2,147,484,083 | 108 | 215,801 | 300,323 | 17/20 |

Fitted exponent on p: **0.487** (birthday 0.5; cube-root oracle budget 0.167).

Reference points from the repo: 2-LP homomorphic grid total alpha = 0.554
(24..39b), graph+LA alpha = 0.336; Semaev/Groebner is not a box-constrained
finder (the system's solution set is a high-dimensional family and the box
filter is exponential; S6 rank 68 / S7 rank 425 still exponential in m).

Conclusion: the best practical decomposition finder is at p^{0.49}, a factor
p^{1/3} above the p^{1/6} budget. Closing that gap is the entire problem; the
2-LP grid's graph+LA at p^{0.336} suggests the decomposition step, not the
algebra, is where a 3-LP extension should be tried next.
