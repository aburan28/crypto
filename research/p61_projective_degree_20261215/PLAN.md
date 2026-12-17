# A second way to count the moving zeros

15 December 2026 · [PR #8408](https://github.com/isogeny-labs/crypto/pull/8408) · [pcc:unverified]

The earlier [degree proof](../p61_excluded_fibers_20261215/REPORT.md) uses a normalized cover. Try the binary quadratic addition formula instead. Track the parameter degree of the homogeneous resultant, the number of output factors at infinity for generic input, and the orders of the first surviving coefficient at zero and infinity. Compare the signed exterior count to the earlier inequality and the mean allowance required by [#8407](../p61_interval_population_20261215/REPORT.md). [pcc:unverified]

## Checks before accepting the argument

- Require a nonzero binary form on **every** fiber, including coincident inputs, a branch input and infinity. For a generic constant sum require an argument using the odd order and disjoint simple branch sets. Distinguish other characteristics and curves outside these assumptions. [pcc:unverified]
- Compute in the two fixed examples of [#8402](../p61_excluded_fibers_20261215/geometry.csv), both with A = B = 1. Use the repeated labels (1,2,1,2) modulo 7 and the distinct labels (1,4,2,3) modulo 101. Record the full output, at least the first surviving coefficient as a polynomial, its degree, both endpoint orders, and the remaining degree. Expect generic infinity exponents 2 and 0 and exterior degrees 24 and 16. Check that evaluation before removing a constant factor fails on the first example. These checks have deterministic inputs and no timing component. [pcc:unverified]
- Test the order accounting and the numerical implication for P-61 in Lean. Keep geometric and polynomial facts outside the formal statement visible. Stop and record any discrepancy in multiplicity or degree before applying the inequality to the population model. [pcc:unverified]

The result can justify one input of the cost estimate. It gives no implementation or time for preprocessing, unsuccessful calls, witness checks, collection, linear algebra, verification or a matched comparison. The exact Dickson question stays separate. No change to any benchmark is proposed. [pcc:unverified]
