# Block labels for the Dickson roots

15 December 2026 · [PR #8387](https://github.com/isogeny-labs/crypto/pull/8387) · Fixed before outcomes

Use the [public prime and Dickson roots from #8386](../p61_dickson_parametrization_20261215/REPORT.md). Let T be all 1,024 roots and L the 486 roots that lift to the public curve. Use canonical residues from 0 through p−1. Work in the additive group of the **field**. No curve point sums or target inputs enter the tests. [pcc:unverified]

## One fixed coefficient

Let c be the smallest x in L for which −x is outside L. Stop if none exists. In the seventh power of the sum of the formal letters T except −c, test whether the coefficient at −c vanishes. Repeated letters and cancellation among included letters are allowed. We ask for existence, so count every matching partition of a word found by each check, with no inference about multiplicity. Do not replace c if the answer is positive. [pcc:unverified]

For a function on a product of finite sets, any sum of terms depending on at most two coordinates has alternating sum zero on each binary three-dimensional face. Check what the coefficient implies for a bijection onto either list and for partial lists. Give consequences only under explicit coverage assumptions. [pcc:unverified]

Use two deterministic native calculations. Each divides the 1,023 letters into two classes, visits all four-letter multisets from each class and tests the complementary sum in the support of **all** three-letter multisets. At least four of seven letters have the same class. Use different partitions, root generation and indexing implementations. Compare with direct enumeration on tiny positive and negative controls, including a case with repetitions. Compare both complete zero tests and the exact list lengths. If the fixed coefficient is nonzero, report that outcome and give no zero-based exclusion. [pcc:unverified]

## Further checks

Count the nonzero additive and multiplicative overlaps of the two sets, retaining the sign exceptions separately. Compare separable maps with the actual odd-exponent trace formula split into blocks. Check exact finite reconstructions, including baseline controls, and account for communication in the explicit construction. Assess what the shifted intersection estimate proves when the field grows. [pcc:unverified]

Use no random draws, tuning, benchmarks, external services or S3. Keep the arithmetic checks offline, one executable at a time, at most four workers each, a 12 GiB address-space cap and 1,200 seconds per executable. Retain errors. Publish enough to reproduce the exact checks in ordinary Git. This study makes no claim about an end-to-end speed or a complete counting method. [pcc:unverified]
