# A second threshold for full column rank

Use the uniform injection model of [the validation proof](VALIDATION.md) at fixed m≥3, with fixed coefficient family and two or three independent targets. Write n for list size and λ₀=n^(m−1)/r. In this section full rigidity means that the annihilator of within-tag differences has **only** the inevitable label directions. Once the evaluation conclusions hold for distinct targets, this is equivalent to ker M=0 by [the rank identity](RANK.md).

At λ₀ of sufficiently large constant order, the target evaluations are already rigid while a positive fraction of the columns remain untouched with probability tending to one. For λ₀≤c log n, with c>0 sufficiently small, untouched columns still obstruct full rigidity with high probability. For λ₀≥C log n, with C sufficiently large and n=o(r), the whole matrix has full column rank with high probability. These are order estimates, with no claim about exact constants. For the upper assertion take two distinct target values. This includes the fixed-total three-tag and variable-total two-tag experiments.

## Untouched columns

For a lower bound on their number, ignore bucket colors and allow every distinct-position assignment to a target. Let Z count isolated points in this enlarged pool. Fix the targets. Given one point value v, at most C₀ r^(m−2) sets of m−1 other field values can complete it to a row. Choose the weight type, position for v, target and all but one other value. The last nonzero coefficient determines the remaining value.

Include each of the r−1 other values independently with probability p=2n/r for this comparison. The events of missing each completing set are decreasing. By positive association for product measure, their joint probability is at least

    (1−p^(m−1))^(C₀ r^(m−2)) ≥ exp(−C₁ λ₀).

See [Harris' inequality and the containment estimate](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec16-17.pdf). If the sample has at least n−1 points, keep a uniform n−1 of them. Otherwise take a fresh uniform sample, costing at most exp(−Ω(n)) by a binomial tail. The resulting ordered list after permutation has the correct conditional law. Deletion preserves isolation, giving E Z≥n(exp(−C₁ λ₀)−exp(−Ω(n))).

For concentration represent the sample by the first n positions of a random permutation. The number d_i of enlarged rows incident to a specified position has

    E d_i² = O(λ₀+λ₀²).

There are O(n^(m−1)) choices for one incident row, with probability O(1/r) each. Pairs on identical supports have boundedly many weight and tag choices per support and need only the same bound. For two different supports the two equations have rank two, giving O(1/r²) on the at most 2m positions under an injection. The loss from conditioning these finitely many positions to be distinct is bounded.

Expose the first n entries successively and apply the variance decomposition for conditional expectations. At step i couple an independent new choice from the remaining values by swapping i with a uniformly random position j≥i, possibly itself. Given the previous entries, the two choices of value at i are independent uniform and both completions have the right marginal laws. By Jensen, the variance contribution is at most half the expected squared change under that swap. Only rows touching i or j can change. The absolute change in Z is bounded by 2 plus m times the sum of the affected positions' old and new degrees, counting zero for j>n. For each fixed pair of indices both permutations are uniform. Summing gives Var Z=O(n(1+λ₀)²).

For λ₀ bounded, E Z is linear and Chebyshev proves the assertion. For λ₀≤c log n take C₁ c<1/4, so E Z grows at least as n^(3/4) up to a constant, still larger than the standard deviation by a diverging factor. The count for the bucket-restricted pool is at least Z. The argument is uniform in fixed targets, hence valid also for independent random draws. It does not assert simultaneous isolation for every possible target tuple.

## Full rigidity at the larger scale

Choose m validation buckets and m−1 anchor buckets with at least κ n positions each, as in the validation proof. Use l=floor(κ n) positions in each validation bucket and d=ceil(D₀ r^(1/(m−1))) in each anchor bucket. Now d=o(l). Let N=m l be the number of validation positions. The following steps use constants chosen in order. Fix a small support fraction η from the expansion argument first. Use the earlier validation argument with ε sufficiently small in terms of η and m. Then take the density constant C sufficiently large.

### No small nonempty support on the validation positions

For a fixed base weight vector a and one target t, with high probability every nonempty set I of s≤η N validation positions has a row using only validation positions which intersects I exactly once. Condition on the values at I. Choose a bucket containing at least s/m of them. Assign this bucket to the first coefficient, using the other m−1 validation buckets in any fixed order. The required residuals

    W = {t−a₁ X_i : i∈I in the chosen bucket}

number at least s/m because values are distinct. This choice of order is allowed because we may assign points to weight positions freely. For repeated weights, canonical ordering preserves the same row.

For k=m−1≥2, each residual has r^(k−1) ordered solutions before exclusions. Excluding the exposed values and equal coordinates loses O_m((s+1) r^(k−2)) per residual when k≥3. For k=2 an exceptional caveat is necessary. If the two coefficients sum to zero and the residual is zero, all its solutions have equal entries. Among any three nonzero coefficients over an odd prime field some pair has nonzero sum. Place that pair in the last two positions. Then at k=2 the equality removes at most one solution per residual. For k≥3 a coordinate equality is independent of the sum constraint since all coefficients are nonzero. These counts are uniform since s=o(r).

There remain at least l−s≥l/2 positions per other bucket if η≤1/(2m). Apply [the sampling lemma](VALIDATION.md) to get the bound

    C₂ exp(−c₂ min(s λ₀,n))                                    (3)

on absence of the required row, with constants depending only on m and κ. This estimate is conditional on the values at I alone.

Union over at most binom(N,s) candidate sets and the field targets. For the range s λ₀≤n use binom(N,s)≤(eN/s)^s and λ₀≥C log n. Taking C sufficiently large beats any fixed polynomial in n, including the target factor since r≤n^(m−1) in this range of density. For the other range choose η so small that η log(e/η)<c₂/2, using N≤n. Then the sum is exponentially small. The same lemma with one residual and no deleted positions shows, after a union over all r values and all choices of the omitted validation bucket, that **every** residue can be completed using the remaining m−1 buckets. This will handle columns outside the validation positions.

### Force the support to be small

For any vector in ker M put z=0 in [the validation proof](VALIDATION.md). The two distinct target values force the affine slope to vanish. If the fixed common total is nonzero, or if two totals differ, the affine intercept also vanishes. Thus its induced function f is nonzero on at most 2εr field values. At most εr/(4m) values are uncovered by anchor sums. The nonzero entries of the vector among validation positions must lie in the exceptional set of uncovered inputs or nonzero f values.

We need this set to have small empirical frequency **simultaneously** for all choices of anchor labels. Conditional on the anchors, every covered input has a fixed linear evaluation form on p₀=O_m(d) parameters. On any 2N sampled values, each zero pattern among covered inputs is determined by at most p₀ of them. Choose a basis of the forms with zero value. A covered form vanishes exactly when it is in their span within this sample, since every vanishing form was included before taking a basis. Uncovered inputs have a fixed status. Hence the number of possible patterns is bounded by

    Σ_{i≤p₀} binom(2N,i) = exp(o(N)).

Here p₀/N→0 suffices. Take a second disjoint uniform sample of N values from the remaining population after the validation sample. Conditional on the first sample, if a set of population size at most 3εr hits at least η N positions, select one such set deterministically. The expected second count is at most 4εN for large n. With ε<η/16 the second count is at most η N/2 with probability at least 1/2. Conversely, conditional on the paired samples up to independent swaps within each pair, any fixed pattern has probability exp(−Ω(η² N)) of such a count difference by the independent bounded differences inequality. The trace bound permits a union over all patterns. This proves that the exceptional set of every relevant assignment covers fewer than η N validation positions with high probability. The argument uses the anchors first and does not condition the sampling law on validation success.

Now a nonempty validation support of a kernel vector would have a row meeting it exactly once by (3). Such a row cannot sum to zero on the labels. Thus all validation labels vanish. For every other column, omit its bucket if it is a validation bucket, or omit any one otherwise. Complete the column to the chosen target by the remaining m−1 validation buckets. The coefficient on that column is nonzero, so its label also vanishes. This proves ker M=0 and the asserted full rigidity.

[Small isolation, swap, overlap and support checks](sampling.py) · [Results](sampling.txt) · [Linear trace checks](validation.py)
