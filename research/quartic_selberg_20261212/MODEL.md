# Frozen design for the fractional sieve

Follow-up to [#7933](https://github.com/isogeny-labs/crypto/pull/7933). Target removal of the three log-log powers at both original tests. Also test a second band of regular split indicators for a fractional log saving and disjoint line bands for the shorter list. No performance timings, randomness or inferred asymptotic fits. [pcc:unverified]

## Exact local models

For each odd prime $q=3,5,7,11,13,17$ and every nonzero multiplier $m$, enumerate all monic cubics $h$ modulo $q$. Retain the squarefree reciprocal sextics $X^3 h(X+m/X)$. Compare a sextic derivative gcd with cubic discriminant and the self-pair condition. Classify cycles of degrees one through three by the sign of the norm of $u^2-4m$ on that cycle. Check the signed cycle distribution independently by counts in extension fields, subtracting smaller degrees. Require exact agreement, including zero cells. Check the signed trace against the difference of the numbers of rational sextic and cubic roots.

For every row compute the regular probability by summing reciprocal centralizer sizes, the fully split regular probability and the mean of the reciprocal factor using the worst value on the complement. Use exact rationals. Verify the fully split probability independently by split-pair selection. Require a nonzero irregular complement and a nonzero split count somewhere. Report $q,m$, regular cubic count, probabilities and mean. Track the largest scaled discrepancy $q^2|\mathrm{mean}-1|$ in the grid without fitting a limiting constant. Require a discrepancy when replacing the regular probability by the fraction of eligible cubics among all cubics.

## Fractional sieve

Use four labels $7,11,13,17$ and nominal densities $g_q=3/q$ with support levels $16,100,1000,17017$. These rational weights are a stand-alone Selberg identity check. For each level check the normalization, coefficient bounds, reciprocal quadratic minimum, vanishing of the cross derivative in every free coordinate, and equality at the full level. Compare evaluation by the lcm form and by the complete probability space of subsets for all $4^4$ lists of local probabilities chosen from $0,g_q,1/2,1$. Require the majorant to hold including at the extremes. Report supported terms, tests, equality cases and minimum. Demonstrate failure of a first-order inclusion-exclusion truncation with multiple certain removals.

## Mixed moments and exponents

* For each of one and five disjoint line bands use independent synthetic copies of the eight-entry binary line model, with fair bits, and a separate four-bit fair indicator band. Verify the mean of the nonnegative score by direct local enumeration and by first and pair moments. Multiply by a fractional sieve score on a separate four-label panel. Check the tensor expectation by exact factored sums. Require a discrepancy when reusing the same random band twice. Include a sparse eight-entry list with a single entry 8 to show why centering alone is insufficient. Report rational expectations and discrepancies.
* Check by exact rationals that a cutoff exponent $1/22$ can be realized with one band and that the five-band variant fits inside $1/100$. Use the shell threshold $6/(5\cdot22)$ and slope $8/11$ for the product of the scales. Check the smallest and largest shells, the fixed-trace and hit costs, the bad pencils, the log budget with sieve level $(\log p)^{1/10000}$ and small-prime cutoff its $1/16$ power. Test the added splitting band at $(\log p)^{1/23}$, and the pointwise small-prime fallback at $(\log p)^{1/22}$. Compare overspending choices of sieve level or rank bound. Report all margins.

Run clean native Rust with overflow checks and warnings denied. Include #7933 and the seven-package chain of earlier controls. Keep computational checks separate from the analytic and geometric proof.
