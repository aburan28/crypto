# From robust tests to a short lifted certificate

Assume the [population and theorem](ROBUST.md). Write n for the observed anchor count. It has mean U and variance ≤U by the pair law. Abort if n>n₀=ceil(2U). Charge the full trial caps below even on abort. All tests use only the supplied public point laws, tags and pool seeds. No goodness test is required.

## An isolation experiment

Let a set of distinct visible witness strings of length l have size h≤H, with integer H≥1. The predicate may also use hidden existential fields. Take a prime P′ larger than 2^l and 8H. Hash the visible integer y to ay+b′ modulo P′ with independent uniform coefficients, **including zero slope**. Restrict to an image below floor(P′/(2H)). Let θ denote that cutoff divided by P′. Each pair of different strings has independent uniform images by invertibility of the two-by-two system. Thus for each particular string

    Pr[alone] ≥ θ(1−(h−1)θ) ≥ 1/(8H).

Decide whether the restricted set is nonempty. If so use at most l further decisions, each asking for an extension of the current prefix by 0, choosing 1 when necessary. Return this single string. With many strings in the bucket any tie rule is allowed. For any desired subset of size d the output lands there with probability at least d/(8H), since singleton events are disjoint. Empty sets cost a decision too. This elementary isolation argument needs no counting over projected assignments and gives a lower bound even under arbitrary multiplicities of hidden extensions. The arithmetic permutation used for the anchor law remains as in G25.

## Control selection

Use one fixed-width word containing the sorted pool numbers, canonical point encodings, tag, sign and uniquely encoded residual. It tests just the raw control conditions. Use H=ceil(b J X), where J and X are defined in [the population](ROBUST.md). This upper bound on h holds except with probability ≤1/b by Markov. It is a computable threshold from the input parameters. Integer ceilings involving rational expectations are taken exactly. The experiment checks separation **after** returning a word. Keep all m rows of (1) on success. Charge an experiment on every empty, unseparated, repeated or redundant outcome.

Write the rows as [B | Hₜ], with entries (1,s) at the corresponding occurrences in B, and σe_i in the tag part Hₜ. For the sampled rows define

    g = rank[B | Hₜ] − rank B = q − dim{z : Bθ=Hₜz for some θ}.

The identity follows by passing the tag map to the quotient by the column space of B. Always g≤1 since Y₀ is unavoidable. A nonzero tag part after eliminating B proves g=1. Keep the basis of original independent B rows and the offending row. Solving for this row in the basis verifies the dependence using at most 2n+1 originals. We need no lower bound on the individual rank of B.

Fix a seed satisfying the robust claim, both count caps, and the target conditions. At any history with g=0 choose for analysis a surviving assignment with z outside Y₀. More than X/b¹⁴ separated controls contradict it. A fresh isolation experiment hits one of them with conditional probability at least

    X/(8 b¹⁴ H) ≥ 1/(16 b¹⁵ J)

for large r. At least one row in that bundle lies outside the entire current augmented row span, since the old rows annihilate (θ,−z). The choice of assignment need never be made by the algorithm. It depends on the history, while the robust event holds for every assignment before running the experiments.

Allow 2n₀+q blocks of ceil(64 b¹⁶ J) independent attempts, stopping at g=1. Conditional on any history still needing an increase, the chance a block finishes with neither an increase nor a stop is ≤exp(−4b). If every block increases the augmented rank, g=0 cannot persist beyond 2n. The failure probability is at most (2n₀+q)exp(−4b)=o(1). In particular the analysis has no independent-row assumption. Aborting at the cap makes no assertion that the full system lacks a certificate.

## Paying for reference rows

For every occurrence α with point y acquire a separated unshifted positive row of tag 1 through it. One may restrict this to anchors used by the reduced certificate. Use the original t=ceil(6 log₂ r) disjoint groups of m−1 representation pools from G25. Skip the group containing α's pool if any. The unfiltered predicate for one such group takes one accepted anchor from each assigned pool and tests that their sum is T₁−y.

For fixed y let μ=N^(m−1)/r. With probability 1−o(1) in one group, the total accepted count is ≤2μ and the separated count including y is ≥μ/2. Both follow from [the G25 variance proof](../g25/FLOW.md), the former with the separation constraint removed. For large r the chance of a bad group is ≤1/2. The groups are mutually independent for fixed y. Except on an event of probability ≤r(t+1)2^(−t), every possible y has at least two good groups. This remains sufficient for an occurrence selected after all experiments. These same seeds may have been used on graph edges. We intersect the unconditional events by the union bound.

For each eligible group try up to ceil(256b) independent experiments with H=ceil(2μ), checking separation outside. In a good group the success probability is ≥1/48 per attempt since μ≥1. On the stated event, missing even one required reference costs ≤n₀ exp(−256b/48)=o(1). This step can be performed after rank selection and uses fresh randomness. Abort on any missing reference.

## Verification on actual columns

For an unmerged word (α,s) the residual vector

    e_(α,s) − (1−s)e_(α,0) − s e_(α,1)

is a linear combination of genuine tag-1 rows with zero net tag coefficient. On the separated reference, for x,y,x+y∈S use the four triples of shifts (x,y,−x−y), (x+y,0,−x−y), (0,y,−y), (y,0,−y), with coefficients +1,−1,−1,+1 and zeros elsewhere. The resulting vector at the first slot represents h(x)+h(y)−h(x+y) for h(x)=e_(α,x)−e_(α,0). Doubling and adding along binary prefixes builds multiples of each D^k through D, then their negatives and the ±1 corrections, in O_m(log(2D)) such identities per requested s. Each prefix is within the relevant progression. Doubling scales earlier multipliers without duplicating support. See [G25's lift](../g25/LIFT.md).

Replace the reduced dependency by its original shifted rows and subtract the above residuals with the same multipliers. Both basic coordinates cancel by the two B columns. The tag part survives. Thus O_m(U log(2D)) actual rows suffice on success. Merging equal points sums their zero coefficients. Coalescing identical rows within a tag adds their multipliers. Conversely the true labels and, for positive tags, the constants survive any merging, so g remains one. The test certifies a useful projection and says nothing about full column rank of this small sample.

Recheck all addresses, acceptance tests, legal shifts, point sums, distinctness, tags, multipliers, cancellation by physical point, and nonzero projected vector. Abort on any failure. Under independent uniform coefficient pairs for the targets on the two public points, conditional on all target points the second coefficients remain independent uniform in F_r. All selection, stopping and lifting depend only on those points and independent coins. A nonzero projected direction therefore has a nonzero scalar denominator with probability 1−1/r. Charge one field inversion, the field arithmetic and the final public equality check. Any failure restarts with independent seeds, tags and coins. The exclusions of equal or zero targets cost O(1/r). The resulting trial success lower bound is (1−o(1))(1−1/r), uniform for the prescribed codes and input points.
