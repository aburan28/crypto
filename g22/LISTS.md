# Which list laws support the result?

## Uniform samples and a random injection fixed before use

Take the full prime-order domain of size r and fixed m≥3. Keep a bounded family as in [the rank model](RANK.md). Constants may depend on m, the number of types and the lower mass of the selected buckets. Write S=(r/F)^(1/(m−1)). For two variable-total or three fixed-nonzero-total tags the order S is sufficient and necessary up to constant factors **in the following sampling laws**.

* The column points are sampled uniformly without replacement with prescribed bucket colors. For the upper theorem at least 2m−1 buckets have at least κ n positions each. A list with unrestricted distinct positions also works for the upper theorem, since we can restrict the proof to a colored subpool.
* Fix a set of r distinct public code words below a prime P. Color by low bits using K the first power of two ≥16m². Require at least 2m−1 buckets of fixed positive mass. Randomly assign the code words bijectively to the domain once, **before** the trial. Use one independent uniform affine permutation modulo P per bucket and accept images below w, just as in [G20](../g20/COVERAGE.md). The conclusions below hold for a fraction 1−o(1) of these fixed assignments, with success probabilities over the subsequent seed and targets. No new code permutation is drawn for each query.

For the second law the code set can be the existing compressed point words. If p≤2r then each bucket has mass at most 4/K+1/r by counting residues up to 2p. With m fixed, at least 2m−1 buckets have mass at least 1/(2K) for sufficiently large r. Otherwise the largest 2m−2 buckets together with the rest could have total mass at most (2m−2)(4/K+1/r)+1/2<1. The permutation changes which point receives which word. This distinction matters for both access cost and the scope of the result.

For expected size L=r w/P, each selected bucket of mass q has mean qL and variance at most qL, by the exact affine pair law. The total count has mean L and variance at most L. Thus, with probability tending to one, n lies between L/2 and 2L, and each designated bucket has at least a fixed fraction of n positions. Given the seed, order the accepted **codes** by bucket and word. Over the random initial code permutation their preimages are a uniform injection in exactly those positions. Consequently the [evaluation theorem](VALIDATION.md) applies at L≥C S with L=o(r). It applies in particular at a sufficiently large fixed multiple of S, where x=F L^m/r is proportional to L. The [full-rank threshold](FULL.md) transfers at sufficiently large or small constant multiples of S (log S)^(1/(m−1)), including the untouched-column obstruction on the low side.

To move the quantifiers, let e_r be the joint failure probability for a specified regime. Over initial assignments, the fraction with conditional failure probability exceeding √e_r is at most √e_r by Markov. This yields a theorem for most fixed injections for each prescribed parameter sequence. It gives no conclusion about the **particular** ordering by twice the curve abscissa plus ordinate parity. Even a typical good code permutation may be prohibitively expensive to represent. [The ledger](COSTS.md) prices that issue.

## Small constants at the linear scale

For a uniform injection and a fixed number B of independent uniform tags, there is a sufficiently small c>0 such that n≤c S gives vanishing probability of a net dependence. The colors can be arbitrary and the selector may keep every witness. Here is a direct sharpening of the [independent-column baseline](../g20/ACQUISITION.md).

First take n independent uniform group values at formally distinct positions. Allow every distinct-position choice, even those excluded by the bucket rule. Count at most F n^m formal rows per tag. The mean number of available tagged rows is at most μ=B F n^m/r. Distinct merged tagged equations on the independent columns and target variables are nonproportional because each has one unit tag entry. Thus their indicators are pairwise independent and the total variance is at most μ.

A smallest dependence with nonzero projection is a circuit. A smaller dependence would have zero projection and could eliminate one of its rows. The q equations on such a circuit, augmented by their tag indicators, have rank q over F_r. Their joint probability is r^(−q), even on repeated tags. This step uses the independent uniform column experiment. Every occupied column occurs at least twice. Count ordered rows by drawing their distinct positions in order within each row, dividing by multiplicity factorials as in [G20](../g20/FAMILY.md). At least mq/2 positions repeat a previously seen index. Each step has repeat probability at most mq/(n−m+1)≤2mq/n for n≥2m. A union over the repeat positions costs at most (8mq/n)^(mq/2). Dividing by q! for a set of distinct tagged rows gives an upper bound on the expected number of net circuits of size q,

    [ (e μ/q) (8mq/n)^(m/2) ]^q.                               (4)

Choose a fixed small η>0 and then c small enough that μ/n≤B c^(m−1)≤η/2 and the bracket is at most 1/2 for q≤η n. For any fixed q the bracket tends to zero since m>2. Geometric domination gives a vanishing sum. Larger circuits require more than η n available rows, an event of probability O(1/n) by the variance bound. Bounded n follows directly by the first moment. Finally the chance all column values are distinct is at least exp(−O(n²/r)), bounded below because m≥3 and n=O(S). Conditioning on distinctness proves the lower assertion. This conditioning argument would lose control for m=3 at the logarithmically larger scale. The [upper proof](VALIDATION.md) uses direct sampling without replacement for the validation sets instead.

For random fixed encodings apply this estimate at n≤2L with smaller constants and the same averaging argument. Combined with the positive result it proves an order threshold. There is no assertion about a sharp limiting constant.

## Prescribed compressed codes

For an arbitrary **prescribed** point encoding and the original bucketed affine law, two weaker bounds are available. Neither one uses random assignment of the codes.

**Lower bound.** For fixed B the expected number of ordered pairs of distinct available rows sharing a column on the same tag is O_m(B x²/L) by the weighted pair calculation in [G21](../g21/THEOREM.md). For different tags each prescribed pair of sums matches its targets with probability 1/r² even if the sums coincide. The same count with at least one common position, including identical rows at different tags, gives O_m(B² x²/L). In detail the matching factors are binom(m,j)² j! L^(−j) for 1≤j≤m. Same-tag identical rows were already removed. With x=o(√L) and L→∞ the chance of any such pair tends to zero. All surviving rows then have disjoint nonempty supports, so there is no dependence. In list sizes this covers L=o((r/F)^(1/(m−1/2))). Unlike the bounded-density result, it allows x→∞.

**A dense endpoint.** Suppose each bucket has population fraction ≤β≤4/K+1/r and at most a fraction h≤1/(100m) of all group points is missing. Let f be any assignment of labels taking constant values within the respective row blocks, extended arbitrarily to missing points. In a uniform field solution of the base equation every pair of positions is uniform independent. The fraction violating the equation on f is at most

    ε = mh + binom(m,2) β ≤ 1/100+1/8+o(1).

A row with all entries present and distinct buckets necessarily satisfies it. The [difference argument](RANK.md) gives f(u)=λu+c outside a fraction 2ε, since 6ε<1. To recover every tag value in spite of large m, choose m−3 present affine-agreeing points greedily from different buckets. This is possible since 1−2ε−h>(m−3)β. Fill the final three positions uniformly on their residual sum slice. Their coordinates are pairwise uniform, and the probability of any disagreement, missing input or bucket collision is at most

    3(2ε+h) + 3(m−2)β < 1

for all fixed m≥3 and sufficiently large r. Indeed 6ε≤0.81+o(1), 3h≤0.01 and 3(m−2)β≤3(m−2)/(4m²)+o(1)≤0.094+o(1). Thus an actual row with the affine evaluations exists for every tag and weight type. This proves the two evaluation conclusions deterministically. Taking L≥(1−1/(200m))r makes the missing-fraction condition hold with probability tending to one by the list variance bound.

The gap from the sublinear obstruction to this dense endpoint remains open for prescribed compressed coordinates. A collapsed low-bit injection without prehash can even suppress all rows, as in [the adverse check](algebra.txt). Such an injection violates the balance premise. The optional random prehash of G20 supplies a pair bound on bucket collisions, but it does not justify uniformity of a full injection. None of the near-threshold proofs replace the fixed compressed map by a random permutation without charging and disclosing the change.
