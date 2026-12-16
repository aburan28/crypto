# All decompositions of every target

**Claim, local proof pending independent review.** Use [G20's coefficient model](../g20/FAMILY.md) and [its shared list](../g20/COVERAGE.md), with each row restricted to m distinct buckets. Use one fresh, unscreened list and B independent uniform target draws. Include **every** allowed formal row at each draw, once per merged vector. For any family of multisets of m nonzero coefficients fixed before the seed, write

    F = Σ_a 1/J(a),       J(a) = ∏_c k_c(a)!,
    A = (r/F)^(1/m),      2≤m<r,      A/m² → ∞.

Here r is prime and k_c(a) counts the positions of coefficient c in a. Assume A is below the domain size. For B=o(A) the probability that the entire row matrix fails to have full row rank over F_r tends to zero. In particular the probability of **any** nonzero tag projection tends to zero. The proof has no bound on the support of a putative dependence. It allows m to grow.

At the G20 threshold, for B≥1 and B/n sufficiently small, a quantitative upper bound on failure of full row rank is

    m²/L + O(√(B/n)),    L∈[A,A+1),    n=ceil((1+1/m)L).          (1)

For fixed m the second term can be replaced by O_m(B/n). The argument also applies at bounded x=F L^m/r with L comparable to A and L/m²→∞. Constants then depend on the density bound. The elementary proof has two parts, an [all-length walk](#bounded-arity) and a [sampling argument for growing arity](GROWING.md).

## Why full row rank suffices

A column represents one domain point across all positions. Positions of equal weight are put in increasing bucket order. Distinct weights in different orders are kept when they change the coefficient vector. Coefficients are residues in F_r. If a construction generates the same multiset more than once, keep it once. The distinct-bucket rule ensures exactly m nonzero entries on every row. With this rule a support and coefficient assignment determine a unique formal row. Identical group sums on different formal rows are allowed. A repeated target **value** on two independent draws gives two different tags.

Let M be the row-by-point matrix and H the row-by-draw indicator. One certificate must satisfy Mᵀλ=0 and Hᵀλ≠0. The dimension of the space of projections is rank[M | H]−rank M by subtraction of the two left nullities. Copies of a row inside one tag leave both ranks unchanged. Every minimal net dependence is a circuit, since a dependence on a proper subset would have zero projection and could eliminate one coefficient. We bound the union over **all** nonempty dependent subsets, including neutral ones. This covers arbitrary selection after seeing the full pool, in particular any circuit with repeated tags. There is no division by a claimed typical number of choices for a target.

[Costs and scope](COSTS.md) give the matching draw upper bound, including the denominator test. Rows with repeated or zero positions after merging fall outside the fixed support hypothesis. Their absence here follows from the predicate and the definition of the coefficient family. Multipliers in a dependence may cancel in any fashion in the actual field.

## Four facts about the random blocks of rows

Call the set of rows of draw i a block, with size K_i. For a row a write S(a) for its support. Define

    H_i = Σ_{a≠b in block i} |S(a) ∩ S(b)|²

using **ordered** pairs of distinct rows. Use H_i only for this overlap sum and H for the tag matrix. The proof below uses just the following facts on a dictionary of at most n columns, padded by unused columns if necessary.

1. Draw blocks are independent conditional on the dictionary and seed. Within a block the rows can be arbitrarily dependent.
2. For each fixed set W of columns and 1≤a≤m, conditional on any such dictionary, the probability that at least one row of a fresh tag meets W in at least a points is at most

       D binom(m,a) (|W|/n)^a,       D=F n^m/r=O(1).              (2)

   For two specified distinct columns the sharper bound is D m(m−1)/n².
3. Averaged over the seed and a single draw, E K_i² ≤ C₀ for an absolute constant at the proposed threshold.
4. Likewise E H_i ≤ C₁ m²/n.

The exceptional probability of more than n columns is paid separately. The last two bounds need only hold with the indicator of the size cap inserted. Use unconditional estimates for their expectations throughout. Do not transform a moment averaged over seeds into a uniform law for each seed.

### Verification for the actual bucketed list

Let Ω have N points with equal-size fibers under φ onto the group of order r. Use the fixed compressed code or a fixed injection followed by an independent prehash to assign buckets. Conditional on that partition, each bucket has an independent uniform affine permutation of the original codes modulo a prime P≥N containing the codes. Keep images below w=ceil(PA/N), so ρ=w/P, L=Nρ and 1≤x=F L^m/r≤exp(m/A). In a bucket, two different points pass with probability w(w−1)/(P(P−1))≤ρ². Across buckets the tests are independent. This gives mean L and variance at most L for the list size. Chebyshev pays m²/L for exceeding n.

For (2), among ordered m-tuples at most binom(m,a)|W|^a n^(m−a) put at least a entries in W. Divide the count of eligible ordered tuples by the equal-weight symmetry J before summing over multisets. All those rows hit an independent uniform target with probability 1/r each. For two specified points there are m(m−1) possible ordered positions. The resulting D≤x exp(1+m/L) is bounded. This proof asks for only one row in a block. It holds with W chosen using the seed and other draws.

For the two moments put

    e_j = binom(m,j)² j! L^(−j),       u=m²/L.

The diagonal contributes at most x to E K_i² and zero to E H_i. For two distinct formal rows sharing j points there are at most binom(m,j)² j! ways to match positions. Each admissible pair has 2m−j domain variables and uses at most two distinct points per bucket. Its inclusion probability is at most ρ^(2m−j) **before** relaxing the bucket and distinctness conditions. For a fixed matching of two inequivalent assignments at least one coefficient in their difference is nonzero modulo r. Fixing all but that variable forces one image under φ. Thus at most N^(2m−j)/r assignments satisfy the equal-sum condition in the relaxed count. This includes j=m when coefficients are rearranged on the same support. Another 1/r accounts for the uniform target. Sum with factors 1/(J(a)J(b)) to get

    E K_i² ≤ x + x² Σ_j e_j ≤ x + x² exp(u),
    E H_i  ≤ x² Σ_j j² e_j ≤ x² (u+u²) exp(u).                    (3)

The estimates use e_j≤u^j/j!. Since n=Θ(L), they imply facts 3 and 4. The joint law of three distinct codes in one bucket can be far larger than ρ³. The proof never multiplies their probabilities. The same pair calculation verifies the moments for compressed point codes without randomizing the coordinates.

## Bounded arity

This proof works for every m when B D m(m−1)/n<1. It gives a uniform constant for 2≤m<64, sufficient for the part of (1) outside [the growing-arity proof](GROWING.md).

Pay E Σ_i H_i ≤ C₁ Bm²/n for the event that two distinct rows of one target share a point. Work on its complement for the deterministic implication only. Consider any dependence and keep the rows with nonzero multipliers. Each occupied column belongs to at least two retained rows, since a single nonzero contribution could not cancel. Start in any retained row. Leave on a point, continue to another retained row containing it, then leave on a different point of that row. As m≥2 the walk continues. Consecutive tags differ, since rows of one tag are disjoint on the current event.

Stop at the first repeated tag. Delete the prefix before its first occurrence. This gives k distinct tags in order followed by a return to the first, for some 2≤k≤B. Write v₁,…,v_k for the transition points. Both v₁ and v_k belong to the union V of all supports of the first tag. They may coincide. The two endpoint rows of that tag may differ. For every interior tag i=2,…,k the distinct pair v_{i−1},v_i occurs in a **single** row. There is no requirement to enumerate the entire circuit.

For each ordered choice of tags, expose the first tag. There are at most |V|² choices of endpoints and n^(k−2) choices for the other points. Conditional on the seed, the interior tags are independent. Each costs at most β=D m(m−1)/n² by (2). Apply this bound without conditioning those tags on disjointness. Since |V|≤m K_i, summing over tag choices and averaging gives

    Pr[dependence, cap respected] ≤ C₁ Bm²/n
        + C₀ m² Σ_{k=2}^B B^k n^(k−2) β^(k−1)
        ≤ C₁ Bm²/n + C₀ m² B² β /(1−B n β).                     (4)

There is only one second moment in this walk. Following arbitrary different rows at every interior tag would lose the fixed-pair estimate. Demanding a return to the exact same row would miss possible walks. [Exhaustive checks](walk.py) include both different endpoint rows and same-point endpoints.

## Consequences

[The remaining proof](GROWING.md) yields (1) uniformly. [G20's upper construction](../g20/COVERAGE.md) uses one witness per nonempty draw and succeeds at B=O(A) with constant probability per trial. Thus the fixed-probability draw scale for a single unscreened dictionary is Θ(A) in this model even if all decompositions are made available. The upper probability constant is the one given by the good-seed proof. The lower bound holds for every fixed positive success level. Truncating a procedure of expected o(A) draws and fixed success probability at a sufficiently large multiple of its expectation contradicts (1). This argument concerns draws using this one dictionary.

For one distinct fixed multiset F=1 the scale is R=r^(1/m). For the G20 chain with t=m−1 extra additions and 2^t<r, F=(m−1)! and the scale is Θ(R/m). For t=d(m−1) with fixed d it is Θ_d(R/m^d) under the same size conditions on A. Only the inverse-symmetry sum changes the proof. All these conclusions are independent of the contractor's runtime and of heuristic rank models.
