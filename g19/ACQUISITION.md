# Rank and lower bound for one witness per draw

## Merge before testing rank

For row i with tuple entries X_{ij}, the coefficient on a domain point P is

    A_{iP} = Σ_{j:X_{ij}=P} a_j   in F_r.

Weights are public. If the same point appears at two positions, their contributions can cancel. If all points agree and the weights sum to zero, this is a zero row, possible only at a zero target. Separate formal labels for those occurrences would give the wrong rank. The simplest implementation uses one column per original list point even in the [equal-fiber variant](COVERAGE.md). All actual point images are in the prime-order group.

Let H assign each row to its original target draw and let Y be the column of point images. We have AY=HT. The dimension of usable projections before the denominator test is

    g = dim Hᵀ ker Aᵀ = rank[A | H] − rank A.

The second equality follows from the dimension difference of the two left kernels. Multiple decompositions of a target have the same tag, while two independent draws can have the same value and different tags. With one row per draw any nontrivial dependence is net. Equal-weight permutations on one tag alone are neutral. The [exact controls](exact.py) include cancellation, equal permutations and the distinction between these two tag laws.

For T_i=b_i P+c_i Q with P of order r, Q in its span, and fresh uniform independent pairs, c remains independently uniform given the points. For any point-only choice of first nonzero projection u, including a point-only stopping rule, u·c vanishes with probability 1/r. For a full projected space of dimension g, the chance that at least one works is 1−r^(−g). Selection depending on the labels changes the first conditioning. A label-aware selector still needs a dependence.

**Full-pool rank.** For nonzero weights and tuples using distinct buckets, let n₀ be the actual number of list points and k the occupied buckets. With k<m there are no rows. If k≥m+1, any pair of points can be exchanged at one position with m−1 other buckets available. Hence the row span contains all coordinate differences. If k=m and weights differ, swapping two positions with different weights yields a nonzero multiple of each difference across buckets. Those edges form a connected graph and give all differences as well. In both cases the rank is n₀ if the sum of weights is nonzero, and n₀−1 otherwise. If k=m and all weights agree, differences within each bucket and one reference row span precisely n₀−m+1 dimensions. This is the rank of the complete incidence pool over every target. It need not equal the rank obtained from a particular draw stream.

## Any list selected before the draws

Fix any list with at most n columns and arbitrary entries in the prime-order group. It may have accidental point equalities. Fix m nonzero weights with multiplicities k_c modulo r. The selector can inspect all decompositions offline, but a final dependence may use at most one per draw. We even allow unrestricted repetitions within a tuple. Set

    M = ∏_c binom(n+k_c−1,k_c),     D = M/r,     τ=tD.

M counts formal choices of one multiset of column indices per weight class. It is an upper count if the actual list is smaller, and distinct choices can yield identical merged rows. Put γ=1/4096. For n≥32, 2≤m≤n/4, m<r and τ≤γn/2,

    Pr[any such dependence] ≤ z/(1−z) + n exp(−n/256) + τ/(γn−τ)²,       (1)
    z = 16eτ/n.

This adapts the occupancy and hidden-pair argument of [G15](../g15/RANK.md) to shared columns and repeated weights.

### Circuit reduction

A minimal support is a circuit of size q≥1. A zero row can give q=1. For counting only, let p_q be the probability q independent uniform formal multiset choices give a circuit after merging. For q distinct target indices and prescribed formal choices the probability that every equality holds is r^(−q), regardless of the distribution of sums. The expected number of available formal circuits is at most

    binom(t,q) D^q p_q ≤ (eτ/q)^q p_q.

This upper bound counts all the tie choices. It does not posit that chosen or successful rows are uniform. Padding a smaller dictionary only enlarges the pool.

### Small supports

Generate the uniform multiset of size k_c by a Pólya urn with one ball per column initially, replacing each draw and adding a ball of the drawn type. Reset the urn independently per row and weight class. For counts h_j summing to k_c, every ordering has probability ∏ h_j! divided by n(n+1)⋯(n+k_c−1). The number of orderings cancels the numerator, giving the uniform law.

In a circuit there are no singleton occurrences among the mq underlying positions. Such an occurrence could not have zero coefficient in a dependence with all row multipliers nonzero. At least half the positions therefore repeat an earlier index. At each step the conditional probability of hitting a previously used index is ≤2mq/n. The seen indices carry at most mq original balls and at most mq reinforced balls. For mq<n/32, union over repeat positions gives

    p_q ≤ (8mq/n)^(mq/2),
    (eτ/q)(8mq/n)^(m/2) ≤ (8eτ/n)m·2^(2−m) ≤ z.

Sum the geometric bound starting at q=1.

### Larger circuits up to γn

For mq≥n/32, q≤γn, choose q−1 prospective independent pivot columns. Expose the counts on those columns **by class and by row**. This fixes their merged entries. If they are independent, the candidate left null vector is fixed up to scale. If its entries are not all nonzero this choice cannot witness a circuit.

Partition the other columns into disjoint pairs with at most one singleton left over. For each row and weight class expose the total on each pair and the singleton count if needed. Given these exposures, the splits are independent uniforms on 0,…,a for a pair total a, since every formal multiset is equiprobable. For each occupied pair designate one positive total, exposing every other split. The equation at the first column of this pair depends on the hidden split with coefficient equal to a nonzero row multiplier times a nonzero weight. As a≤m<r, at most one split works. With H₀ occupied pairs, survival is at most 2^(−H₀).

Drop the pivot-rank requirement when averaging this upper bound. For any fixed pivot locations, in the first ceil(n/32) urn draws, at least n−γn−1−2(n/32) initial balls lie in fresh pairs. Total balls in the current urn are ≤n+m. Hence every step finds a new pair with conditional probability at least 1/2. Iterated expectation bounds E 2^(−H₀) by (3/4)^ceil(n/32)≤exp(−n/128). Union over the pivot locations gives

    p_q ≤ binom(n,q−1) exp(−n/128).

In the circuit estimate all positive factors are bounded by (e²γn²/q²)^q. The logarithm is at most γn(2+log(1/γ))<n/256 by monotonicity up to q=γn. This yields the middle term of (1). This argument still works if some merged columns vanish, or if a pivot test fails often. Conditioning the urn on favorable rank before averaging would be invalid.

### Longer supports and scaling

More than γn rows require more than γn distinct nonempty draws under this selection rule. The number of nonempty draws is binomial with mean at most τ and variance at most τ. Chebyshev proves the last term. For any fixed positive success probability, (1) requires Ω(n/D) draws as n grows. Taking a sufficiently small constant multiple of n/D makes the first term arbitrarily small and the others vanish. Truncation by Markov gives the corresponding expected-draw bound for eventual success in this model.

With the nominal cap n=ceil((1+1/m)L) of the [construction](COVERAGE.md),

    n^m/J ≤ M ≤ (n^m/J) exp(m²/(2n)),       x≤D<4x.

The product formula for the binomials gives the first inequality pair using log(1+j/n)≤j/n. For the second use n/L≤1+1/m+1/L and L≥64m². Thus a capped list needs Ω(L/x) draws for fixed positive success. For one fresh unscreened list the extra probability of exceeding the cap is at most m²/L. In the asymptotic regime R/m²→∞ it tends to zero, giving the matching lower bound on one-seed draw budgets. If the list is capped explicitly the calculation is uniform over all eligible lists. It does not rule out selecting oversized lists after screening many seeds, changing weights after looking at targets, mixing dictionaries in one dependence or using multiple rows per tag.

[Multiset and circuit audit](lower.py) · [Counts](lower.txt) · [Full-pool rank and parameter checks](audit19.py) · [Results](audit19.txt)
