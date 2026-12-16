# The sparse sum distribution on actual affine pools

Use [the design](DESIGN.md). For every nontrivial additive character χ of F_r, with probability 1−o(1) simultaneously,

    0.9 M₀ ≤ |S| ≤ 1.1 M₀,       |Σ_{u∈S} χ(u)| / |S| ≤ 1/2.          (1)

Also the raw representation counts C(u), before any physical rejection, satisfy Σ C(u)²≤2M₀ on the same event. This proof concerns a multiset of affine interval samples on an arbitrary prescribed injection. Random Cayley expansion, for example [Alon and Roichman](https://web.math.princeton.edu/~nalon/PDFS/exp1.pdf), motivates the spectral criterion. The filter entries inside an interval do not have the independent generator law.

## Characters of one interval

For a width-w pool the inclusion probability is θ=w/P. At distinct inputs the joint inclusion probability is θ₂=w(w−1)/(P(P−1))≤θ² by the two-input permutation law. Thus its size has mean N and variance ≤N. With failure probability ≤10⁴(t+k)k²/N, all t+k−1 sizes lie between (1±1/(100k))N by Chebyshev and union. On that event their product, summing over choices of the first pool, gives a total raw tuple count M in [0.98 M₀,1.02 M₀].

For Z the sum of a nontrivial χ over one retained pool,

    E |Z|² = r θ + θ₂ Σ_{x≠y} χ(x) conjugate(χ(y)) = r(θ−θ₂) ≤ N.

This uses the whole group and injectivity of its coding. Neither abscissa randomness nor a bound on an individual incomplete character sum is presumed. Consequently Pr[|Z|>N/8]≤64/N. For this character, independence of the first t pools bounds the probability of at least t/8 exceptions by 2^t(64/N)^(t/8), with the integer threshold rounded up. Union over all nontrivial characters costs at most

    r 2^t (64/N)^(t/8) ≤ 2^( (k+1)log₂ N + 7t/4 − (t/8)log₂ N ) = o(1).

Here r≤N^(k+1), t≥128(k+1) and log N grows. This calculation precedes conditioning on the size event. On the intersection, every first-position character sum in aggregate has magnitude ≤tN(1/8+1.01/8). Divide by its total size ≥0.99tN. The remaining positions have normalized magnitude at most one. Multiplication of the role sums gives normalized magnitude ≤0.26 for the multiset of all raw sums, since the character is multiplicative on addition. This also works when k=1.

## Removing repeated representations and physical collisions

Count ordered pairs of different raw tuples of the same sum. Condition only on the acceptance of a particular first tuple. For a second tuple keeping its first pool, if j≥1 inputs differ at specified positions there are at most r^(j−1) choices satisfying that sum. Each changed input passes conditionally with probability (w−1)/(P−1)≤θ independently across changed pools. For a different first pool, declare that position changed even if it takes the same physical point. Its independent filter gives probability θ. The same upper bound applies to the remaining changed positions. Summing the binomial estimates, the expected number of companions conditional on the first tuple passing is bounded by

    ((1+N)^k−1)/r + (t−1) N (1+N)^(k−1)/r ≤ 2δ.

This estimate permits different pools to contain the same physical point. It never conditions on the whole first-position list. Summing over first tuples gives E Σ C(u)(C(u)−1)≤2δ M₀. The expected number of internally repeated tuples is ≤M₀ binom(k,2)/r by independent filtering of the positions. By Markov, with failure O(δ+k²/r) the pair count and the number of repeated tuples are each ≤0.01 M₀.

Pass from the multiset to the first representative of each sum, then discard representatives with internal physical repeats. The number of lost occurrences is at most the ordered pair count plus the number of internally repeated tuples. Even a poor tie rule among raw representatives costs no more. Thus |S|≥0.96M₀, and absolute character mass increases by at most 0.02M₀. Since 0.26·1.02+0.02<0.96/2, (1) follows. The same pair count plus M gives the claimed squared-count bound. No part of the argument selects the representation using the target or validation labels.
