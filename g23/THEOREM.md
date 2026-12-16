# A sublinear sufficient size for the prescribed code

Let r→∞ through odd primes and put b=ceil(log₂ r). Fix m≥3. Allow a bounded nonempty family of coefficient multisets of length m, with entries nonzero in F_r. Use every assignment to m distinct points in different buckets. Permutations of equal coefficients amount to the same row. Use all these rows for each target tag. Work with either

* q=2 tags and at least two distinct coefficient totals, or
* q=3 tags and one common nonzero coefficient total σ.

Fix distinct nonzero target values T_i in a group of prime order r. In the proof only, identify this group additively with F_r and write X for the actual group coordinates of the list and T for those of the targets. For a [balanced partition and independent affine tests](SAMPLING.md) on any fixed injection into [0,P), P prime with P=Θ(r), take K the first power of two ≥b⁶, and expected size

    L ≥ r^(2/m) b⁶.

This permits L=o(r). For example, set the integer hash cutoff to ceil(P r^(2/m) b⁶/r), so the rounding adds at most one point in expectation. For a curve over an odd prime field with r comparable to p, assign the usual compressed word 2x+(y mod 2) to finite points and 2p to infinity. Choosing P>2p with P=O(r) and reducing the code modulo K gives the required maximum mass O(1/K) without scrambling. A direct formula for the code is needed for the [cheap predicate](COSTS.md). The probability results themselves allow arbitrary assignments, including assignments chosen with knowledge of all target values before the hashes.

## Projection and invisible dimensions

Index columns by retained points and let n be their number. Use the row-by-column incidence M, tag indicators H, and all within-tag differences D relative to one representative per nonempty block. Write

    Y = { z ∈ F_r^q : Mc = Hz for some c },
    g = dim Hᵀ ker Mᵀ = q−dim Y = rank[M | H]−rank M.

Here q includes empty tags. Every absent tag contributes a free coordinate to Y. Writing q₊ for the number present gives g=q₊−rank M+rank D by [row subtraction](../g22/RANK.md). Only when all tags are present is Y exactly the evaluation of ker D on the representatives. The dimension invisible to evaluations is dim ker M=n−rank M, at least the number of untouched columns.

**One layer.** With probability 1−o(1) all tags are present, g=1, and

    Y = span{T}                  for variable totals,
    Y = span{T,1}                for common σ≠0.

Also n−rank M=o(L) in probability. These results hold for the prescribed partition without a prehash or with the optional prehash. They are uniform in the fixed targets under the stated conditions. The same conclusions hold for fresh independent uniform targets by charging O(1/r) for repeated or zero values.

**Several layers.** Take t=ceil(3 log₂ r) independent copies of the list, each with a fresh prehash and independent per-bucket tests. Merge columns by point. Permit any m distinct points with an accepting layer chosen per point, using different buckets whenever the layer is the same. With probability 1−o(1), the displayed description of Y holds and

    ker M = 0,
    ker D = span{X}              for variable totals,
    ker D = span{X,1}            for common σ≠0.

For m≥4 each layer may instead use the same prescribed balanced partition and independent per-bucket tests. Total expected size is ≤tL and still sublinear at the displayed lower endpoint. Each point need only appear in one layer.

## Proof of the evaluation claim

For any compatible c,z, define f(u) from the representation in [(1)](GRAPH.md) for the base tag T₀=T₁ and one base weight a, using zero if absent. The [sampling lemma](SAMPLING.md) gives choices simultaneously passing all ambient test slices up to an error fraction ε on each, with probability 1−o(1) for any sufficiently small fixed ε>0. These choices work for every c,z on that list because each successful graph is a linear identity in observed rows. In particular

    Σ_j w_j f(u_j) = z_i

on at least 1−ε of the slice Σ w_j u_j=T_i for every weight and tag, regardless of how labels might have been chosen after sampling.

Here is the [stability argument](../g22/RANK.md). For fixed d translate u₁ by d and u₂ by −w₁d/w₂ on one ambient slice. The two tests hold simultaneously with probability ≥1−2ε. Subtract to obtain equality between two scaled differences on independent uniform inputs. Thus Δ_d f is constant with value A(d) outside a fraction 2ε. For any d,e, the three typical differences for d at u, e at u+d and d+e at u hold together for some u if 6ε<1. Therefore A is additive and equals λd in this prime field. Averaging over d shows two uniform independent evaluations of f(u)−λu agree with probability ≥1−2ε. Its mode γ gives f(u)=λu+γ except on a fraction ≤2ε.

On each ambient slice some test passes with all its coordinates in this affine set, since each coordinate is uniform and (2m+1)ε<1. It follows exactly that

    z_i = λ T_i + γ Σ_j w_j

for every w,i. Two totals force γ=0. Conversely X and, for common σ, the constant column vector supply the stated evaluations. No coordinate vector lies in either stated Y by distinctness and nonvanishing, so no tag was empty. These subspaces have dimension q−1 and g=1. The parameters λ,γ are uniquely determined by z, including for z=0. A single nonzero target always has g=0. With a common nonzero total even two distinct targets always have g=0 by the unavoidable evaluations.

## Why masking upgrades rank

For y in the ambient group, use the masked experiment in the sampling lemma. Call it good if it admits one choice function passing all ordinary and extra slices up to ε. This depends on the partition and the hash tests **outside** the bucket of y. On a good experiment the argument just given fixes λ,γ. On the extra slice u₁=y every other entry is marginally uniform. Choose a passing test with the other m−1 entries in the affine set, possible since (2m−1)ε<1. Comparison with the evaluated base tag gives f(y)=λy+γ because a₁≠0. In particular a representation for y exists. If y itself is retained, its own base row with those m−1 anchors is eligible by masking. Thus c(y)=f(y) for every compatible solution.

In one layer, conditional on the partition, the probability of retaining y is ρ independently of whether this masked experiment is good. By the lemma for uniform y the expected number of retained points with bad experiments is o(rρ)=o(L). For z=0, every coordinate of c at a good retained point vanishes. Consequently dim ker M is at most the bad retained count. Markov proves the one-layer conclusion, without assuming that every fixed y has a small failure probability for a prescribed partition at m=3.

For several layers, at each fixed y every layer has failure probability ≤1/2 for all sufficiently large r, uniformly in y, by the prehash version or the m≥4 version. Independence and a union bound give at most r 2^(−t)≤r^(−2) probability that some y lacks a good layer. Each layer contains its own tests in the merged incidence. All use the same z, so every good experiment has the same affine parameters. For a retained y, take its anchors in a good layer and assign y any layer in which it passes. If these are different layers the combined row is still allowed. Thus every compatible label is affine on the entire merged list. The exact kernels follow, with all tags active as before. This step requires the mixed-layer rows. Taking only the union of separate within-layer matrices would need another argument.

## Scale and limitations

Let F sum the reciprocals of the products of equal-coefficient multiplicity factorials over distinct coefficient multisets. At fixed m, F is bounded above and bounded away from zero. Relative to S=(r/F)^(1/(m−1)), the sufficient size loses a factor Θ_m(r^((m−2)/(m(m−1))) b⁶) at fixed family size. This is an upper bound on the required size. A sharp threshold for prescribed codes remains open.

There is a first-moment limitation to this particular proof. Fix a compatible boundary in advance and insist that **all** internal edges have different, fresh buckets. The expected number of retained completions is at most

    r^(E−V+1) ρ^E = L^E / r^(V−1),
    (V−1)/E = 2/m + (B/m−1)/E.

At L=r^(2/m) this is r^(2−m), for every graph size in this construction. The same bound applies to adaptively chosen good-count, distinct-bucket boundaries up to the constant 2^m by the selection transfer. Below r^(2/m) even a growing graph of this form cannot complete a typical test with this rule. This calculation does not preclude using many different graphs, a more general dependency, or a different proof of rigidity.

There is also a fixed-bucket variant for any fixed η>0 with 2/m+η<1. In the cut proof freeze a sufficiently large auxiliary integer b₀ in place of b so that B/(m b₀)<η/2. Then c(J)−1≤(2/m+η/2)j for every j. At L≥r^(2/m+η), (5) tends to zero. For a prescribed partition with β≤C/K the remaining expected slice errors are bounded by O_{m,b₀,C}(1/K)+o(1) at fixed K. Choosing a sufficiently large **constant** K makes the projection success probability at least 1−δ for any fixed δ>0 and all large r by Markov. This variant alone gives no specific K=256 guarantee or vanishing error at fixed K.

[Audit and evidence](README.md) · [Bit and output costs](COSTS.md)
