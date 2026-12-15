# Proof using adjustable sums at the vertices

Use the parameters of [the theorem](THEOREM.md). All estimates are uniform in the fixed targets and prescribed code. For a fixed input, an affine pool test passes with probability ρ. Two different inputs in the same pool pass with probability w(w−1)/(P(P−1))≤ρ². Different pools are independent even for the same input. Every application of these probability formulas below involves at most two inputs per pool.

## Representing a point in one block

Fix y in the group. In the h=m−1 representation pools of a block ask for a tuple v₂,…,v_m with one point per respective pool and

    y + Σ_{k=2}^m v_k = T₁.

Require pairwise separation of all m points in the sense of [the shift argument](LIFT.md), including y. The raw population contains r^(h−1) tuples. Each residual coordinate is uniform. The difference of any two is also uniform. For h=2 it is twice a uniform coordinate minus a constant, using odd r. Thus separation discards at most O_m(H_D²/r)=o(1) of the tuples, for every y. The retained count has mean (1−o(1))μ with μ=N^h/r. Its variance divided by μ² is O_m(1/N+1/μ). Indeed pairs without a common input in the same pool have nonpositive covariance. For 1≤j<h matching slots the number of pairs is at most binom(h,j) r^(2h−j−2), since both equations have a private variable. Charge ρ^(2h−j) to pairs with exactly j matches. The diagonal costs at most μ. Cross-pool coincidences do not increase the probability.

Since μ≥b^(6h), Chebyshev gives failure o(1) for every fixed y. In each block fix one such tuple for each representable input, by a deterministic order using just the representation pools. Use the same choices for all subsequent tests in that block. Missing representations will count as failures. No procedure has to construct this table.

## Testing an ambient sum

Write τ=σT_i and Z=σz_i for a test tag and sign. On a uniform ordered tuple with Σ u_j=τ, every coordinate is uniform and each pair is independent uniform because m≥3. We also need one additional slice for fixed y, namely Σu_j=T₁ with u₁=y. Each remaining coordinate is uniform there. A union bound using the preceding failure probability works on either slice, even if some of the inputs coincide.

If all m representations exist, attach their B=m(m−1) selected entries to the ports of the [G23 bipartite graph](../g23/GRAPH.md), in the specified order, with unit weights. There is at most one port per vertex. Reuse of a representation pool on different vertices is allowed. Give each internal edge a different one of the E fresh pools, and one unknown anchor in that pool. The two ends must use that same anchor occurrence, while their shifts are free. All incident pools at a vertex are distinct.

Use the signs ε_v of the bipartition in G23. The centers have total sign −1, the leaves total sign m and all ports have positive sign. This bookkeeping sign is distinct from the sign σ of a tag. At a center require its m unshifted anchors to sum to τ−d_v, and at a leaf require T₁−d_v. Allow integer residuals in [−R+1,R−1], subject to

    Σ_v ε_v d_v = 0 in ℤ.                                          (1)

For each such vector of residuals the system is compatible. Its signed right side is mT₁−τ, precisely the sum of the selected boundary entries. The internal matrix, after signing, is oriented incidence. By connectedness its rank over F_r is V−1 and it admits M=r^(E−V+1) solutions. This conclusion holds for every compatible boundary, independently of the rule used to select it.

Require local separation at every vertex. For any fixed residual vector and boundary, a uniform raw solution has uniform value on each internal edge since there are no bridges. Two edge values are independent uniform if their deletion leaves the graph connected. The [cut lemma](../g23/CUTS.md) shows that the only other possibility is a two-edge cut isolating a single boundary vertex at m=3. Its two unknowns sum to a fixed field element, so their **difference** is uniform even with the boundary fixed. Thus the expected fraction discarded, equivalently the fraction of the raw solutions with a local violation, is O_m(V H_D²/r)=o(1). In particular at least M/2 survive for every fixed residual choice. No boundary pair shares a vertex.

## Conditional count and overlap

Write W=2R−1 and let C be the number of residual choices in (1). Then

    C ≥ W^V/(2V(R−1)+1) ≥ W^(V−1)/V.

Indeed the sum of V independent symmetric integer intervals has its maximum mass at zero. To see this, convolve any symmetric unimodal sequence with the interval [−a,a]. For k≥0 the value at k minus that at k+1 is the original value at k−a minus that at k+a+1, which is nonnegative. Start at the point mass at zero. Signing an interval leaves its law unchanged. The size of the support now gives the bound.

Count locally separated raw solutions together with their residual vectors. Let Z₀ count those surviving the edge pool tests. Its mean is at least C M ρ^E/2. Consider two assignments with exactly j matching inputs at the same edge positions, and call that set J. Other coincidences involve independent pools. Their joint survival probability is at most ρ^(2E−j). The zero-match terms together contribute at most the square of the mean.

Fix the first assignment and delete J from the graph. Let c count the remaining components, including isolated vertices. For the second assignment, each component equation determines the signed sum of the residuals on that component modulo r, because the cut-edge values have been prescribed. Edges of J inside a component cancel in that sum. Choose all but one residual per component freely. Since W<r, at most one value remains per component, hence at most W^(V−c) choices in total. This upper bound can ignore the integer constraint (1). For each choice the number of second edge assignments is at most r^(E−j−V+c) by the incidence rank on the remaining graph. Dividing by C M gives at most V (r/W)^(c−1) r^(−j).

Consequently

    Var(Z₀)/E[Z₀]² ≤ 4 V Σ_{j=1}^E binom(E,j) N^(−j)
                                      max_{|J|=j} (r/W)^(c(J)−1).    (2)

There is no matching factorial. Only the same edge address shares an affine permutation. If J consists of all edges the component calculation still applies. This is the point where the uncertainty in the residual **sum per component** saves a factor W for each excess component. Ignoring it would recover the old exponent.

By the [partition bounds](../g23/CUTS.md), c−1≤2j/m for j≤b and c−1≤2j/m+B/m for all j. Use E,V=O_m(b²), W≥R and N≥b⁶(r/R)^(2/m). Before the outer 4V the summands for j≤b are at most (C_m/b⁴)^j, summing to O_m(b^(−4)). The tail has the extra factor at most r^(B/m), which is dominated by exp(−Ω(b log b)) from the geometric series. Thus (2) tends to zero. Chebyshev proves completion with probability 1−o(1), uniformly conditional on all representation pools and the selected boundary whenever present.

## From fillings to exact rank

For fixed y call a block good if y has a separated representation and a proportion ≥1−η of each required ambient slice, including the extra slice at y, has a successful filling. Use a fixed small η with 6η<1 and (2m+1)η<1. Averaging the preceding bounds over tuples and applying Markov proves that for every fixed y a block is good with probability 1−o(1). This event depends only on that block. In particular failure is ≤1/2 for all sufficiently large r. By block independence and a union over r group points, the probability that some y lacks two good blocks is at most r(t+1)2^(−t)=o(1).

Work deterministically on the resulting event. Every anchor A has a good block outside its own address. Its representation supplies a separated positive row through the unshifted A. Thus all anchor occurrences have the linear shift labels proved in [the lifting lemma](LIFT.md). We did not condition the edge-pool variance calculation on this event.

For any solution to the **unmerged** equations define, in a good block,

    f(u)=z₁−Σ_{k=2}^m c_(v_k(u)),

using the unshifted labels at the chosen representation occurrences, with zero default. For every successful graph, (3) in [the lifting argument](LIFT.md) applies at all vertices. The graph has a common slope on its anchors by connectedness. Multiply by ε_v and sum. All internal unshifted contributions cancel, and the unknown slope multiplies the zero integer in (1). What remains is exactly Σ f(u_j)=Z. This holds for every compatible label assignment at once.

For completeness apply the [G22 difference argument](../g22/RANK.md) on one ordinary slice. Translating two inputs by +a and −a preserves the slice. With probability ≥1−2η both equations hold. The two independent inputs therefore give equal differences with that probability. So Δ_a f takes a value A(a) outside an exceptional fraction ≤2η. The three increments for a, b and a+b hold together somewhere since 6η<1. Hence A is additive and equals λa over F_r. Taking a uniform independent difference shows f(u)=λu+γ except on a fraction ≤2η. On each ordinary slice some successful tuple has all entries in the affine set by (2m+1)η<1, so

    σ z_i = λ σ T_i + mγ.

Both signs force γ=0 in the signed case. The resulting λ,γ are fixed by z and the targets, and therefore agree across good blocks. The local slopes used in the graph cancellation did not need to equal this λ in advance.

Finally take **any word** in pool p whose physical point is y. Use a good block for y not containing p. On its extra slice some successful tuple has all m−1 remaining coordinates in the affine set. The equation shows f(y)=λy+γ. Using the word itself and the unshifted entries of its chosen representation gives an actual positive row with distinct pools and distinct physical points. It forces that word's label to equal f(y). This proves the asserted global form on every word before merging. The rank and lifting conclusions follow as in [the theorem](THEOREM.md).

[Exact small flow checks](flow25.py) · [Results](flow25.txt)
