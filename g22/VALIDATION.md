# Evaluation rigidity from a uniform injection

## Statement and sampling model

Fix m≥3 and a bounded family as in [RANK](RANK.md). Give the n positions prescribed bucket colors. Assume at least 2m−1 buckets each contain at least κ n positions, with κ>0 fixed. Give the positions group points by a uniform injection into F_r. Keep every bucket-distinct permitted row. For n=o(r) and n≥C r^(1/(m−1)), with C sufficiently large depending only on the fixed parameters, the evaluation conclusions of [RANK](RANK.md) hold with probability tending to one. They hold simultaneously for all choices of two or three target values under the stated nondegeneracy conditions. The same proof works for any fixed number of tags. The price and scope of transferring this result to a fixed encoding are in [LISTS](LISTS.md).

The purpose of the proof is to avoid assuming that the rows conditioned on a common sum have random independent entries. They satisfy exact field equations. Labels on a small set of point positions will define a function on nearly the whole group. We test those functions using other positions, while allowing labels chosen **after** the tests are seen.

## Sampling lemma

Use k≥2 fixed and k disjoint groups of positions with at least b positions each. Their values form a uniform injection into a population U obtained by deleting o(r) field elements. Let E be a collection of distinct ordered k-tuples of distinct values in U satisfying

    Σ c_i x_i ∈ W,        |W|=w≥1,       |E|≥γ w r^(k−1),

with all c_i nonzero and γ>0 fixed. Assume b→∞ and k b≤|U|. The probability that no tuple occurs with each entry in its specified group is at most

    C₁ exp(−c₁ min(w b^k/r,b)).                                  (2)

Here and below constants in this lemma depend on k and γ. We will use it when the exponent diverges.

**Proof.** Take b positions per group. Independently color the values of U uniformly with k colors. The expected number of tuples of E with prescribed colors is k^(−k)|E|. Changing one value's color affects at most k w r^(k−2) tuples by choosing its slot, the residual sum and k−2 other entries. The [bounded differences inequality, Theorem 9.1.1](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec_full.pdf) bounds the probability of losing half the expectation by exp(−Ω(r)).

Conditional on good colors, retain each value independently with probability p=b/(2r). Count the prescribed-color tuples that survive. Their mean μ is at least c w b^k/r. Two distinct such tuples sharing h≥1 entries must share them in the same slots. Necessarily h≤k−1. There are at most binom(k,h) w² r^(2k−2−h) such ordered pairs with exactly h matches. Choose the first tuple and then solve for a remaining coordinate of the second. A pair survives with probability p^(2k−h). The ordered overlap sum Δ is thus O(μ²/b). The [two Janson inequalities, Theorems 8.1.2 and 8.1.8](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec16-17.pdf) yield exp(−μ/2) for Δ≤μ and exp(−μ²/(2Δ)) otherwise. This gives the desired exponent. The colors make the correspondence between ordered tuples and containment events injective.

To transfer back, the chance any color has more than b retained values is exp(−Ω(b)) by a binomial tail. On that failure resample a fresh uniform layout. Otherwise fill each retained color up to b by uniform disjoint choices from unused values and randomize order inside each group. Without conditioning on good colors the final layout is uniform by symmetry. Every initially surviving tuple persists on successful filling. Adding the two exceptional probabilities proves (2). This is a coupling for analysis. No independent thinning assumption on the actual list is needed.

## Extend from anchor positions

Fix the target tuple before sampling. Fix a base weight vector a and the first target T₁. Choose d=ceil(D₀ r^(1/(m−1))) positions in each of m−1 anchor buckets, for slots 2 through m. D₀ is a sufficiently large constant set first. Use m other buckets for tests. They will each supply l=floor(κ n) test positions. Let ε>0 be arbitrarily small with (2m+1)ε<1 and 6ε<1. We can later take ε smaller for [full rigidity](FULL.md).

Call u covered if

    a₁u + Σ_{j=2}^m a_j X_{i_j} = T₁

for some anchor positions i_j in their respective buckets. Except with probability exp(−Ω(d)), fewer than εr/(4m) field values are uncovered.

To see this, temporarily sample the anchor positions independently with replacement. For each u, the number of representations has mean d^(m−1)/r and variance at most the mean. Two different index tuples have nonproportional linear forms on the independent positions, since their supports differ. Chebyshev bounds the mean fraction of missing values by r/d^(m−1). Choose D₀ so this is below ε/(8m). Changing one anchor position alters the covered fraction by at most 2d^(m−2)/r=O(1/d). Bounded differences gives the claimed tail. Conditioning all anchors to be distinct costs at most exp(O(d²/r)), bounded for fixed m≥3. This recovers the uniform injection. We never condition a large validation sample on an improbable sequence of exact group sums.

Choose one representation per covered u using only the anchors. For any tentative anchor labels y and tag values z define

    f(u) = (z₁ − Σ_{j=2}^m a_j y_{i_j}) / a₁

on covered inputs and zero elsewhere. Every value of f is a linear form in p₀=(m−1)d+q₀ unknowns, where q₀ is the original number of tags including any empty ones. For a genuine assignment Mc=Hz on the full list, f equals the label of every covered point in a test bucket. Indeed the corresponding anchor row is present. This reasoning applies to arbitrary z on initially empty tags too.

## Validate all choices of labels together

For each allowed weight type w and each tag i, consider the ordered solutions of Σ w_j u_j=T_i. Use one prescribed order in the m test buckets. We claim that, with high probability, **every** solution of Mc=Hz induces a function f passing

    Σ w_j f(u_j)=z_i

on at least 1−ε of the entire field slice, for every i,w. A single fixed bad assignment violates at least ε r^(m−1) tests on some slice. Removing tuples with an uncovered entry costs at most ε r^(m−1)/4 by uniform marginals. Removing coincidences costs O_m(r^(m−2)) by pairwise uniformity for m≥3. Removing tuples involving the o(r) previously exposed positions costs o(r^(m−1)). Thus at least ε r^(m−1)/2 violating tuples remain. Equation (2) with k=m, w parameter one and b≥l/2 rules out avoidance with probability greater than C₁ exp(−c₂ l), once l^(m−1)/r≥1. The constants in this last bound can be fixed independently of the final ratio l/d.

The assignment is actually chosen after the sample. Avoid a union bound over r^p₀ possible labels as follows.

1. On a realized test sample take all the linear constraints on (y,z) from covered tuples in their prescribed test slots. Pick at most p₀ of these equations spanning them. Their endpoints use at most m p₀ sampled positions. The space spanned by **all** eligible equations internal to these positions is exactly the original span. This remains true if some coefficients coincide.
2. Union over subsets of at most m p₀ of the m l test positions. For a fixed candidate subset expose its point values only. Compute its internal equations. If their kernel contains a bad assignment, choose one deterministically using only these data and the anchor values. A subset that spans all sampled equations must have this property if any bad assignment survived. Moreover the chosen bad assignment must then pass the remaining sampled equations. The analyst can use the entire field to define this choice. No search for such assignments is required by the algorithm.
3. Take l/d sufficiently large that m p₀≤l/2. Conditional on the exposed positions alone, every slot has at least l/2 unseen positions in a uniform injection from the remaining population. Apply the preceding fixed-assignment estimate to these positions. The number of subsets costs at most exp(O(m p₀ log(e l/p₀))). By choosing l/d sufficiently large this exponent is below c₂ l/2. No equation ordering or label enumeration factor is missing.

The probability of a bad surviving assignment is thus exp(−Ω(l))+exp(−Ω(d)). A union over at most r^q₀ target tuples preserves convergence to zero. The [dense equation calculation](RANK.md) now gives z_i=λ T_i+cΣw_j simultaneously for all i,w. These identities give the claimed evaluation spaces since the true labels and, where allowed, the constants realize the corresponding lower bounds. They also prove the necessary tags are active under the following direct check. For each i,w there are at least (1−ε/4−o(1)) r^(m−1) covered distinct tuples in its slice. Apply (2) to this whole set and union over i,w. Lack of an observed row would contradict this high-probability event.

This argument needs neither full column rank nor complete coverage of the ambient group by anchor sums. [Small span and stability checks](validation.py) and the [sampling checks](sampling.py) exercise these separate claims.
