# Conditional acquisition under the actual draws

Use the [three designs](DESIGN.md) and [growing range](COSTS.md). All probabilities are for prescribed targets, including the positive case, unless stated otherwise. Identify the group with the additive field of order r for proofs only.

## Before selection

Write n_i for the sizes, V=∏n_i, μ=N^ℓ/r, R(t) for the raw word count, and ρ(t)=R(t)/V. The [two-input calculation](../g32/PROOF.md) uses independent affine permutations between slots. Two distinct codes in one slot pass together with probability w(w−1)/(P(P−1))≤(w/P)². For two tuples matching in k specified slots, 0<k<ℓ, there are at most r^(2ℓ−k−2) pairs of prescribed sum since both equations have private entries. Disjoint tuples have nonpositive covariance and the diagonal contributes at most μ. Thus

    E[(R(t)/μ−1)²] ≤ 1/μ + (1+1/N)^ℓ−1 ≤ b⁻⁶+2ℓ/N.

Also Var n_i≤N. Apply Markov to the group average of the first display, before any size or occupancy conditioning. With probability 1−o(1) the average is ≤b⁻⁴ and n_i=N(1±1/ℓ) for every i, the latter failing with probability ≤ℓ³/N. On this event V/(rμ)=1+O(b⁻²) by Cauchy. Consequently

    δ² = r⁻¹ Σ_t (rρ(t)−1)² = O(b⁻⁴),
    TV(ρ,uniform) ≤ δ/2,            |r(ρ*ρ)(t)−1| ≤ δ² for all t.

For the last inequality expand the centered terms and use Cauchy on a reflected translate. Convolving with additional independent words preserves the pointwise bound. The fraction of holes is at most b⁻⁴. In particular (2) is nearly uniform **pointwise** given the guest, common data, earlier attempts and signs, before selecting any answer. The two demands after a feed are correlated. Fixing the first history leaves the next fresh draws unchanged. The L² statement alone would not justify multiplying a total variation error by L.

## Physical checks

On size-good lists, a linear equation on independently sampled entries with one nonzero coefficient has probability at most 2/N by fixing the other entries. In each fixed half, repeated entries and z equaling a member are such equations, including coefficient 2. At a center use distinct padding, y outside the padding, and the opposite slopes of x and z in p(H). For the control, x,y,z have coefficient vectors (1,1),(−1,0),(0,−1) in U,V. Comparisons to fixed points or one another are nontrivial. Independent halves give the same bound for coincidences in the validation row. Thus the joint anchors, fixed fillers and a guest test cost failure O(poly(m)/N) per draw and can be redrawn. For a uniform cap use at most b² trials per such selection and restart on exhaustion. The probability of any exhaustion over the trial is o(1). Equivalently analyze uncapped draws then subtract the cap event once.

A lexicographic winner may be severely biased. Fix any admissible common data and guest. Among **all** V words, at most O(V poly(m)/N) violate a new within-word row check or collide in x with the fixed part of the validation. Each word specifies one demand. Thus by the pointwise bound these faults in any matching word cost O(μ poly(m)/N). For a comparison with an x from a fresh word, first fix that one word. There is at least one other fresh word. The remaining demand is within δ/2 of uniform, so the same counting costs O(μ poly(m)/N+δ) for the event that any match collides with this x. This also covers the control's final x. Sum over fresh endpoints. Prior physical failures, missing answers and all bad checks together have probability o(1), uniformly conditional on the history before drawing the new words. This bound is used once per rank increment. No assertion that every block passes is needed.

## Three functions suffice

Fix the common point labels and proposed tags outside Y₀ from [the design](DESIGN.md). Conditional on a valid guest, expose all but two fresh words before picking s. This is just a reordering of independent draws. On a complete block the induced test is

    f(W₁)+f(W₂)+g(K+T_s−p(W₁)−p(W₂)) = z_s + k,

where f sums shared labels and z_s=σz_i. Constants K and k collect the already fixed data, including −m z₁ in the control's right side. The function g sums the labels of the raw first word for each demand, with arbitrary defaults on holes. The rule defining g must be fixed before those two words and s, with no extra dependence on the slice. Later verification may discard a block.

Replace the two fresh sums by independent uniforms, retaining independent conditional distributions of their words given the sums and defining arbitrary defaults on holes. This costs at most δ in total variation. Realize the random labels by two independent tables F₁,F₂, drawing a conditional value at every argument for each, only conceptually. The tables may give different values on a common input. Fix both tables.

Suppose every signed slice has error at most ε=1/16. At the base slice translate (x,y) by (v,−v). Simultaneous success forces

    F₁(x+v)−F₁(x) = F₂(y)−F₂(y−v)

with probability ≥1−2ε. The values are independent. Each has a modal atom of mass ≥1−2ε by bounding agreement by the maximum mass. Different modes would give agreement ≤4ε. The F₁ modes a(v) are additive since for any two increments and their sum the three modal events along a triangle intersect by 6ε<1. Thus a(v)=λv over the prime field. Now translate just x by T_s−T₁ and switch the slice. This leaves the g argument unchanged. The increment equals z_s−z₁ with probability ≥1−2ε, so it equals λ(T_s−T₁) by 4ε<1. Both signs force zero intercept. Positive tags allow one common intercept. This contradicts the choice outside Y₀.

Every fixed pair of tables therefore has error greater than 1/(16a) averaged over the a≤4 signed choices. Average over the tables and over the exposed words. Subtract δ and the preceding **unconditioned within this attempt** discard bound. This gives conditional probability at least γ=1/128 of eliminating the proposed assignment, including in the second attempt of a pair. If the closure policy is chosen separately after seeing the tag or the two free words, this argument is unavailable. The lower [support bound](SUPPORT.md) permits such postselection.

## Simultaneous rank

Take D₀=ceil(2ℓN)+2m+q+1 to bound the common point and tag dimension. Take L the least even integer ≥32(D₀+b)/γ and d=floor(γ²L/128). Prescribe d attempted positions for deletion. Process all histories in order, scoring only kept positions. As long as g=0, a surviving common assignment outside Y₀ exists by codimension. Choose any such assignment from the kept prefix. Each new violation increases reduced rank. Score an increase or already achieved g=1. Each conditional score has chance ≥γ. Iterating its negative exponential moment bounds failure by

    exp(D₀−(1−exp(−1))γ(L−d)) ≤ exp(−γL/2).

This is [G32's rank argument](../g32/PROOF.md) on the new reduced rows. A failed or deleted first block can influence the next guest and is still in the conditioning history. The log number of deletion sets is ≤d log(eL/d)≤γL/8 in natural logs. Union and monotonicity finish the proof. This covers arbitrary subsequent losses within d and additions of valid equations. It does not guarantee success for arbitrarily chosen replacements throughout the batch.
