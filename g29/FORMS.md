# Sharing arbitrary linear measurements across a batch

Here is a second obstruction with **no coordinate menu**. In the [batch setting](BATCH.md) one term may be an arbitrary complex function of up to d affine forms over F_M on **all 2L fresh coefficients together**. Even the directions can be selected using the entire list and prior history. Allow an arbitrary sum of R such terms with different maps and functions. These are fixed as functions of the batch before drawing its coefficients. The terms need not be separated in any common basis. A term may also be multiplied by any one character of the full input. The model measures the final expansion, including any postprocessing of interest.

For k prescribed requests S, let W be the product of their centered raw counts, as in the [joint event proof](BATCH.md). The other coordinates are ignored by W. Use the same hash width θ on all requests and the good count event n_i θ≤1/2. For any affine flat V of dimension d≤2k in frequency space,

    Σ_{ξ∈V} |Ŵ(ξ)|² ≤ θ^(2k−d).                                      (1)

This is a deterministic assertion for arbitrary distinct word sets satisfying the count caps. The Fourier normalization uses averages. No random-pool typicality beyond the caps is needed.

## Proof by fibers

For one centered count, the squared Fourier masses lie on n distinct lines through zero. At frequency zero the mass vanishes. On any affine flat of dimension j in this pair of coordinates their sum is at most θ^(2−j).

* A point has mass ≤θ² by the coefficient bound in [SCALAR](SCALAR.md).
* A line through zero picks up at most θ(1−θ) by Parseval on one interval. A line missing zero intersects each contributing line at most once, for mass ≤nθ²≤θ.
* The whole plane has mass nθ(1−θ)≤1.

For W, intersect V with the condition that every unused pair is zero, since the coefficients vanish elsewhere. If nonempty this gives a flat of dimension d′≤d on the k active pairs. Its projection on the first pair has some dimension j in {0,1,2}. Each fiber on the remaining pairs is a translate of the same (d′−j)-dimensional vector space. Apply induction to each fiber and sum against the first factor's masses. The bound is θ^(2(k−1)−(d′−j)) θ^(2−j)≤θ^(2k−d). The starting case on zero pairs has mass one. This proves (1).

A function of d linear measurements is invariant under their common kernel, hence its Fourier support lies in the span of the d forms. Offsets can be absorbed in the function, and the optional character translates the support. For any sum Z of R terms the union bound on mass and Cauchy–Schwarz give

    |E[conj(Z)W]| ≤ ‖Z‖₂ √(R θ^(2k−d)).                              (2)

Neither overlapping supports nor arbitrary cancellation introduce a condition number. Different term dimensions may be charged by summing their individual bounds inside the square root.

## Consequences and sharpness

For k=1 and d=1 a sound Boolean assertion with probability p satisfies p≤4Rθ. A sufficiently accurate approximation to the raw count or nonempty bit also needs Ω(1/θ) terms by the constant correlations in [SCALAR](SCALAR.md). The raw count itself uses exactly n terms in the direct word expansion, n=Θ(1/θ). A single measurement can combine arbitrary slopes and offsets. The resulting lower bound permits an arbitrary function of that measurement.

For a sound joint flag on S, (2) gives p_S≤4^k R θ^(2k−d). If every k-set flag has the stated form and at least k assertions are obtained with probability η, then

    R ≥ η / (binom(L,k) 4^k θ^(2k−d)).

For d=k, L≤2^o(b) and η≥2^−o(b), this is 2^(k(b−o(b))). If each individual sound flag is a sum of D functions of one measurement each, its product with k−1 others has at most D^k terms on k measurements. Even with each measurement mixing the entire batch, D≥2^(b−o(b)). Counting a single explicitly materialized common bank of D such terms with linear readouts gives the sharper binom(D+k−1,k) product bound and D≥k·2^(b−o(b)). As in the rank model the k factor here coexists with subexponential slack.

Products of k counts have an explicit expansion of ∏ n_i terms on k measurements by distributing the sums. They have correlation ∏ Var F_i with W and squared norm ∏ E F_i². Inequality (2) gives the matching leading exponent k b for this statistic on the typical lists, since every variance is bounded below and second moments are bounded above by constants. This comparison is for counts. The decision need not share this upper representation. Constructing the sets of words already costs [exponential work](COSTS.md).

A concentration of fresh coefficients on a short slope library invalidates the uniform Fourier measure. Even on uniform inputs a term receiving both coordinates of one request can evaluate its entire answer by fiat at d=2, k=1. Likewise an unrestricted function of many shared forms is outside the low-dimensional sum model. The result gives no computational lower bound for these escapes or for dependencies between future and past coefficients. [Direct numerical checks](fourier29.py) enumerate all affine flats in four dimensions over F₇ using the transform of two simultaneous counts.
