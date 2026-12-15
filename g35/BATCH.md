# What survives specialization to the actual validation batch?

Here is a quantitative obstruction to using a small multiplicative image as a **reusable coefficient oracle**. It allows a batch-specific image, arbitrarily high-degree features, nonlinear joint readout, auxiliary address moments and erasures. It requires correct responses under changes of slot weights. That is a real restriction. The fixed numerical computation in [the recovery theorem](ISOLATION.md) has fewer obligations.

## The interface

Fix the actual pools, padding, all M=mL attempted endpoints of the shared-bank experiment, targets and masks. Allow the program to see them all first. Let a=ℓ−1. Even the selected requests, including a subset for just one useful projection, may be chosen now. Positions refer to attempted occurrences and need not be distinct physical values.

Choose any channels as in [the composition lemma](COMPOSITION.md), with defects δ_j≤1/100 on the **original pools**, Δ=Σ_j δ_j. Suppose none admits r-torsion. The full vector of products on one word I is denoted by σ(I). Grant the decoder arbitrary aggregate measurements of the following type over a common field containing the address digits. For new arbitrary field weights w_i on the individual slots the only input about these weights is through

    Σ_I (∏_i w_i(I_i)) A_ν(I).

The functions A_ν can depend arbitrarily on σ(I), the batch and the lists. Additionally allow side features. For each slot i≥2, fixing all other entries and restricting to **any** class on which the slot labels across channels are identical, the restrictions of all A_ν belong to a common space of dimension ≤D on that class. The space may depend on i, the class, lists and batch, and must work for all fixings of other entries and all probes. This condition is automatic with D=1 for arbitrary functions of the joint signature and first entry. Multiplication by powers c(I)^j for 0≤j≤H costs D≤H+1 by expansion in the local digit c_i. In particular both G34 and G35 moment side features are permitted. Any functions of the first entry, including all masks, are free here. A separate arbitrary test that discloses the weight vector is outside the interface.

The decoder may use all probes, even adaptively within these spaces. For a served request it must return the weighted sum of words at that residual passing its prescribed first mask, for every choice of weights. An unmasked query, a zero test of this weighted sum, or prescribed nonzero scaling on the matching words works too. A served hit means at least one matching word exists before the new weights. Assume the selected requests and these obligations are fixed before varying weights. This prevents a decoder from simply hardwiring correct outputs for one input. It does not limit the preprocessing used to choose the images.

## Quantitative conclusions

With probability 1−o(1) on the actual G32 law, simultaneously for all these choices,

| Required coverage | Necessary lower bound on Δ + aD/N |
|---|---:|
| Unmasked coefficients with hits at any fixed positive fraction of M positions | Ω(a) |
| At least one served hit from any of the K shared masks at each of a fixed positive fraction of M positions | Ω(a K^(−1/a)) |
| Served hits at every active endpoint of even one verified occurrence projection, allowing unmasked requests too | Ω(a/b⁹⁶) |

The last line requires coverage of the active positions, even if the decoder is free to choose the masks and valid alternatives there. It does not say that any method of producing a projection is a coefficient oracle. With D polynomial in b and optimizing arity a of order (log b)^(1/4), K=O(log b) gives K^(1/a)→1. Thus the bank still needs total composition defect Ω(ℓ) under the small individual error hypothesis. Exact pushforwards with zero defect need D=Ω(N) there or a torsion escape. On the [large-order family](COMPOSITION.md) an explicit algebra representation admitting such torsion requires dimension times extension degree ≥√r/b⁴. These are costs in stated resources, not an unrestricted time lower bound.

## Exceptional addresses must account for every match

In each slot i≥2 collect all entries with some nonmodal label into B_i. The remaining class has identical labels. Add to B_i each coordinate on that class whose singleton indicator is in the side-feature space. There are at most D such coordinates by independence. By the lemma the total s satisfies

    s=Σ_{i≥2}|B_i| ≤ 8NΔ+aD.

Consider a matching word for a served coefficient. Fix all slots except i by delta weights at its entries. Any other point in slot i changes the sum since the original code and affine image are injective. The requested output on weights supported on the ordinary class is therefore a nonzero multiple of one coordinate, if that match uses the class. If the coordinate functional lies outside the measurement space, a vector in the common measurement kernel has a nonzero such coordinate by elementary linear algebra. It and the zero vector give identical transcripts and different required answers, even for a zero test. Hence **every** matching word uses B_i in every i≥2. The same argument handles S₁ alone away from a zero address. There is at most one all-zero word and the chance it occurs at any attempted position is ≤M/r=o(1). Weights encoded only by hardwired first masks do not provide these delta experiments.

## The unmasked line

With high probability all but o(M) positions have R≥μ/2 and no two alternatives there agree in any slot. This follows from the [pair estimates](ISOLATION.md), uniform marginals and Markov, without conditioning on winners. For a fixed entry of slot i, count at each position its occurrences in raw matches, setting the count to zero at positions with any shared-slot repetition among alternatives. It is now at most one. Given the lists, each position has expectation ≤e μ/N since fixing the entry leaves at most e N^(ℓ−1) words. Blocks are independent and block totals lie in [0,m]. With high probability every entry has total ≤2e Mμ/N. Indeed scale block totals by m and apply the exponential moment bound for independent variables in [0,1], using exp(tz)≤1+z(exp(t)−1) at t=log 2. The tail per entry is exp(−Ω(Mμ/(mN))), enough for a union over ≤2ℓN entries.

Serving any fixed fraction of M therefore accounts for Ω(Mμ) matches in every slot. Each B_i must have size Ω(N). The argument counts raw alternatives even if the projection uses just one.

## A sparse bank or just one verified projection

Condition on lists, masks, padding and signed block choices satisfying the size events. Let W be the union of first entries allowed by all masks, of size O(KN/μ), or the entire first slot if unmasked requests are permitted. For **fixed** sets B_i the probability that a uniform residual permits any qualifying word is at most

    |W| ∏_{i≥2} |B_i| / r ≤ C U (s/(aN))^a,

with U=K for the bank and U=μ in the unrestricted case. This counts words and allows repeated sums. From k postselected positions discard at most one per fully selected block. There remain at least floor(k/2) in proper projections of slices. For a fixed g of these positions the residuals are independent uniform. We count possible position sets before using independence. Summing over all collections with total ≤s≤aN and all such sets costs at most

    (2e aN/s)^s (e M/g)^g [ C U (s/(aN))^a ]^g.                 (1)

Here the first factor bounds the binomial sum in at most 2aN entries. Round s down, with zero size impossible for a hit. Only positions in proper projections are included in the probability estimate. No count of algorithms or bounds on arithmetic degree enter.

For k at least a fixed fraction of M, take g of order M and s=c aN K^(−1/a). Then the logarithm of the first factor is O(aN), that of the second O(g), and the final factor has log g(log C+a log c). For a sufficiently small fixed c this tends to minus infinity in the total, since g/N→∞. This proves the bank line.

For a useful projection apply [G33's all-alternatives support theorem](../g33/SUPPORT.md) on occurrence columns with separate private joins. It forces >N/b⁹⁶ active positions with high probability. Intersect this event **after** bounding (1) for g=floor(N/(2b⁹⁶)), U=μ and s=c ag. In the log divided by g the positive terms are at most

    c a log(2eN/(cg)) + log(eM/g) + log(C μ),

and the negative term is −a log(N/(cg)). Since M≤Nb² eventually, N/g is of order b⁹⁶ and a→∞, any sufficiently small fixed c works. This proves the final line. This argument would fail for shared private joins across unrelated tuples or projection using only merged physical columns.

## A comparison attaining the large defect scale

Partition each slot into a bounded number of pieces of relative size ≤1/250, possible for large N. In one channel per piece give entries in the piece distinct nonidentity labels, all others identity. Use additive F_p represented by 2 by 2 unipotent matrices. There are enough labels since N=o(p). Only one slot varies in a channel. With Ψ=Φ and K constant identity the individual errors are ≤2/250 and Δ≤2ℓ. The joint label now identifies every word. This is a genuine small-dimension, D=1 escape if one pays total error of order ℓ.

For completeness one need not read a separate measurement per word. Number each slot's entries starting at zero, form f_i(t)=Σ_j w_i(j)t^j and measure ∏ f_i(t) at 1+Σ_i(deg bound_i) distinct field values, using degree bounds equal to slot sizes minus one. Each is an allowed separable function of the signatures. If all vanish, some slot vector is zero, and all answers vanish. Otherwise at a nonzero evaluation measure w_i(j)∏_{k≠i} f_k(t) for every i,j. These are also allowed probes. Division by the first product gives w_i(j)/f_i(t), so every product weight is recovered up to the same known factor. Direct scans and ordinary evaluation need N² poly(b) bit work and N poly(b) bits for a base or quadratic field. Then charge the full [dictionary computation](COSTS.md) on those weights. This exhibits the scale of the interface tradeoff without solving the original cost problem.

## Limits

A fixed numerical answer, a nonlinear map of the individual input weights before aggregation, a nonunit representation, or composability tested only within a thinned list is outside one of these hypotheses. Even an exact linear functional of one fixed input may be easy while all reweightings are difficult. Uniformity in the batch here allows postselection of requests and coefficients on the actual instance. It never converts the test of two independently chosen words into a necessary property of all convolution algorithms.
