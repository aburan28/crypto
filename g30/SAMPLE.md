# Coverage under the actual compressed-code law

Use the [parameters](THEOREM.md). The following bounds also work for any specified injection into the filter field. All estimates first expose shared pools and the optional reference. Endpoints for later blocks are independent of these data. The residual table is never an input to the algorithm.

## Counting representations

For any residual u let R(u) count all raw tuples from the k shared pools with sum u. Ignore physical repetitions for this count. For each fixed point the retention probability is w/P. Two distinct inputs of the same permutation pass together with probability w(w−1)/(P(P−1))≤(w/P)². The affine law is uniform on **pairs** of distinct images. No higher independence is used.

For fixed u there are r^(k−1) unconstrained tuples, so E R(u)=μ. For two tuples with j coinciding slots, 1≤j<k, the equations each have a private variable. With the j slots specified the number of choices is at most r^(2k−j−2). Joint survival on exactly this overlap is bounded by (w/P)^(2k−j). With zero coincidences covariance is nonpositive. The diagonal contributes at most μ. Therefore

    Var R(u)/μ² ≤ 1/μ + (1+1/N)^k − 1 ≤ b^−6 + 2k/N.

For k=2 one changed position alone is impossible, which only improves the bound. The fraction of u with R(u)=0 has expectation at most this same bound by Chebyshev. By Markov the fraction is ≤b^−2 except with probability O(b^−4). Each pool size has mean N and variance ≤N. The event that all sizes lie between (1−1/k)N and (1+1/k)N fails with probability ≤k³/N. Thus the total n_A of shared occurrences is at most 2kN. All probabilities over shared seeds so far precede any conditioning on those events.

For a uniform residual u independent of the filters the fraction with **any** internally repeated tuple has expectation at most μ binom(k,2)/r. Indeed the underlying group entries averaged over u are independent uniform, and retention in different positions is independent even on the same point. Applying Markov again shows this fraction is ≤b^−2 except with probability at most b²μ binom(k,2)/r. This handles k=2 without assuming pairwise uniform entries conditional on the sum.

In U the chance of no reference is (1−ρ)^b. Given success C is uniform independent of the shared pools. On their size event the probability it equals any shared point is ≤2kN/r. Include avoidance in the good event. With the parameter range in the theorem all combined exceptions are O(b^−4). In particular N≤b³√r+1 and μ≤2b⁶ eventually. No conditioning on future endpoint tests is involved.

## Transfer to each fresh validation block

Fix these good initial data. The chance all t endpoints of a block are present is ρ^t. Conditional on this they are independent uniform points even given all earlier blocks. Every requested residual is uniform, individually. This follows by fixing the other endpoint when present, using its nonzero coefficient, or using the invertibility of the coefficient 2 in the dilation row. Different residuals within a block need not be independent.

Declare a block clean if all a+t patterns have a raw tuple, the first tuples are internally distinct in each row, and there is no physical coincidence of endpoints with the shared list, reference or each other. The last condition is deliberately stronger than necessary. Conditional on the endpoints being present the failure probability is at most

    2(a+t)b^−2 + t(n_A+1)/r + binom(t,2)/r ≤ 13 b^−2

eventually. Only a union over a constant number of patterns was used. The same endpoint points may recur in later blocks. The bound does not require **all** blocks to be clean at once.

Fix any common label assignment including the tags with z outside Y₀. Extend it by the first-tuple function of [the identities](IDENTITY.md), using defaults. In U the formal failure probability conditional on endpoints present is greater than 1/32. In W it is greater than 1/(8b). Subtract the last displayed loss. For all sufficiently large b the chance of a clean block with a failed identity, including the endpoint draw, is ≥γ in either construction. Such a block cannot be satisfied by any endpoint labels. The bound is uniform for the assignment fixed **before** this block. Later assignments are handled by [the rank argument](RANK.md).

## Raw volume

After the size event the total number of shared tuples is at most (1+1/k)^k N^k≤exp(1) N^k. The residual of any attempted pattern conditional on endpoints present is uniform. Thus each attempted pattern has mean raw population ≤exp(1) μ on the fixed shared lists, counting empty blocks at zero. By Markov the full raw volume is at most exp(1) b³ μ (a+t)L with additional exception ≤b^−3. This estimate is imposed only after the rank proof. A cap on raw volume does not enter the decision procedure. The full count can include invalid repetitions, making a lower bound on the fraction of separated violations using this denominator conservative.
