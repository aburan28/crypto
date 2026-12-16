# Rigidity and acquisition on the actual list distribution

Use [the two constructions](DESIGN.md). Identify the group with the additive field F_r only in the proof. Let M be the point matrix and H the signed tag matrix. Use one column per occurrence. The feasible tag space is the kernel of H followed by projection modulo the column space of M, meaning {z : H z belongs to im M}. Its codimension g=rank[M | H]−rank M is the dimension of Hᵀ ker Mᵀ. True point coordinates realize T, and for positive signs the constant label 1/m realizes tag one. Therefore

    Y₀=span(T) for two signed targets,    Y₀=span(T,1) for three positive targets

is always feasible and has dimension q−1. Thus g≤1, even after merging equal physical columns. The task is to rule out extra tag evaluations.

## First representations

In the allowed range N*≥b^39 eventually, N*≤N<N*+1 and b⁶≤μ≤2b⁶. These follow by taking logs and bounding the rounding loss by exp(ℓ/N*). The shared data cost polynomially many bits per entry. For each interval, individual acceptance is θ=w/P, and two distinct inputs pass together with probability w(w−1)/(P(P−1))≤θ². The size variance is ≤N. Thus the size cap fails with probability ≤ℓ/N. All estimates in this paragraph and the next two precede conditioning on the sizes.

For each residual u let R(u) count all raw ordered tuples in the shared pools with sum u. Its mean is μ since there are r^(ℓ−1) original choices. Contributions from pairs with no matching slot have nonpositive covariance. In exactly j common positions, 1≤j<ℓ, each sum has a private variable. For specified matches there are at most r^(2ℓ−j−2) pairs, each retained with probability ≤θ^(2ℓ−j). The diagonal contributes at most μ. Hence

    Var R(u)/μ² ≤ 1/μ + (1+1/N)^ℓ − 1 ≤ b^−6 + 2ℓ/N.

The missing fraction of the group therefore has expectation O(b^−6). Every residual used for a uniform endpoint is uniform, conditional on the fixed padding. No assumption about three inputs of a single affine map is used.

Physical repeats must be checked also on the **derived** points. Average over a uniform endpoint x before selecting the first representative. In the count of raw tuples matched to x, summing over x leaves the ℓ original points independent uniform before filtering, since each raw tuple determines x uniquely. The chance of retention of each tuple is θ^ℓ, even on coincident physical points in different pools. For h=1 the additional point x=T₁−U agrees with any one member of U with probability 1/r, by a nonzero linear equation. At h=2 put x=U+V−T₁−C, y=T₁−U and z=T₁−V. Each leaf has the same pair bound. At the center x,y,z are separately uniform for fixed padding. Their pair equalities are nontrivial equations on the independent uniform sums U,V, and the padding points are already distinct. Thus the expected fraction of x with **any** physically invalid raw match is at most

    μ(2h−1) binom(m,2)/r.

This union bound may discard some usable endpoints. It allows a deterministic tie rule without conditioning the filtered tuple on winning a tie. By Markov and intersection, outside a set of shared seeds of probability O(b^−4), the size cap holds and the fractions missing a match and admitting an invalid match are each at most b^−2. This estimate is uniform for each fixed choice of distinct padding values.

## Dense identity on coupled endpoints

Fix any function f from the group into F_r. Include the default values used when representations are missing. Suppose on every signed slice Σ x_j=T_s the equation Σ f(x_j)=z_s fails with probability at most ε=1/16 for a uniform tuple. At the base slice translate the first two entries by +v,−v for any fixed v. Both tests hold with probability at least 1−2ε. Since m≥3 the first two coordinates are independent uniform. Consequently two independent values of f(x+v)−f(x) agree with probability at least 1−2ε. The largest atom, called a(v), has mass ≥1−2ε by the sum-of-squares formula.

For any two steps the increments along a two-step path and the increment along the direct step take their modal values simultaneously at some starting point, since 6ε<1. Thus a is additive and a(v)=λv over the prime field. Now translate the first entry of a base tuple by T_s−T₁. It becomes uniform on the requested slice. With probability ≥1−2ε both equations hold and the increment equals z_s−z₁. It must equal λ(T_s−T₁) since 4ε<1. Therefore z_s=λT_s+constant. Both signs force the constant to vanish for signed targets. This proves z∈Y₀ with an absolute error threshold even as m grows. It uses no independence of all m endpoints.

## From predetermined tests to simultaneous rank

On the good shared data fix any common assignment whose z lies outside Y₀. Both designs induce a single f by [endpoint elimination](DESIGN.md). Some signed slice must fail the dense identity with probability greater than 1/16. Draw the slice uniformly, then the uniform validation tuple. The probability of a failed identity on a surviving full block is at least

    1/(16a) − 2m/b² − binom(m,2)/r ≥ γ=1/128

for all sufficiently large b. The loss uses only uniform marginals and pairwise independence on the true slice. A failure rules out every completion to the private labels. This estimate is conditional on any earlier block history and any surviving common vector fixed before the fresh block.

For a predetermined deletion of d blocks, process the other L−d blocks in order. Every time g=0 select a vector still feasible on the earlier reduced constraints with tag outside Y₀. Such a vector exists by the codimension identity. This selection is conceptual. A newly failing constraint increases the rank of the common equations. Score one success for an increase or if g=1 was already obtained. Let Z be the total score. Each conditional success probability is at least γ. Iterating the conditional moment of exp(−indicator) gives

    Pr[g=0 at end] ≤ Pr[Z≤D₀] ≤ exp(D₀ − (1−exp(−1)) γ(L−d)) ≤ exp(−γL/2).

The log number of deletion sets is at most d log(eL/d)≤γL/8 by the specified constants, with natural log and zero cost for d=0. Union over sets and monotonicity yield g=1 simultaneously after all allowed deletions, with failure ≤exp(−3γL/8) on the good initial data. This is the conditional rank argument from [G30](../g30/RANK.md) applied to new private rows. The actual stopping rule uses a verified direction. It never searches the ambient field for a failing labeling.

Every assignment with wrong tags therefore violates more than d selected blocks, and hence more than d indexed original rows. Each selected block has only 1+(2h−1)m original rows. In particular inverse-polynomial robustness is with respect to the acquired system. No such fraction is claimed for the population of all combinations of many representations. The bounded extension in [the lift note](LIFT.md) contains the selected system, so the existence and row-deletion statements persist there.
