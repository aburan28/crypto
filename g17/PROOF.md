# A mixed equation after eliminating a slot

**Claim.** For three unsigned slots in the full affine model below, at t=O(r^(1/3)) independent draws the probability that any available net circuit has at most eleven rows is O(r^(−1/3)). This counts every decomposition of every target. The previously unresolved class has ten rows, three active tags and five distinct points per slot. The argument is local and has not undergone outside review.

## Assumptions and projection

Use the [G16 model](../g16/PROOF.md) in an additive group of odd prime order r, identified with F_r for the proof. For each of m slots independently choose an affine permutation modulo a prime p₀ on a fixed injective point code below p₀. Its slope is uniform nonzero and the offset uniform. The random set F_i contains the points whose images are less than w. All group points are eligible. Let

    ρ=w/p₀,     L=rρ,     R=r^(1/m),     n=ceil((1+1/m)L).

At the usual threshold R≤L<R+1 for R≥10m. Write C for the event that all sizes are ≤n. Uniform single inclusion and nonpositive covariance give Pr[¬C]≤m³/L. Distinct points within a slot have the same pair probability p₂=w(w−1)/(p₀(p₀−1))≤ρ². The equality of these pair probabilities matters in the Fourier step. A pairwise upper bound alone is a weaker premise.

Targets are independent uniform points, independent of all slots. A tag identifies a draw and can occur on several rows. Each unsigned row uses one point per slot, with separate formal columns even across coincident points in different slots. Write A for the q-row incidence matrix on v distinct slot columns, H for its ℓ-tag indicator matrix and X for the unknown points. Every selected row satisfies AX=HT. Ranks are over F_r. On a circuit rank A=q−1 and a generating dependence λ has no zero entry. Put u=Hᵀλ and s=|supp u|. A net circuit has s>0. It satisfies u·T=0 and rank[A | H]=q. Any dependence with nonzero projection contains a net circuit by the [minimal support argument](../g15/RANK.md). This also covers a selector inspecting the whole pool.

Fix an ordered pattern of slot partitions and tag classes. Write D for differences from a reference row within each tag and B=DA. For a net circuit B has rank d=q−ℓ. Every assignment solving BX=0 then prescribes ℓ target values, contributing a probability r^(−ℓ) even if some values coincide. There are (t)_ℓ assignments of distinct tag indices. A neutral circuit has rank B=d−1 and cannot be counted with this exponent.

Let U_i be the column span of B_i in F_r^d, a_i its dimension, k_i the number of columns in slot i. Pick i with a_i>0 and project all columns to V=F_r^d/U_i. Write D₀=d−a_i. First fix a solution in the other slots to this projected system. The [G16 slot estimate](../g16/PROOF.md) bounds its expected number of completions in slot i with the cap indicator by

    ρ n^(k_i−a_i).

Indeed B_i has only differences and zero rows. In a consistent system each connected component has one free translation. Some edge prescribes two distinct values up to a translation. Its expected number of admissible translations is ≤rρ², and each other component has at most n choices on the cap. Equal values for distinct classes are discarded here. Independence lets us do this before averaging over other slots. Other upper bounds below may drop distinctness to enlarge the count.

## The residual estimate

Suppose D₀≥1. Choose D₀−1 projected columns spanning a hyperplane in V. Let f be a nonzero linear functional on V vanishing there. Say f touches K slots if its coefficient row on the projected system is nonzero in K blocks. No touched block can have just one nonzero coefficient, since the columns of each block sum to zero. With Z counting ordered realizations of this pattern,

    E[1_C Z] ≤ (t)_ℓ r^(−ℓ) ρ n^(v−d) · n (1/r+n^(−K)).          (1)

In particular K=2 gives a gain of order 1/R over [G16 equation (1)](../g16/PROOF.md). K=m−1 gives a gain of order R^(−(m−2)). Choose the hyperplane from the pattern independently of the sampled sets. Arbitrary linear functionals with a smaller span of zero columns need a different count.

**Reason for the hyperplane.** The D₀−1 chosen pivot values are uniquely determined once the remaining W=v−k_i−D₀+1 values are assigned. The latter must satisfy the single equation given by f. We can ignore membership of the determined pivots and allow repetitions among the W remaining choices. At least two coefficients in each touched slot remain, since pivot coefficients in this equation are zero.

**Character count.** For a slot define S_i(z)=Σ_{x∈F_i} exp(2πizx/r). For z≠0,

    E |S_i(z)|² = rρ + p₂ Σ_{x≠y} exp(2πiz(x−y)/r) = r(ρ−p₂) ≤ n.

This identity uses a sum over the full group. It holds for arbitrary fixed injective input codes, including strongly correlated coordinates. If a slot contributes b variables with coefficients c_j to the equation, character orthogonality makes its factor at frequency z the product of S_i(z c_j). At z=0 the capped magnitude is at most n^b. At z≠0 in a touched slot, bound all but two factors by n on the cap. Cauchy–Schwarz and the uncapped second moments for the two nonzero coefficients bound the expected capped magnitude by n^(b−1). These coefficients can coincide or be opposites. No independence within a slot is used.

The count for any right-hand side is 1/r times the sum over z of the products across slots, times unit phases. Take absolute values **before** choosing the right-hand side, so even the expected capped maximum over shifts is at most

    n^W (1/r + (1−1/r)n^(−K)).

Here independent seeds factor the expectation of the product of local capped magnitudes. Multiplying by the first-slot completion bound and the tag factor proves (1). The conditioning is one-way. The right-hand side may vary, but the coefficient row cannot be selected after looking at the seeds without paying for the selection.

**Alternative for a sparse row.** If any residual linear combination restricts to exactly two nonzero coordinates in a block j, one can replace the last factor in (1) by ρ even if the row lacks the hyperplane property. First project out block j. Given a compatible assignment elsewhere, the block has a forced difference between two distinct classes. If its projected rank is b, the solution space has k_j−b free coordinates. One can include the first endpoint among these since adding a common translation preserves the equations. Sum over the r possible endpoint values with probability ≤ρ² for the pair, and cap the other free coordinates by n. Multiplying by the pivot count for the remaining blocks gives the extra ρ. This holds, for instance, if two distinct rows on one tag agree in slot i and disagree in j. That row difference survives contraction of i. Both savings refer to the same residual constraints and should not be multiplied without a new independence argument.

## Why the ten-row obstruction always has a mixed equation

Set m=3, q=10, ℓ=s=3, k_i=5 for every i. Each column occurs exactly twice because a circuit has no singleton. A column joining two row positions forces their coefficients in λ to be opposite. Thus the graph formed by the three matchings is connected and bipartite. Odd cycles force zeros in odd characteristic, and more than one component with a full-support dependence would contradict minimality. Conversely a connected bipartite union has exactly the alternating one-dimensional kernel.

In slot i form a graph on the three tags by connecting the endpoint tags of each matching edge, allowing loops. In each component the sum of the corresponding u entries is zero since each edge connects opposite coefficients. An isolated tag, even one with loops, would have u_j=0. Three active tags therefore give one connected component. The intersection of the column space of A_i with the tag space im H consists of exactly the vectors constant on that graph. Since ker D=im H and rank A_i=5, we obtain

    a_1=a_2=a_3=4,     d=7,     D₀=3.

Write p_ij=dim(U_i+U_j). After contracting i, the two remaining images have dimensions p_ij−4 and p_ik−4 and together span dimension three. Their intersection has dimension

    g_i = p_ij+p_ik−11 ≥ 0.

If all three g_i vanished, then 2(p_12+p_13+p_23)=33, impossible for integer dimensions. Choose i with g_i>0. In the quotient take a basis from the j columns, then complete it to a basis using k columns. At least one k column has a nonzero coordinate in the j part, since otherwise the two spans would be disjoint. Delete that j basis column. The functional dual to it kills the two remaining basis columns and touches both slots. This is exactly the hyperplane in (1). The reasoning uses integer dimensions of spaces computed in the actual field. It does not require any comparison with rational rank.

## From one pattern to a uniform bound

For fixed m=3, constant t/R, and q≤11 the number of abstract patterns is bounded independently of r. G16's minor bound for s≤2 is O((t+t²)/r)=O(1/R). For ℓ≥3 the previous exponent in R equals

    floor(q/2) − ℓ − (q mod 2) − 2[ℓ<q] − Σ_i(floor(q/2)−k_i).

For q≤11 this is ≤−1 except at q=10, ℓ=3, all k_i=5, where it is zero. In that case s=3 remains to be treated and (1) contributes the extra n/r+1/n=O(1/R). The cap tail is O(1/R). Summing gives the claim. For twelve rows at ℓ=3 the old exponent can be one. The single mixed equation estimate alone could then leave exponent zero.

For a finite check use [G16 equation (2)](../g16/PROOF.md) at Q=11, j=3. In just the q=10, ℓ=3 term replace K₁₀(n)³ by

    K₁₀(n)³ − P + P n (1/r + 1/n²),    P = (945 n⁵)³.

There are 945 pair partitions on ten positions. Reachable net patterns in that part with s=3 receive the new bound. Other formal patterns counted in P may be discarded or included with a nonnegative weight because the few-active-tag term already covers s<3. The [integer audit](extension.py) evaluates this using a lower bound on r and an upper bound on n after collecting the nonnegative powers, with [results](extension.txt). At 256-bit order and t≤3R the total is at most 2^−34. At t≤256·3R it is at most 2^−5. The bounds concern one random seed tuple, with no prescreening of dictionaries.

[Growing arity and its limitations](EXTENSION.md) · [Tests, costs and handoff](README.md)
