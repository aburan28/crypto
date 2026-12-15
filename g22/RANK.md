# Which labels matter?

Let G be cyclic of prime order r. For proofs identify it abstractly with the additive field F_r, so the n column points have coordinates X∈F_r^n and the target points have coordinates T_i. This identification is for analysis only. No coordinate relative to a generator is supplied to the search. Every permitted row has m distinct point columns in different buckets, with nonzero coefficients reduced modulo r. Keep distinct formal coefficient vectors. Put

    F = Σ_a 1/∏_c k_c(a)!,    A=(r/F)^(1/m),    S=(r/F)^(1/(m−1)),
    x=F L^m/r,                 x/L=(L/S)^(m−1).

As in [G20](../g20/FAMILY.md), a ranges over distinct multisets, and k_c counts a coefficient's multiplicity. Here m≥3 and the family size are **fixed** as r grows. All estimates permit the nonzero field coefficients to depend on r under the stated total conditions. A is the bounded-density list scale and S the scale of a linear number of decompositions per target. L is the expected list size or the deterministic sample size. The normalized count x is a scale. Distinct-bucket restrictions and finite list fluctuations affect the observed count.

## Exact identity

Discard empty target blocks and retain their original draw indices on all other blocks. Let q be the number of active tags. Let M be the matrix of all rows, H the matrix of unit tag vectors, P one representative row per tag, and D the matrix of all other rows minus the representative of their tag. Every rank here is over F_r. If V=ker D, then

    Y = P V = {z∈F_r^q : Mc=Hz for some column labels c},
    g = dim Hᵀ ker Mᵀ = q−dim Y = q−rank M+rank D.                 (1)

Indeed Dc=0 means exactly that evaluation is constant within each tag. The kernel of P on V is ker M. Subtracting representatives from the augmented rows gives rank[M | H]=q+rank D, and subtracting left nullities proves the projection formula. Equivalently Y is the orthogonal complement of the projected dependencies. Thus the relevant obstruction is **the dimension of the evaluations**, even when V itself is large.

Every vector supported on untouched columns is invisible in Y. More generally all n−rank M dimensions of ker M are invisible. Isolated columns contribute exactly their number of independent coordinate directions. The excess beyond these is a useful diagnostic. If identical formal rows share a tag, deduplicate them. If independent tags happen to have the same target value, keep both tags. The formula also handles empty pools by q=0.

## Unavoidable directions and the fewest tags

The true vector X is in V and gives T. Thus a single nonzero target has zero projected dimension. For one common nonzero coefficient total σ, the constant vector is in V and gives σ times the all-ones tag vector. Two distinct target values then force g=0 even if the row count is arbitrarily large. In particular a surplus of rows over columns does not answer the acquisition question.

For two allowed multisets with different totals σ₁,σ₂, a constant vector evaluating to one value inside a tag containing both types must be zero. This removes the constant direction. There can still be other directions. The [upper proof](VALIDATION.md) shows that, in the specified sampling model, with high probability the evaluations are **exactly**

* span{T,1} for one fixed nonzero total and distinct target values,
* span{T} for two different totals and at least one nonzero target.

Three independent uniform targets in the first case and two in the second therefore give g=1 with probability tending to one. Exceptional repeated or zero values cost O(1/r) for fixed tag count. For weights 1,…,m the total is m(m+1)/2, nonzero for sufficiently large r. For [G20's base chains](../g20/FAMILY.md), one permitted chain is 1,…,m. Changing only the final parent from 1 to 2 replaces m by m+1. The totals differ by one. This uses m≥3. Under G20's nonwrapping hypothesis the family has F=(m−1)!. The positive proof needs only those two weight types, so its constants depend on m. It does not give a growing-m factorial improvement.

## A dense functional equation

The following elementary stability calculation is used twice. Choose nonzero weights a₁,…,a_m and t,z∈F_r. Suppose f on F_r satisfies

    Σ a_i f(u_i)=z

on all but an ε fraction of the ordered solutions of Σ a_i u_i=t. Suppose 6ε<1. For each **fixed** h translate the first coordinate by h and the second by −a₁h/a₂. This permutes the solution slice. The original and shifted equations both hold with probability at least 1−2ε. Subtract them. Since m≥3 the first two coordinates on a uniform solution are independent uniform. The two resulting scaled differences are independent and equal with probability at least 1−2ε. Therefore Δ_h f(u)=f(u+h)−f(u) takes one value b(h) on at least 1−2ε of all u.

For any h,k the three differences for h at u, k at u+h, and h+k at u all equal their respective typical values for some u by the union bound. Thus b(h+k)=b(h)+b(k), so b(h)=λh in the prime field. For two independent uniform points the values of f(u)−λu agree with probability at least 1−2ε. A mode c therefore gives f(u)=λu+c on at least 1−2ε of the field. On any other target and weight slice where the same f passes with error at most ε, the marginal of each coordinate is uniform. If (2m+1)ε<1 some solution satisfies both that test and all m affine identities. Its evaluation equals λt+cΣ a_i for that slice.

[Exhaustive label and projection tests](algebra.py) · [Counts](algebra.txt) · [Difference tests](validation.py) · [Counts](validation.txt)
