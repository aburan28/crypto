# A rank bound for one scalar answer after full specialization

Consider the original G27 hash, independently of [the alternative sampler](PREFIX.md). Fix one unshifted pattern, m→∞ and m² log b=o(b). Let T be its true raw words encoded as integers in [0,2^l), with one representation per tuple, including repetitions of physical points. Write n=|T| here, X=N^m/r, H=ceil(2X). Use the G27 prime M>max(2^l,8H) of O(b) bits, chosen independently of pool seeds. Set I=[0,floor(M/(2H))) on the integers, θ=|I|/M. For fresh uniform a,c in F_M define

    F(a,c) = Σ_{y∈T} 1_I(ay+c),        λ=nθ,        G=F−λ.

F counts distinct visible answers. It need never be computed by the acquisition procedure. The decision bit is B=1{F>0}. By [the pattern count](../g27/ACQUIRE.md), simultaneously X/2≤n≤2X except with probability o(1). Hence λ is between positive constants and ≤1/2. The hash values at different words are pairwise independent, giving Var F=nθ(1−θ), and Pr[B=1]≥λ(1−λ) by the singleton union bound. Both yes and no have constant probability. Further l=(2+o(1))b and X=2^(b+o(b)).

## Model of shared algebraic evaluation

Allow the two independent query coordinates u,v to be **any invertible affine change** of (a,c) from a public menu of 2^o(b) choices fixed independently of the pools. One coordinate can mix both a and c. Either coordinate can be recoded by a bijection. Given the whole list, the target and any prior history, an evaluator can select a basis from this menu, preprocess arbitrarily and return a scalar

    Z(u,v) = Σ_{j=1}^R L_j(u) R_j(v)

with complex values. Arbitrary functions, signs, cancellation, and nonlinear processing within each side are permitted. The final matrix rank over ℂ is what matters. This also includes scalar outputs compiled globally from many mixed products when they have a low-rank expansion. A degree-D polynomial of w shared separable features costs rank at most binom(w+D,D) by expanding into monomials. A sum of rank-R matrices followed by an unconstrained nonlinear decision can have much higher rank. We quantify this distinction below. The bound applies even if preprocessing was free. Runtime consequences require an implementation model that charges the representation or the mixed operations.

Use normalized singular values, namely those of the matrix of values divided by M. Its squared Frobenius norm is the mean square over fresh hashes. For all the allowed coordinate systems and all patterns on the same typical list, we will prove

    Ψ(G) = Σ_j s_j(G)^4 ≤ 2^(−b+o(b)).                             (1)

## Two different address strings on the actual pools

For distinct specified words y,z, let j be the number of slots in which they differ. Out-of-range images make the joint probability zero. Otherwise each unchanged input of the two tuples must hit one specified image, while the two distinct inputs at a changed address must hit two specified images. For j≥1 the equations have private points, so at most r^(m+j−2) choices meet both targets, ignoring inequalities. Codes are prescribed and injective. Hence

    Pr[y,z∈T] ≤ r^(m+j−2) P^(−m) (P−1)^(−j) ≤ 1/r²               (2)

since P>r. This is an unconditional calculation. No assumption of a uniform random subset T is used. For example, when j=1 there are actually no such pairs.

## Fourier calculation

Write χ(x)=exp(2πi x/M) and f_k=M^−1 Σ_{x∈I} χ(−kx). Orthogonality gives

    G(a,c)=Σ_{k≠0} f_k Σ_{y∈T} χ(k(ay+c)).

The coefficients obey |f_k|≤min(θ,1/(2|k|_M)), where |k|_M is the positive distance to zero. This follows by summing the geometric series and using sin(πx)≥2x on [0,1/2]. Thus Σ_{k≠0}|f_k|=O(log M). Coordinates are prime-field coordinates for the hash only.

After substituting a,c as affine functions of u,v, the nonzero Fourier coefficients occupy positions

    (k L(y), k R(y)),     k≠0, y∈T,

where L,R are affine forms whose two coefficient vectors are independent. The offset of the substitution contributes a phase. All positions are distinct, since the original positions (ky,k) are distinct. The Fourier coefficient matrix A has exactly the normalized singular values of G, by the two unitary character transforms. At least one form is nonconstant, so transpose if needed to make it L. Write ρ_i and κ_j for the sums of absolute values on row i and column j. We have

    max |A_ij| ≤ θ,              max κ_j ≤ max(O(log M), nθ).

For nonconstant R, at most one word contributes for a fixed j,k. For constant R, its value is nonzero and at most one k contributes for each j.

To estimate S=Σ_i ρ_i² expand over k,k′≠0. For the same word and k=k′ the contribution is at most nθ by Parseval. If k≠k′ the same word must satisfy L(y)=0, so the sum costs at most (Σ|f_k|)². For two distinct words, fixing y,k,k′ forces at most one z by k L(y)=k′ L(z). There are at most 2^l possible y. Using (2),

    E_pool S ≤ Xθ + (1+2^l/r²) (Σ|f_k|)² = 2^o(b).

This expectation precedes the conditioning on typical counts. By Markov, a union over J patterns and the menu, and multiplication by b² in the threshold, S≤2^o(b) except on a set of seeds of probability o(1). This permits a data-dependent choice among the menu. It does not establish uniformity over all M² possible affine forms selected without a menu bound.

Now expand tr((AA*)²). Replace one factor of each summand by its largest magnitude θ, and sum the other three along the remaining path. Explicitly

    Ψ(G) ≤ θ Σ_{i,j} |A_ij| ρ_i κ_j ≤ θ (max κ_j) S.

This proves (1) since θ=2^(−b+o(b)). The bound uses no independent-query approximation inside a hash.

## Consequences for the root decision

For any score Z of rank ≤R, write ‖Z‖₂ for its root mean square on fresh queries. Orthogonal projection onto its column span and two applications of Cauchy–Schwarz give

    |E[conj(Z)G]| ≤ ‖Z‖₂ (R Ψ(G))^(1/4).                           (3)

Indeed for the rank-R orthogonal projection Π, the squared projected norm of the normalized matrix is tr(Π AA*)≤√(R Ψ) in matching coordinates. In particular the bound is uniform over every history-dependent choice of factors. It does not charge for every possible prefix.

* **Exact or approximate decisions.** E[BG]=λ(1−E B)≥λ/2. A predictor with sufficiently small constant mean square error for B still has positive constant correlation by Cauchy–Schwarz and ‖G‖₂≤1. It must have rank ≥2^(b−o(b)). This includes Boolean classifiers with sufficiently small constant two-sided error if their actual decision matrices satisfy the rank limit.
* **One-sided success.** If a Boolean answer Z asserts only true nonempty buckets and succeeds with probability p, then E[ZG]≥p/2 and ‖Z‖₂=√p. Thus p≤4√(R Ψ). Even p=2^−o(b) requires R≥2^(b−o(b)). With false assertions of mass δ and true assertions of mass p, the left side is at least (p−δ)/2 and the norm is √(p+δ). The same exponent follows for δ≤(1−ε)p with fixed ε>0. A cheap recognizer followed by unrestricted verification is covered only if the final flag satisfies the model or the preverification precision already suffices.
* **Counts.** A sufficiently accurate constant root mean square estimate for F must likewise have rank ≥2^(b−o(b)), since E[FG]=Var F is bounded below. Multiplicities of hidden wires would change the statistic. This is a bound on the actual visible count or the decision above.

## A matching count estimate in rank

In the original split a,c retain only 0<|k|_M≤K in the expansion of G and add λ. For fixed k the entire character sum over T is one function of a multiplied by χ(kc). The rank is ≤2K+1. Distinct Fourier positions give squared error ≤n Σ_{|k|_M>K}|f_k|²≤n/(2K). Taking K of order n/ε², or all frequencies if smaller, gives error ≤ε in root mean square. Thus 2^(b+o(b)) rank is sufficient for fixed accuracy of counts. Rounding an accurate estimate to an integer controls the probability of a wrong decision by Markov, with no claim that the rounded matrix has the same rank.

This upper comparison requires knowledge of T. A [charged construction](COSTS.md) gives the actual time and storage. It is not an efficient implementation of the acquisition scheme. The scalar lower bound is on complex separation rank. An exact modular support test can have low rank in its own ring and high complex rank after its nonzero test. An unrestricted tensor contractor or a short program computing a high-rank matrix implicitly is outside the resulting cost lower bound.
