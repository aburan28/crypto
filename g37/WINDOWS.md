# Short recurrences of the already summed powers

This test works with **one scalar per exponent** after arbitrary cancellation over the entire grid, for the actual fixed words and weights. It requires no correct prefix groups, adjustable word weights, revealing intermediate tensor or linear dependence on an auxiliary pole. A reconstruction may depend on all inputs including the chosen center. What it must supply is a constant-coefficient linear recurrence valid on an initial segment. We bound its order without requiring a whole period of values. The application to the Fermat target and the limitation to this model are in [the section calculation](SECTIONS.md).

## Finite bound

Let K be a field of characteristic p. Let A consist of m distinct elements of K with nonzero weights c_x. Form

    R(X)=Σ_{x∈A} c_x/(X−x),       s_j(q)=Σ_x c_x/(q−x)^j,     j≥1.

Use any centers q outside A. Fix 1≤h≤m with m+h−2<p. The number of distinct centers where the first 2h−1 positive powers s₁,…,s_{2h−1} have a recurrence of order ≤d<h is at most

    (2h−1)(m−h)/(h−d)².                                    (1)

An order-d recurrence predicts every term after the initial d by a fixed combination of the preceding d. Order zero means all zero. Its coefficients can differ arbitrarily between centers. Equation (1) holds even if the recurrence is found after seeing all the answers. For d≤h/2 it gives O(m/h) exceptional centers. For instance h near √m costs just O(√m) tested terms in the statement, even if the actual algorithm never lists them. A constant-transition linear representation producing this prefix also needs at least the recurrence order in dimension by Cayley–Hamilton.

## A nonvanishing issue in small characteristic

Write R(T)=F(T)/G(T) in lowest terms with G=∏(T−x) of degree m and deg F<m. Nonzero c_x ensure coprimeness. Let a_j(X)=[z^j]R(X+z)=(−1)^j s_{j+1}(X). Set

    H_h(X) = det [ a_{i+j}(X) ]_{0≤i,j<h}.

A rank statement for the full m by m matrix would not show H_h≠0 for a smaller h. Here is a direct rational Padé argument. Suppose the determinant is identically zero. A nonzero null vector over K(X), used in reverse order as coefficients in T−X, gives B(X,T) of T-degree ≤h−1 such that

    B R(T) − A₀ = O((T−X)^(2h−1)),          deg_T A₀ ≤ h−2.

Indeed the h coefficients at orders h−1,…,2h−2 are precisely the null equations. A₀ consists of the lower coefficients and is zero by convention for h=1. Differentiate with respect to X **holding T fixed**. The order drops by at most one. Eliminate R between the two equations. The polynomial B·∂_X A₀−A₀·∂_X B has T-degree ≤2h−3 and a zero of order ≥2h−2, hence vanishes identically.

Consequently A₀/B belongs to K(X^p)(T). For example expand a rational function in the basis 1,X,…,X^(p−1) over K(T,X^p) and differentiate. In a reduced monic-denominator representation P/Q over this constant field the degrees are still bounded by h−2 and h−1, respectively, since extending the coefficient field cannot change reduced degrees. The zero rational function is allowed. Also Q(X) at T=X is nonzero by the same basis property, since h≤p. Dividing out B in the approximation loses at most h−1 orders. Setting T=X now gives R(X)=P(X)/Q(X), where coefficients of P,Q may depend on X^p.

But F(T)Q(T)−G(T)P(T) has T-degree at most m+h−2<p and vanishes at T=X. Its coefficients are in K(X^p), so it is the zero polynomial. Coprimeness forces G to divide Q, contradicting deg Q≤h−1<m. This proves nonvanishing. Merely using characteristic-zero derivative arguments would miss the dependence on X^p. The test with A=F_p and all weights one gives H₂ identically zero outside the degree premise.

## Counting the bad centers with multiplicity

Vandermonde expansion, or Cauchy–Binet applied to the powers of (X−x)⁻¹, gives

    H_h(X) = Σ_{|I|=h} (∏_{x∈I} c_x) (∏_{x<y in I}(x−y)²)
                           / ∏_{x∈I}(X−x)^(2h−1).

An arbitrary ordering suffices. The signs in the Taylor matrix cancel in the determinant. Multiplying by G^(2h−1) gives a **nonzero** polynomial of degree ≤(2h−1)(m−h).

At a bad center q there is a proper rational approximation U(T) regular at q, with denominator degree ≤d and numerator degree <d, matching R to order 2h−1. This follows by multiplying the recurrence generating series by its connection polynomial with constant term one, changing the signs for Taylor coefficients and substituting z=T−q. For d=0 take zero.

The Hankel matrix of Taylor coefficients of U at a variable X has rank ≤d over K(X), by the translated denominator recurrence. For the error R−U, entry (i,j) vanishes at q to order ≥2h−1−i−j. This follows by Taylor expansion of an order-(2h−1) zero, including when binomial coefficients vanish modulo p. Expand the determinant into complementary minors of the approximation and error. A nonzero term uses an error minor of size z≥h−d. Its vanishing order is at least

    z(2h−1) − 2 Σ_{i=h−z}^{h−1} i = z².

The minimal order uses the largest row and column indices. The denominator is a unit at q. Thus every bad center consumes at least (h−d)² of the polynomial degree. This proves (1). The [independent finite check](hankel37.py) constructs the polynomial by subsets and checks local multiplicities against direct recurrence solving. Determinant singularity at one center alone need not give a short forward recurrence.

## Applying it to the actual validation batch

Here m in the lemma denotes support size, distinct from the arity in [the construction](COSTS.md). Take the [G36 reciprocal](../g36/HASSE.md) at a common rational abscissa q with nonsquare curve value. At residual u and a shared mask, group the admitted words by x=x(u−s(I)), omitting infinity. Use either the count or the sum of address elements at that x. Delete zero weights. Then the positive-power traces are exactly s_j(q). This grouping is for the proof. No table is supplied to an algorithm. The admissible set of q has size p−(r−1)/2=Θ(p), and m≤(r−1)/2.

Here is a simultaneous lower bound on m. Write b=ceil(log₂ r), μ=N^ℓ/r between b⁶ and 2b⁶ and R(v) for the unmasked word count. With high probability

    Σ_v R(v)² ≤ r b¹⁴

by [the two-input second moment](../g35/ISOLATION.md) and Markov. Every shared mask keeps Θ(r) words by the size and mask concentration in [the ledger](COSTS.md). This holds for every mask before selecting requests. For fixed u, grouping unmasked words by x merges at most two residues, so the sum of squared bucket sizes is at most 2r b¹⁴, also valid for masked words and including infinity separately. Buckets larger than b¹⁸ together contain at most 2r/b⁴ words. The infinity bucket costs at most another b¹⁸ words if small. Thus the remaining nonempty buckets number Ω(r/b¹⁸), uniformly in every u.

To make this argument work for **the address sum alone**, split its bit string nearly equally into the two coefficients in K=F_{p²}. Both are less than r^(1/2+o(1)). Multiplying that bound by b¹⁸ is still below p. In these small buckets neither coefficient can wrap. At most one raw word has both components zero. Consequently both versions have m≥Ω(r/b¹⁸). This is a choice of chunk boundary within the original additive address convention. The count argument alone needs no address condition.

For any fixed 0<δ<1 take h=floor(r^δ) and d=floor(h/2). The degree premise holds eventually. Each pair of a mask and a position has O(p/h) bad centers. There are only M K₀=N poly(b)=r^o(1) such pairs in the shared-bank trial. Thus with probability 1−o(1) over **one** independent uniform admissible q, every pair needs order >d in both versions. More strongly, after inspecting the whole batch at most O(M K₀ p/h) admissible choices can favor even one pair. Requiring short recurrences on k distinct positions with freely chosen layers reduces that upper bound to O(M K₀ p/(kh)) by counting incidences. The [G33 support theorem](../g33/SUPPORT.md) allows k=floor(N/b⁹⁶) if a procedure must provide this service on the active endpoints of one verified projection under the same occurrence rules. No inference of necessity for other procedures is intended. For simultaneous scales use dyadic h and sum the resulting geometric tail.

The argument allows arbitrary overlap of validation positions, residual-specific recurrence choices and postselection of which positions to retain. It cannot rule out a deliberately chosen exceptional q or a scheme engineered to get just s_{p−1} right while giving incorrect early values. In particular the initial segment is an obligation of a **model**, even though the sum in that model is the actual trace with every cancellation included.
