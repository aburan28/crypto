# Which primes and which opposite lists?

Use [G32's supplied curves](../g32/COSTS.md), nonsingular ordinary short Weierstrass over F_p with p>3 and known full prime group order r comparable to p, r≠p. Supply a nonidentity generator. The positive evaluation algorithms and the direct product rank estimate use this original scope. The [arbitrary-function bound](RANK.md) has an extra arithmetic parameter, d=ord_r(p). Here are explicit unbounded families and a distribution check.

## The order condition holds on almost all consecutive pairs

Take consecutive primes r<p with p−r≤√p and the lexicographically first nonsingular coefficients with trace p+1−r. As in G32 these traces are in the Hasse interval and prime to p for large p, so the ordinary case of [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) gives curves. The specification takes the curve as input. Finding the coefficient pair is outside the processing cost.

On all but a vanishing fraction of prime indices through X we have both p−r≤√p and

    d ≥ √r / (ceil(log₂ r))⁴.

To see this, omit r≤√X and the final pair straddling X. Write t=log₂ X. Gaps exceeding t² occur at most X/t² times. For the other pairs, if d is smaller than the displayed threshold it is at most D=ceil(16√X/t⁴), since log₂ r≥t/2. For g=p−r≥2 we have r dividing g^d−1. Consequently every such exceptional r divides the nonzero integer

    ∏_{2≤g≤t²} ∏_{j=1}^D (g^j−1).

Its bit length is O(t² D² log t)=o(X). Each r here has at least t/2 bits on the log scale, giving o(X/t) exceptions. The standard prime number theorem, see [MIT 18.785, Lecture 16](https://math.mit.edu/classes/18.785/2025/lectures.html), gives Θ(X/t) prime indices. This argument counts exceptional primes only. No large-order or primitive-root conjecture is needed.

## An optional even-order subfamily

To obtain the four-dilate bound without the shifted-subgroup theorem one can instead take close primes both 3 modulo 4, allowing either orientation for the field prime p. There are arbitrarily large dyadic intervals [X,2X) containing at least X/(log₂ X)² primes in this class. Otherwise reciprocal primes in the class would have a convergent sum. For completeness, for real s>1 the logarithm of the Euler product of the mod-four character is the difference of the two odd residue-class prime sums of p^(−s), up to bounded higher powers. Its alternating Dirichlet series lies between 2/3 and 1. The corresponding sum over all primes diverges as s decreases to one by the zeta pole. Hence both odd classes diverge.

Take neighboring primes in this class within those intervals. All but O(X/t⁴) of the neighboring gaps are ≤t⁴, t=log₂ X. Discard any pair with order below √r/(ceil(log₂ r))⁶ in either orientation. The same product argument now uses 2≤g≤t⁴, both signs (±g)^j−1 and D=ceil(2√X/t⁶). Use the absolute values of the factors. The number of exceptional primes is O(t⁴ D² log t / t)=o(X/t²). Each affects at most two pairs. By quadratic reciprocity one orientation makes p a nonsquare modulo r. Then d is even. For a definite family take the first qualifying pair in each such dyadic interval where one exists and that orientation. The small gap again gives an ordinary trace, including when r>p since both primes are odd and the trace cannot vanish. This is an optional change of family. Both the elementary nine-dilate bound and the general four-dilate bound using shifted-subgroup energy retain the original orientation.

## Opposite partial sums in the actual construction

Put b=ceil(log₂ r), choose h=1 or 2 and ℓ=h(m−1) with m growing and ℓ log b=o(b). Use [G32's filters](../g32/DESIGN.md) and w=ceil(P(rb⁶)^(1/ℓ)/r), N=rw/P. An independent nonconstant affine permutation of F_P at each slot retains images below w of the original code 2x plus ordinate parity, or 2p for infinity. The prime P>max(2p,r) is comparable to r. We have b⁶≤N^ℓ/r≤2b⁶ eventually. A pool has mean size N, variance ≤N and all sizes lie in N(1±1/ℓ) except with probability ≤ℓ³/N.

Take j=ceil(ℓ/2) slots for the opposite shifts B. Write W=N^j. Then √r≤W≤r^(1/2+o(1)) and the number of words is between constant multiples of W on the size event. Distinct words agreeing in j−a positions and having equal sums have a nontrivial linear constraint on j+a group entries. There are at most binom(j,a) r^(j+a−1) such ordered pairs before filtering. In each differing position the two-input retention bound is (w/P)². Thus the expected number of ordered distinct collisions is at most

    (W²/r) (1+1/N)^j = o(W).

Markov and the size estimate show that B has Θ(W) distinct sums with high probability. This proof works before any conditioning on occupied words, for the given code, without assuming independence inside one interval. The other half A has at most eN^floor(ℓ/2) words and is nonempty and proper on the same event. Thus a detector for A has to be nonconstant. In h=2 or any even split, W=Θ(√r b³). Opposite words can be retained with multiplicities. Selecting one column per distinct shift only decreases rank.

For an odd split, choosing the larger half as the opposite side keeps the lower bound applicable, while the larger enumeration cost gains up to a factor √N. These probability bounds concern lists. Restricting the **row** inputs of a translation kernel to a small realized batch of residuals is a different operation.
