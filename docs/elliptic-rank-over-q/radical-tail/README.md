# A quadratic exponent for the upper tail of rank in prime twists

**For independent review.** This is a paper argument. The Lean file
checks the identities listed below. The arithmetic, counting argument
and density conclusions are unverified in Lean. No priority is claimed.

Fix E/Q with no rational point of order two. Fix a finite Σ containing
infinity, 2 and all bad primes. Use the positive primes p outside Σ
inert in the cubic root field and square everywhere locally at Σ.
Let D(r) be the upper relative density of primes in this set for which
rank Eᵖ(Q) ≥ r, for integers r ≥ 0. Write G for the image on E[2].

**Proposed bounds**

    D(r) ≤ 8 · 2^(−floor(r²/4))      for either G = C₃ or G = S₃
    D(r) ≤ 4 · 2^(−r(r−1)/2)         for G = S₃.

One can always take the minimum with 1 and with the
[first-moment bound](../mean-radical/README.md) for r ≥ 1. At r = 10
these two new bounds are 2⁻²² and 2⁻⁴³ respectively. The constants
do not depend on the dimension of Sel₂. The prime set and the onset
of any limiting behavior can depend on E. The original curve need
not be typical. Even a very small positive upper density cannot
exclude a single exceptional curve.

## 1. From prime twists to translates of matrix spaces

Use exactly the [comparison and finite quotient of the first moment](../mean-radical/README.md),
including its local hypotheses, removal of extra cochain ramification,
and [Morgan's Proposition 3.3](https://api.repository.cam.ac.uk/server/api/core/bitstreams/cd15c83e-4515-41c7-b6bc-daf3c3b6f2c3/content#page=13).
We recall the steps needed to strengthen the conclusion. Set V = E[2],
W = Sel₂(E/Q), n = dim₂ W. Let H be the kernel of the action on V in
the common finite quotient Γ. Restriction embeds W in Hom(H,V) as
equivariant homomorphisms. Indeed a normal subgroup of order three
in G has zero invariants on V and zero first cohomology by averaging,
so inflation-restriction gives H¹(G,V) = 0. For h in H write Lₕ(x) = x(h)
using this embedding.

On the eligible elements σ of Γ the Cassels–Tate pairing Pσ on W changes
under left multiplication by h² by the binary alternating form

    Qₕ(x,y) = B(Lₕ(x), Lₕ(y)),

where B is the Weil pairing in additive notation. In fact h² kills
the cocycle evaluations, fixes V and acts trivially on the elementary
abelian congruence field. The cochain identity gives precisely the
displayed increment simultaneously for all entries. The legal set is
the union of conjugacy classes acting by three-cycles and satisfying
the congruences. It is nonempty since a three-cycle acts trivially on
the intersection with the congruence field. By Chebotarev use the
uniform measure on its **elements**. The distribution of Pσ is invariant
under translation by each Qₕ. Thus it is a mixture of uniforms on
cosets of their binary span. The rational rank is bounded by the
radical dimension by Kummer and the absence of rational two-torsion.
Only this last inclusion is needed for the upper density statement.

Identify V with F₄ so a three-cycle acts by T = multiplication by ω,
with ω²+ω+1 = 0. Take U to be the F₄-span of W inside Hom(H,V).
Every F₄-linear functional on U is evaluation at an element h. Indeed
the evaluations are closed under addition since the maps on H are
homomorphisms. They are closed under multiplication by ω by conjugating
h by a lift of the three-cycle, first on W then by linear extension
on U. Their common kernel is zero, so they span the dual.

Now B(v,w) = Tr(v²w) with trace to F₂, since this is the unique
nonzero alternating form on the binary plane. Consequently the Qₕ
span the restrictions of the traces of **all Hermitian forms** on U.
In coordinates the matrices for individual functionals are conjugate
outer products. Single-coordinate functionals give every diagonal
bit. Two-coordinate functionals with coefficients 1 and λ give an
arbitrary off-diagonal entry λ after subtracting diagonal terms.

Let A = W ∩ TW, an F₄-space of dimension a. It is stable under T by
T² = 1+T. Extend an F₄-basis of A by a binary basis of a complement
of A in W. The resulting list is an F₄-basis of U. Indeed a relation
modulo A would have the form x+Ty in A with x,y in that complement.
Then Ty is in W, forcing y in A, hence x = y = 0. Thus in these
coordinates W is F₄ᵃ ⊕ F₂ᵇ.

On A the translation space consists of traces of Hermitian forms,
of binary dimension a². Taking trace is injective here because the
second argument can also be multiplied by every scalar and the trace
pairing is nondegenerate. Between A and each binary coordinate we get
every binary linear functional by that same trace pairing. Between
distinct binary coordinates an arbitrary bit occurs by surjectivity
of trace. The entries of the Hermitian matrix used for these different
blocks are disjoint. Therefore within each coset the block on A is
a **fixed arbitrary alternating offset plus a uniform Hermitian trace**,
and the remaining alternating borders are independent and uniform.

When G = S₃ a transposition R satisfies RT = T²R. If x and Tx are
both equivariant, conjugating the argument by a lift of R gives
TRx = T²Rx, forcing x = 0. Thus a = 0. Here every alternating form
is equally likely. For each r-space the probability that it lies in
the radical is 2^(binom(n−r,2)−binom(n,2)). There are at most
4 · 2^(r(n−r)) such spaces for r ≤ n by the ordered basis count.
Multiplication gives the second bound. For r > n the probability is zero.

## 2. An arbitrary offset on the four-element-field block

Let P be the random alternating form on A. Introduce

    D(x,y) = P(x,y) + P(Tx,y) + P(x,Ty).

Hermitian traces are T-invariant, so their contribution to D vanishes
by T² = 1+T. Thus D is fixed throughout the coset. It is alternating,
and D(Tx,y) = D(x,Ty). Its radical K is an F₄-space. Put d = codim₄ K.
For the **exact** radical R of P we have

    C = R ∩ K = {x in R | Tx in R},       D(R,R) = 0.

The equality follows by substituting x in R into D. It makes C an
F₄-space. Let c = dim₄ C and t = dim₂(R/C). The image of R in A/K
is isotropic for a nondegenerate binary alternating form of dimension
2d, hence t ≤ d. Also t is even, say 2j, since the rank of P is even.
The F₄-span of R has dimension c+t by the basis argument in §1.

For fixed c,t the following count bounds the probability of such a
radical. Every stage counts all possible choices even if some are
incompatible with P.

1. Choose C inside K in at most 2 · 2^(2c(a−d−c)) ways. We use the
   Gaussian binomial upper bound from dividing ordered independent
   tuples by the number of ordered bases. The products of (1−4⁻ⁱ)
   and (1−2⁻ⁱ), starting at i=1, are respectively at least 1/2 and
   1/4 by the sum bound on the losses, separating the first binary
   factor.
2. In A/C choose a binary t-space with independent projections to A/K,
   isotropic for D. After i vectors, orthogonality to their independent
   projections costs i independent binary equations by nondegeneracy
   on A/K. Dividing by the binary ordered basis count gives at most
   4 · 2^(t(2a−2c−t)−t(t−1)/2) choices. For t=0 use one choice.
3. For a fixed candidate R with the stated span dimension, annihilating
   R costs (c+t)(2a−c−t) independent bits if consistent. Indeed the
   difference of two solutions is the trace of a Hermitian form killing
   R against all of A. Varying the second argument by scalars shows
   the Hermitian form kills the full F₄-span, leaving (a−c−t)² free
   bits from a². Inconsistency gives probability zero.

Combining gives at most 8 · 2^(−c²−2cd−t(t−1)/2), with coefficient 2
for t=0. With m = c+j the cost satisfies

    c² + 2cd + j(2j−1) ≥ m² + j(m−1),

using d ≥ 2j. For m ≥ 3 sum over j to bound the probability of nullity
exactly 2m by

    (2 + 8/(2^(m−1)−1)) · 2^(−m²) ≤ 5 · 2^(−m²).

For m=2 the costs for j=0,1,2 are at least 4,6,6 respectively,
giving at most 6 · 2⁻⁴. Summing these bounds for nullities at least
2m gives at most 8 · 2^(−m²) for m ≥ 2, since the successive powers
decrease by at least a factor 32. For m ≤ 1 the bound is trivial.
Odd thresholds round up to the next even nullity. This establishes
the first bound on A, including the zero-dimensional case.

For zero offset the event of full nullity 2a has probability exactly
2^(−a²), since it requires the zero Hermitian matrix. Thus no larger
quadratic coefficient works uniformly over these finite models. Whether
a particular sequence of elliptic curves realizes these offsets is a
separate question.

## 3. Adding the binary coordinates

On bordering by a fresh uniform alternating row and column, nullity k
increases by one with probability 2⁻ᵏ and otherwise decreases by one.
Indeed the new functional either vanishes on the radical or cuts out
a hyperplane there. In the first case it is represented by pairing with
an old vector, and subtracting that vector from the new basis vector
splits off a zero direction. In the second case no radical vector has
nonzero new coordinate.

Write F(r) for the old upper tail and F′ for the new one. When r has
the parity of the new dimension,

    F′(r) ≤ F(r+1) + 2^(−r+1) F(r−1).

For r ≥ 3 and f(r) = floor(r²/4), both f(r+1) and r−1+f(r−1) are
at least f(r)+1 by the two parity cases. Hence the envelope
8 · 2^(−f(r)) propagates. Smaller thresholds are trivial, and opposite
parity rounds up. Induction gives the bound on W for each coset and
therefore for every mixture.

## Audit boundary

[Lean](Tail.lean) namespace EllipticRank.Tail contains the following
conditional steps.

| Declarations | Scope |
| --- | --- |
| twice, fixedOffset, hermitian, balanced, coreIff, isotropic | Defect algebra, assuming the specified form and operator identities |
| countExponent, kernelCost | Simplification and lower estimate of the cost from the three counts |
| evenStep, oddStep, border | Exponent comparisons and the integer version of the two-term inequality |
| reflection, binaryCost | The transposition obstruction and the binary exponent identity |

The arithmetic comparison, Hermitian span, counting, border law and
application to rank are paper steps. For background on unshifted
random matrix models see [Fulman and Goldstein](https://arxiv.org/abs/1211.0504).
The offset count above does not assume those distributions apply
unchanged.

[controls.c](controls.c) enumerates every alternating matrix through
binary dimension six for every split into the two blocks. It groups
offsets by D, checks their counts, the costs and the exact border
recursion, and tests both bounds where applicable. Requiring every
radical of the pure block to be F₄-linear misses 18,300 matrices in
these tests. The scaled maximum column in the [replay](verification.log)
is the largest tail multiplied by 2^f(r), in units of 1/1024.
The tests do not enumerate primes or verify a limiting distribution.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
