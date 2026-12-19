# The second Cassels–Tate pairing on products of inert primes

**Proposed distribution theorem for independent review.** This is a
paper argument. The [Lean checks](Polar.lean) and [matrix tests](controls.c)
cover the identities listed in §7. No priority claim is intended.
[pcc:unverified]

Let E/Q have full S₃ action on V=E[2]. Fix finite Σ containing infinity,
2 and the bad primes. Let D consist of positive squarefree products
of primes outside Σ acting by three-cycles on V, including 1. Use
square-class multiplication in D and order its elements by size.

Condition on the local twist classes at Σ, the 2-Selmer space W and
its first Cassels–Tate pairing P, with positive relative density.
Put R=rad P. **The proposed law is uniform on all alternating forms
on R for the second pairing.** In particular, for the conductor-389
example in [the first pairing calculation](../inert-products/README.md),
the lower relative density of rank zero would be at least 3/4 and the
upper limiting mean rank at most 1/2. For arbitrary E as above the
proposed upper relative density of rank at least k is at most

    min(1, 16 · 2^(−k(k−1))).

All densities here are within D. These statements give no bound on an
individual exceptional rank. The argument requires products ordered by
size and makes no second-pairing assertion for single primes.

## 1. Labels and the second pairing

Use the [first-label argument, §§1–4](../inert-products/README.md)
as an arithmetic input, including the
[Morgan comparison formula, Proposition 3.3](https://doi.org/10.1112/plms.70066).
Specifically there is an additive finite binary label F on D. Its prime
values are Frobenius class functions unramified outside Σ. It determines
the conditioning data, and each occurring label, including zero, occurs
at a positive density of inert primes. Within D the labels are uniform
in the limit, also after removing finitely many primes. We work in one
label fiber. Twisting further by a zero-label product preserves this
fiber and the extra character vanishes locally at Σ.

By [Morgan–Smith, Example on p. 5, Definition 3.2 and Proposition 3.5](https://arxiv.org/pdf/2103.08530#page=5),
R is the image of Sel₄ in W. For a,b in R choose a lift α in Sel₄
of a. Define Q(a,b) by the pairing of α with b for

    0 → V → Eᵈ[8] → Eᵈ[4] → 0

with Kummer local conditions and the Weil identification. This is
the classical pairing of their Sha images. Changing α by the inclusion
of a 2-Selmer element pairs trivially with b by definition of R.
The resulting binary form is bilinear and alternating since the image of
a is twice that of α. The rational Kummer image is contained in rad Q,
since rational points admit lifts at every level. No assumption on
finiteness of Sha is needed.

## 2. Two extra twists

Choose any base d in the fiber. Throughout §§2–5 the untwisted
action on higher torsion means that of Eᵈ. Let u,v be quadratic
characters of disjoint zero-label products, with u nontrivial and
fixed. Their supports mean their sets of prime factors. The base d
may share primes with either. Fix cocycles a,b representing elements
of R. We compute the binary sum of Q(a,b) for twists by 0,u,v,u+v.

Write juxtaposition for cup, using the binary Weil pairing ⟨ , ⟩
between V factors. Write · for pointwise multiplication of scalar
and vector one-cochains. Choose Sel₄ cocycles lifting a at 0,u,v,
with reductions equal to a on cochains by lifting correcting
coboundaries. Denote them by α, α+2A, α+2C using coordinates modulo
four. Similarly take lifts of b at 0,u differing by 2B. Then

    dA=u a,    dC=v a,    dB=u b,    A′=A+u·a,    dA′=a u.

Here d on cochains denotes the differential. At the fourth corner
α+2A+2C works. The mod-four cocycle equation is affine in the two
bits because the differences are even. At Σ all local conditions
are unchanged and additive. At every inert prime H⁰ and H¹ vanish
on V, hence on the higher torsion by exactness. This follows for V
from the unramified cubic norm description. At other places use
good unramified conditions. The same reasoning shows that A,B,C
are locally mod-two Kummer at Σ by the inclusion in mod-four
Kummer and local exactness.

Lift this affine expression to 8-torsion cochains by lifting the
constant and the even increments separately with zero-preserving
sections. Denote by Δ the mixed difference (both minus each single
plus the base). The lifts have Δ zero. Their twisted differentials
are V-valued with mixed difference

    D = u C + v A + (u·v) a.

Indeed expand the action factor (1−2u)(1−2v) modulo eight and
identify multiples of four with V. This is mixed in Lean.

### A global primitive with just one varying character

Choose a binary one-cochain η satisfying

    dη = A′ b + a B.

The right side is closed by the displayed differentials. Its class
is locally trivial at Σ by Kummer isotropy. At inert places write
a=dx, b=dy locally and A=u x+dX, B=u y+dY, with x,y,X,Y zero-cochains
in V. The first two points exist by H¹ vanishing and the other two
by the same vanishing after subtracting the indicated primitives.
Then A′=x u+dX and x B+X b is a local primitive. Elsewhere the
right side is unramified, hence trivial by residue cohomological
dimension one. Global Brauer injectivity gives η. We may arrange
η unramified outside Σ and the support of u. Indeed a,b are
unramified outside Σ, and A,B are unramified even at inert primes
of the base away from u by their local expressions. Kill any extra
odd inertia of η with the character of the product of those primes.
The cochain law then makes η factor through the unramified quotient
locally there.

A global primitive of D b is

    ε = (u·C) b + C B + v η.

To check this, d(u·C)=u C+C u+(u·v) a+v (u·a). In dε the terms
C u b and v a B each occur twice, leaving D b. In taking the
mixed difference in Morgan–Smith Definition 3.2 we may replace the
difference of their four global primitives by ε. The discrepancy
is a global Brauer cocycle and its invariants sum to zero.

## 3. Local terms

At Σ take affine local Kummer lifts into 8-torsion, correcting
representatives as needed. The mixed local lift difference is zero.
Only C B remains in ε and it has zero invariant by isotropy.
Outside Σ and all inert primes all terms can be taken unramified.
Indeed unramified Selmer cocycles there have unramified cochain
lifts and unramified Kummer lifts. The combined local two-cocycle
has zero invariant.

At an inert place also write C=v x+dZ. The mod-four cocycles are
coboundaries of unique points. The point for α reduces to x and
the increments in these points are 2X,2Z, as is seen by expanding
the twisted coboundary. Lift the affine points to level eight
with even increments and use their twisted coboundaries for the
local lifts. Their mixed difference is

    J=(u·v) x + u Z + v X.

The resulting local class is represented by J b+ε. Substitution gives

    J b + ε = v (η+x B+X b) + d(Z B).

For example u·C+J=Z u+v X. The expression
θ=η+x B+X b is a local character by §2. Thus the local contribution
is the invariant of v θ. This is zero where both are unramified.
At a prime p in u it is a fixed bit times the unramified value of v
on Frobenius, a quadratic residue character of the varying product.
At q dividing v it is θ(Frob_q), since θ is unramified there and
v has odd valuation. These evaluations use the usual unramified
quadratic Hilbert symbol formula.

## 4. A class function and its inertia difference

For g acting by T on V put w* = ⟨w,−⟩. Use the following representation
on F₂ ⊕ V ⊕ V ⊕ F₂, with each cochain evaluated at g.

    [ 1    a* T    (A′)* T    η ]
    [ 0      T        u T     B ]
    [ 0      0          T     b ]
    [ 0      0          0     1 ]

Block multiplication is exactly the cochain laws of §2. For T a
three-cycle, take a vector with last coordinate one whose middle
coordinates remain fixed. Those middle coordinates are unique since
T−1 is invertible. The change in its first coordinate is invariant
under conjugation in this representation, since the top basis vector
and the last-coordinate functional are fixed.

This displacement equals θ(g) at the unramified Frobenius elements
in §3. Indeed define x,y,X at g by

    (T−1)x=a,   (T−1)y=b,   (T−1)X=A′+u x.

These are the local points above at Frobenius. The row (1,x*,X*,0)
annihilates the first three block columns of the matrix minus the
identity, and its value on the last is η+⟨x,B⟩+⟨X,b⟩. Applying it to
the displacement gives the formula.

Choose p in u and τ in inertia there with u(τ)=1. On τ, T=1,
a=b=0, A′=xₚ, B=yₚ by the local formulas. For any three-cycle g
the displacement difference at τg and g is

    η(τ) + ⟨xₚ,y⟩ + ⟨x,yₚ+y⟩.

Indeed the lower middle fixed coordinate remains y and the upper
middle coordinate changes by (T−1)⁻¹(yₚ+y). Its contribution through
a* T is ⟨x,yₚ+y⟩. This includes the quadratic term ⟨x,y⟩.

Take any nonzero binary combination of entries above the diagonal
in a basis of R, using common representatives of the basis. Use
the same finite quotient for all entries and all labels. The basis
values xᵢ can vary independently through V with T fixed. Restriction
to the kernel of the V-action preserves linear independence by
H¹(S₃,V)=0, by averaging over the normal subgroup of order three.
The joint image of the restricted homomorphisms is an S₃-submodule
of a direct sum of copies of the simple module V. A proper image
would be killed by a nonzero equivariant map to V by semisimplicity
of this direct sum. Since End_{S₃} V=F₂ that contradicts independence.
Left translation by kernel elements and inversion of T−1 now give
the assertion.

Consequently the combined inertia difference is nonconstant. Vary
the two variables of any selected pair by vectors pairing to one.
The four-corner sum is one, since constants, linear terms and all
other pairs cancel. The residue corrections from primes in u add
only a constant to the difference under τ, being characters in g.
Any first-label character has zero difference since unramified at p.

In particular the combined prime sign from §3, even multiplied by
any character of F, is not identically +1 on inert primes. Here we
use Chebotarev on the finite compositum including the quadratic
corrections (use signed prime discriminants for the residue symbols).
All functions are constant on conjugacy classes. One need not
assume that the full triangular group occurs as a Galois image.

## 5. Natural ordering and cancellation

Write h(d) for the sign of the chosen nonzero combination of second
pairing entries in the fixed fiber. For fixed base and u, §§2–4 show

    h(d) h(du) h(dv) h(duv) = product of fixed prime signs over v.

The prime signs depend on d and u, which are held fixed. Choose
a representative d₀ of the fiber. Take a fixed finite set P of
inert primes of zero label avoiding d₀. Write every product uniquely
as rn with r a subproduct of P and n avoiding P. Restrict n to the
fixed fiber. For distinct subproducts r,t put d=r d₀, u=rt and
v=n d₀ in square classes. These directions have disjoint supports
and label zero. Therefore h(rn)h(tn) is a constant times a
multiplicative sign on n. It has mean zero on this fiber. Indeed,
expand its label indicator by finite characters. Every resulting
squarefree-supported frobenian multiplicative function has prime
mean strictly below 1/3 by §4, whereas the unweighted count has
exponent 1/3. Apply [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=12)
as in the first-label count. The same cancellation holds on each
fixed interval of n/X by subtraction.

Set M=Σᵣ 1/r=∏_{p in P}(1+1/p). The n count to X is asymptotic
to 1/M times the whole fiber count, by the squarefree Euler factors.
For n/X=s the active subproducts have r≤1/s. Split (0,1] at all
the finitely many thresholds 1/r. On each interval the active sum
of signs has limiting second moment equal to its number N(s) of
terms by the pairwise cancellation. The count on the interval
is asymptotic to its length times the n count, by regular variation.
Cauchy–Schwarz bounds the absolute limiting upper mean over the
whole fiber by

    (1/M) ∫₀¹ √N(s) ds ≤ (1/M) ∫₀¹ √(M/s) ds = 2/√M.

The zero-label primes have positive prime density, so M is unbounded
by partial summation. Only now enlarge P. No uniform estimates for
varying governing fields are required. Fourier inversion gives the
asserted law in each label fiber and hence under the stated conditioning.

## 6. Consequences for rank

For full S₃ the first pairing is uniform among alternating forms
given the local profile. In the [first-pairing translation argument](../radical-tail/README.md)
the simultaneous evaluations on a basis of W are unrestricted by
the same simple-module argument of §4. Thus the translations include
each elementary alternating matrix and preserve the profile.
Uniformity on products follows from the first-label distribution.
For a uniform binary alternating form on dimension n, a fixed
k-space lies in the radical with probability 2^(−kn+k(k+1)/2).
There are at most 4·2^(k(n−k)) such spaces for k≤n by the Gaussian
binomial estimate. For k>n the event is empty. Apply the resulting
bound 4·2^(−k(k−1)/2) first to P and then, conditional on P, to Q.
A rank of at least k requires both events. This gives the stated tail.

For conductor 389, W has dimension two throughout D by the earlier
calculation. Half the first forms are nonsingular. Of the remaining
half, half the second forms are nonsingular. Either event forces rank
zero. The other quarter has rank at most two. We do not identify
the ranks within that quarter.

## 7. What was checked

[Polar.lean](Polar.lean), namespace EllipticRank.Polar, checks mixed,
swapCup, primitive, localTerm and localPrimitive on scalar coordinates
after transport, displacement and jump on scalar contributions,
rectangle and notConstant for the mixed variation, thresholds for a
squared interval inequality and fractions for the two-dimensional case.
[controls.c](controls.c) checks both three-cycles and every choice of
the free blocks in §4, plus all indicated inertia matrices. The controls
remove the u x correction and the quadratic term separately. The
[transcript](verification.log) contains the results.

The Galois realization, global and local Selmer arguments, distribution
theorem and rank bounds are outside Lean. Review should check the
mixed primitive, the cup order in the local corrections and the order
of limits in §5. The first-label theorem is an external dependency
of this proof. No numerical test here establishes a density.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
