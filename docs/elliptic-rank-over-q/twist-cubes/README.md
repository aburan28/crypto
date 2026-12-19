# A proposed mean rank below one for inert products

Let E be y²+y=x³+x²−2x. Let D consist of positive squarefree products
of primes outside 2,389 inert in the cubic x³+2x²−8x+2, including 1.
Order D by size. The following is a **paper argument for review**.
The [Lean file](Cubes.lean) checks supporting identities. [pcc:unverified]

* The lower relative density of rank-zero twists in D is at least
  113/224. The upper limiting mean of rank is at most 111/112.
* More precisely, among d in D whose first pairing vanishes, every
  orbit of multiplication by 35 and 65 in square classes contains
  a rank-zero twist with Sha[2∞] isomorphic to (Z/4)².

The extra 1/224 comes from a higher pairing. No independence of primes
in that pairing is assumed. This family has density zero among all twists
and has a prior rank bound of two. This does not settle uniform rank over Q.

## 1. A common first class

Write V=E[2]. Use the [inert-product argument](../inert-products/README.md)
including its local checks and Fisher formula. The 2-Selmer space W in
H¹(Q,V) is the same plane throughout D. There is no rational two-torsion.
The sign of the first pairing is multiplicative, with prime value
the Legendre symbol of r+2, where r is the unique root of
g(T)=T⁴+4T²+12T+8 modulo that prime. A minus forces rank zero.
The plus subgroup H has full image Sel₄ → W by Cassels–Tate duality.
Primes 5,7,13,41 all have minus sign.

At two, all local Kummer spaces are the same line. Indeed V has no
local invariants by Eisenstein. The local index formula for doubling
on the one-dimensional compact 2-adic Lie group gives index two.
The localization of W is nonzero. In the cubic field with root β
the Kummer ratio of the original points at x=−2 and x=0 is 1+4/β.
With v(β)=1, v(2)=3, its difference from 1 has valuation five.
A square unit has the form (1+h)² since the residue field is binary.
If v(h)<3 the difference has even valuation and otherwise valuation
at least six. This uses the [cubic Kummer description](../same-pairing/README.md).
Thus localization of W surjects onto each of these lines.

Fix nonzero x in its kernel and a representative a identically zero
on the decomposition group at two, adjusting by a global coboundary.
For d in H lift a to a Sel₄ cocycle α on Eᵈ. Equality on reduction
can be arranged on cocycles by lifting a correcting zero-cochain.
We may impose α=0 locally at two. Indeed its local class comes from
the local mod-two Kummer line by compatibility of Kummer with
inclusion V → Eᵈ[4]. Subtract a global representative from W.
The remaining local coboundary comes from an even point of Eᵈ[4]
since its reduction is invariant. Subtract that coboundary globally.

## 2. The third difference

For fixed b representing a class of W use the Weil pairing to view
it as a dual class. Let f(d) be the binary value of the
[Morgan–Smith pairing, Definition 3.2 and Proposition 3.5](https://arxiv.org/pdf/2103.08530#page=11)
of α and b for the sequence

    0 → V → Eᵈ[8] → Eᵈ[4] → 0

with Kummer local conditions. Local exactness follows from Kummer,
and local Tate duality identifies the dual condition on V.
The left kernel is the image of Sel₈. Changing α by another lift
changes its class by the inclusion of an element of W, using Kummer
exactness locally. Every such inclusion lifts via Sel₄ → Sel₈ since
Sel₄ surjects onto W. Thus f is well-defined.

Take three arbitrary directions in H. Use bits s₁,s₂,s₃ for their
subset products and χᵢ for their binary characters. Identify the
underlying torsion groups using the twist isomorphisms. The action
of g changes by the sign ∏(1−2sᵢχᵢ(g)). Choose the four α above
at the origin and the three singletons. Interpolate

    αₛ = α₀ + Σ sᵢ(αᵢ−α₀).

Each difference is even. In the twisted cocycle equation all terms
of degree at least two vanish modulo four, so these are cocycles
everywhere. They vanish at two. At 389 and infinity the characters
are trivial and the local condition is additive. At the odd primes
in the directions H¹(Q_v,V)=0 by inertness, hence H¹ also vanishes
on successive 2-power torsion by exactness. Elsewhere the good
unramified condition is preserved.

Lift this affine expression to 8-torsion cochains Fₛ, lifting its
constant and increments separately with set sections preserving zero.
The increments remain even. Take the alternating sum Δ over eight
vertices with the top vertex positive. Then

    Δ Fₛ = 0,      Δ (dₛ Fₛ) = 0,

where dₛ is the twisted differential. Indeed the action term is
a product of three signs times an affine vector with even increments.
Its cubic coefficient is divisible by eight, coordinate by coordinate.
This is the content of quadratic in Lean. Each differential already
takes values in the common V. Untwisting an individual differential
before taking the sum would require justification.

For clarity, choose global two-cochains εₛ with coboundary
(dₛ Fₛ) cup b as in Morgan–Smith, written additively. Then Δεₛ
is a global Brauer cocycle. Its local invariants sum to zero.
It remains to check the other local term

    (Fₛ − Gₛ) cup b

where Gₛ is a local Kummer 8-cocycle lifting αₛ exactly.

* At two take zero. At 389 and infinity choose the four local lifts
  separately, correcting representatives by coboundaries, then
  interpolate affinely since the action is unchanged.
* At an odd prime in the directions αₛ is a coboundary of a unique
  4-torsion point Pₛ, by vanishing of H¹ and H⁰. Its reduction is
  independent of s by the same uniqueness on V. Interpolating the
  four points affinely gives Pₛ by the mod-four calculation. Lift
  their affine expression to 8-torsion with even increments. Take
  Gₛ to be its twisted coboundary. The same mod-eight calculation
  gives ΔGₛ=0.
* Elsewhere choose unramified Gₛ. The Fₛ are also unramified there
  since the sections lift unramified functions. The cup term after
  taking Δ is an unramified two-cocycle in μ₂ and has zero class by
  cohomological dimension one of the residue field.

Hence Δf=0. This derivation uses no identification of the tangent
sign with the higher pairing. It only uses the tangent computation
to witness failure to lift at a single vertex.

## 3. Detecting a nonzero face

Write A=Sha(Eᵈ)[2∞]. We use the [alternating pairing modulo the
divisible subgroup](https://arxiv.org/abs/math/9911267). A[2] has
dimension at most two. If A is not divisible then A=(Z/2ᵐ)² with
m≥2, as in the [group argument](../tangent-transport/README.md).
Indeed an infinite A splits off a Prüfer group by successive halves
and injectivity. The complement is locally cyclic, forcing the
whole pairing to vanish, a contradiction. In the finite nontrivial
case a maximal-order point and a partner of equal pairing order
exhaust the group, and lifting A[2] gives m≥2.

By Kummer, α lifts from Sel₈ exactly when its image in A[4] belongs
to 2A[8]. For sufficiency, lift the half by Kummer and correct the
difference by a rational point modulo eight. Thus f(d) nonzero
forces m=2 and rank zero. Conversely, for m=2 every lift of nonzero
x fails to lift further, since W maps isomorphically to A[2] and
doubling the image of α gives the nonzero image of x. Some b then
detects α. Positive rank implies A divisible and f=0 for every b.

At 1,65,91 the points (−2,0), (−29,619), (−699,5797) in the respective
[PARI twist models](models.gp) have infinite order. The orders of the
reductions at 3 and 11 have gcd two. Good odd reduction over Q_p is
injective on rational torsion here by the torsion-free formal group
over pZ_p for p odd. None of the points is fixed by negation.

### The certificate at 35

For C given by Y²=35 g(X/Z) Z⁴, we claim [C] is outside 4A.
Use the [two successive divisor pullbacks](../quartic-obstruction/README.md)
with 35 replacing 769. If [C] belonged to 4A, there would be a
locally soluble doubling tower D′ → B → C. In the same quartic field
the first pullback has only the two candidates

    a = π/ε or π,    π=t³/2+2t+5,    ε=−1/(t+1).

Indeed Nπ=35 and both 5 and 7 have degrees 1,3. The odd valuation
argument selects the degree-one prime at each. The parity correction
at two and the unit calculation are unchanged. For each candidate
the [certificate](models.gp) supplies three primitive tangent forms
L₁,L₂,L₃ on q₂−t q₃ with qⱼ the coefficient of tʲ in a z².
Use L₂ globally for the second pullback. Away from 2,5,7 the same
good-reduction argument or the square of ε locally at 389 makes the
symbol product trivial.

| a | dyadic product | product at 5 | product at 7 |
|---|---:|---:|---:|
| π/ε | −1 | +1 | +1 |
| π | +1 | +1 | −1 |

At two we check all 16 candidates per row modulo eight as before.
At q=5,7 take primitive coordinates modulo q normalized at their
first nonzero entry. Exclude a z=0 modulo q. Indeed if
a z vanished, z would be supported only at the linear root and
a z² would have valuation one there and at least two in the cubic
component. This is impossible for X−tZ since vanishing modulo q²
in the unramified cubic forces both X and Z divisible by q².
The remaining five and seven candidates all have unit L₂ values,
except at 7 in the second row. There L₁ is a unit. To transfer,
evaluate L₂/L₁ on a cone point v with Av=L₃ for pencil matrix A.
Its square class is constant on the cone away from zeros by
the [tangent ratio identity](../tangent-transport/README.md).
The local Hilbert symbols of that ratio are +1 and −1. Omitting
this correction loses the second obstruction. Both rows contradict
reciprocity. Hence [C] is outside 4A, forcing m=2 since [C] is
killed by two. This step needs independent geometric review.

Fix b detecting 35. Then f(1), f(35), f(65), f(91) are 0,1,0,0.
Take the three directions 35,65,d for any d in H. The opposite face
has the same odd sum. Thus at least one of d,35d,65d,91d in square
classes has f=1. Overlap of prime supports is allowed.

## 4. Counting without assuming a distribution for f

Use the [frobenian count](../inert-products/README.md) for D and
its first sign, also after removing 5,7,13. The first sign still
splits equally since deleting finitely many primes does not change
prime means. Removing these primes multiplies the leading constant
by (5/6)(7/8)(13/14), by the squarefree Euler factors. For fixed k,
the count at X/k divided by the count at X tends to 1/k.

For a remaining product n of plus sign take the four multipliers
1,35,65,91 and require n≤X/91. For minus sign take 5,7,13,455
and require n≤X/455. Each group lies in H and is an orbit with an
odd sum. Distinct n give disjoint groups by deleting the three
specified primes. Adding the original minus-sign half gives

    1/2 + (5/6)(7/8)(13/14)(1/91+1/455)/2 = 113/224.

The mean bound follows from rank at most two on the complement.

## Audit boundary

[Cubes.lean](Cubes.lean), namespace EllipticRank.Cubes, checks affine,
quadratic, linearModFour, oddIncrement, face and forced for the formal
differences. ratio, classes and positivePoints check algebraic steps.
evenBlock, oddBlock and density check the numerical count. No Lean
instantiation of Galois cohomology, descent, the native certificates
or the asymptotic argument is supplied. [controls.c](controls.c)
enumerates 4096 scalar tests and changes one increment to odd.
The [GP checks](models.gp) include plus modular sums on two orbits
as a cross-check only. No inference from their valuations is used.
See the [audit](verification.log).

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
