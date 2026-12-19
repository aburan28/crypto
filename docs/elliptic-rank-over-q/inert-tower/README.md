# An induction for higher Selmer pairings on inert products

**Paper argument for independent review.** The proposed induction uses
quadratic Weil restriction to lower the descent level in a correlation.
The [Lean file](InertTower.lean) and [finite controls](controls.c)
check parts of the algebra. They do not establish the arithmetic theorem.
No priority claim is intended. [pcc:unverified]

## Statement and scope

Fix E/Q with full S₃ action on V=E[2]. Let Σ be a finite set containing
2, infinity and all bad primes. Write D for positive squarefree products
of primes outside Σ acting as three-cycles on V, with the empty product
included. Order by ordinary integer size, and use square-class
multiplication when twisting. Fix any occurring local profile at Σ.

Let W be the common 2-Selmer space. Put Tᵢ equal to the image of
Sel(2ⁱ) in W, starting at T₁=W. The proposed distribution on any
**fixed finite** number of levels is as follows.

1. Given the preceding spaces and pairings, take a uniform binary
   alternating form Pᵢ on Tᵢ.
2. Put Tᵢ₊₁=rad Pᵢ.

In particular, relative density one in this profile would have
Mordell–Weil rank at most dim(W) mod 2. For the
[conductor-389 curve](../inert-products/README.md) this would give
rank zero on a relative density-one subset and limiting mean rank zero.
This is a thin family of products. No conclusion about single prime
twists or a universal rank bound follows. Compare
[Smith's distribution for full twist families](https://arxiv.org/abs/2207.05674).
A density-one result in the full family alone would not imply this one.

## 1. Auxiliary varieties and pairings

Choose finitely many nontrivial directions uⱼ in D, locally square
at Σ and with disjoint prime supports. For a subset I let K(I) be
the multiquadratic field obtained by adjoining the corresponding
square roots. Define

    A(I,b;n) = Res_{K(I)/Q} (E^(bn) over K(I)),

where b is a fixed element of D and n varies in the specified profile.
We may exclude any fixed finite set of inert prime factors from n
and always exclude those of the directions and fixed multipliers.
The multipliers may overlap the directions. The field K(I) splits
at Σ. Its intersection with Q(E[2]) is trivial by ramification.
Use the product principal polarization. The sum of the coordinate
origin divisors descends, so the [Cassels–Tate form is alternating](https://arxiv.org/pdf/math/9911267#page=2).

On two-torsion we have M(I) = V ⊗ F₂[Gal(K(I)/Q)], with permutation
of the regular basis and the sum of the coordinate Weil pairings.
Write N for summation of the coordinates, including the induced
map on Selmer spaces. The identification forgets quadratic signs.
The common mod-two Selmer space W(I,b) for this object is independent
of n. At Σ use local isomorphisms, and away from the inert primes
and Σ use good unramified conditions. At every inert prime H⁰ and
H¹ vanish for V by the unramified cubic norm calculation in the
[first comparison](../inert-products/README.md). They vanish for
the permutation module by a filtration with factors V, since a
finite 2-group has only trivial simple binary modules. This works
even at primes ramified in K(I), and extends to higher 2-power
torsion by exactness. In particular N lands in the mod-two space
of E^(bn). All directions used below are locally square at Σ.

Use Pᵢ(x,y) = CT(α,y) for x,y in Tᵢ and α lifting x in Sel(2ⁱ).
Here and below the pairing uses the images in Sha. The
[Morgan–Smith construction, pp. 5 and 11–12](https://arxiv.org/pdf/2103.08530#page=5)
gives this pairing using the sequence with kernel A[2], middle
A[2ⁱ⁺¹] and quotient A[2ⁱ]. Its left kernel before restricting
the second variable is the image of Sel(2ⁱ⁺¹).

For clarity, the usual radical rule also follows directly. The
2-primary Sha group is a sum of a divisible group and a finite group,
by finiteness of Sha[2] and the structure theorem for cofinitely
generated 2-primary groups. Equivalently, split off Prüfer groups
using successive halves and injectivity until the remainder is finite.
On the finite part the perfect alternating pairing splits into
hyperbolic pairs of cyclic groups by taking a maximal order element
and a partner of equal pairing order and passing to the orthogonal
complement. Kummer identifies Tᵢ modulo the rational image with
2^(i−1) Sha[2ⁱ]. The rational image lifts at every level. A pair
of exponent 2ʲ contributes for j≥i, and its induced pairing at
level i is nonsingular exactly for j=i and zero for j>i. The divisible
part pairs trivially. Thus Pᵢ is well-defined, alternating, and
Tᵢ₊₁=rad Pᵢ. In particular the rational image survives all levels.
None of these arguments assumes finite Sha.

## 2. The quadratic step

Fix a new direction u independent of the old ones with disjoint
support, and write A,A′ for one object and its twist by u, and B
for its restriction after adjoining √u. Over a splitting field use

    φ : A × A′ → B,     (s,t) ↦ (s+t,s−t).

This descends since the sign and the exchange agree. Under the
chosen polarizations the adjoint is the same array of maps in the
opposite direction. Thus φ†φ=2. On two-torsion the two projections
of φ† coincide with the relative norm ν, addition of corresponding
coordinates. The inclusion j of A is diagonal. Compare
[Morgan–Paterson, §§4.2–4.3](https://arxiv.org/pdf/2011.04374#page=10).

On mod-two Selmer spaces ker ν=j W(A). Indeed on modules the
kernel of addition is the diagonal. A cohomological preimage
under j is locally Kummer at Σ since the extension splits, at inert
primes by vanishing and at other primes by the unramified condition
(inertia acts trivially and j is injective on modules). In particular
this holds before imposing any higher lift condition.

Suppose m≥2 and x,y lift to level m on both A and A′. Choose
level-m cocycles α,α′ over x with equal reductions on cochains.
Correct by a lifted coboundary if necessary. Then λ=φ(α,α′)
takes values in B[2^(m−1)] since its top multiple vanishes.
Its class is locally Kummer since its image in H¹(B) is locally
zero. Let X be its reduction in T_{m−1}(B). We have νX=x,
since projecting φ†λ gives 2α. Similarly obtain Y for y.

Write S=T_{m−1}(B), L=ker(ν|S), and P=P_{m−1} on S. Then

    X,Y ∈ L^⊥,        P(X,Y)=P_m^A(x,y)+P_m^A′(x,y).

For the first assertion every z in L is jz₀ with z₀ killed by two.
By functoriality CT(λ,jz₀)=CT(2α,z₀)=0. For the second, take
β,β′ above y. Pair λ with 2^(m−2)φ(β,β′) and move φ to the first
argument using its adjoint. The factor two supplies exactly the
missing power on both terms. These identities use classical
Cassels–Tate functoriality under dual morphisms.

Consequently **any** lifts in S orthogonal to L give the same answer.
Two lifts differ by L, so one can change them one at a time. A
fixed ordering can select suitable lifts using only S, ν and the
entries P(S,L). This last qualification matters for the induction.
An arbitrary section of ν need not work.

## 3. A stronger induction statement

Fix a list J of the directions of §1, possibly empty. Distinguish
one object on the full set J. Allow finitely many other objects on
proper subsets, with arbitrary fixed multipliers. In addition allow
objects on any subset, even J, if used only below level m.
For each object fix any history of forms through level m−1 and
insert its indicator. This fixes the subspace T_m by the radical
rule. Outside this history take the summand to be zero.

On the indicated history take the sign (−1) raised to a sum of
entries of the level-m forms of the distinguished and proper-subset
objects. For the distinguished object write its part as

    Σᵢ P_m(xᵢ,yᵢ),      Ω = Σᵢ N xᵢ ∧ N yᵢ in ∧² H¹(Q,V).

**Induction claim.** Whenever Ω≠0, the mean of this
indicator times the sign tends to zero over n of the fixed profile
and with the finite exclusions of §1. The denominator counts all
such n, irrespective of history. No lower bound for the history
frequency is assumed. Histories and entries are fixed in the common
mod-two spaces. Repeated references to the same object must agree.

For J empty and the sole object Eⁿ the map N is the identity.
Every nontrivial Fourier character on alternating forms corresponds
to a nonzero wedge. Thus the claim at each m gives the proposed
joint law by finite Fourier inversion and induction on the history
length, including conditional laws for histories of positive density.

## 4. Base case m=1

Here is the first-pairing comparison with the auxiliary modules.
Fix a base n₀ in the profile and let v be the character of n n₀.
For a term represented by M-valued cocycles a,b choose a binary
cochain γ with dγ=a cup b via the product Weil pairing. Existence
follows from Kummer isotropy and Brauer injectivity. Outside Σ
and the direction primes both the module and the cocycles are
unramified, also at inert primes of a fixed multiplier by local
vanishing. We can make γ unramified there by adding the quadratic
character of the product of its extra odd ramified primes. At such
primes its restriction to inertia is a character and there is only
one nontrivial binary inertia character.

The first-pairing difference is a sum of local invariants. To see
the formula directly use [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530#page=11)
with identical global cochain lifts of a into mod-four torsion
in the two twists. Use a section preserving zero. Their differential
difference is v cup a, so v cup γ supplies the difference of global
primitives after cupping with b, up to a global Brauer cocycle.
At Σ take identical local lifts. At an inert place a=dx uniquely.
Lift x identically and use its local twisted coboundaries. Their
difference is v cup x. The resulting invariant is that of

    v cup θ,     θ=γ+⟨x,b⟩.

Here θ is a local character. All remaining places have unramified
data and zero invariant. At an inert prime in the direction supports,
v is unramified, so this contributes at most a fixed residue character
of n n₀. Elsewhere θ is unramified and the contribution at each
prime of n n₀ is its Frobenius value. Thus up to a constant the
sign is multiplicative in the prime factors of n.

For g acting by T on M at such Frobenius elements, T−1 is invertible
by the filtration of §1, and

    θ(g) = γ(g)+⟨(T−1)⁻¹ a(g), b(g)⟩.

This is a class function on elements acting on V by three-cycles.
For example the triangular action on F₂ ⊕ M ⊕ F₂ with diagonal
1,T,1 and upper entries ⟨a(g),T−⟩, γ(g), b(g) in row order
is a representation by the cochain law. On vectors with bottom
coordinate one and middle coordinate fixed by the action, the
change in top coordinate is the displayed value. This displacement
is invariant under conjugation. Take a common finite Galois quotient
carrying the data, including all residue and local-profile characters.

### Separating the full set of directions

Let H fix V and K(J). On H cocycle evaluations are homomorphisms.
For any h,k in H their commutator fixes all evaluations in the
sense that a([h,k])=b([h,k])=0. The cochain law gives

    γ([h,k]) = ⟨a(h),b(k)⟩ + ⟨a(k),b(h)⟩.

Left multiplying a three-cycle element by that commutator changes
θ by just this quantity and preserves all quadratic characters.

Start with h₀ in H. For each j in J choose inertia τⱼ at a prime
of uⱼ acting by the j-th flip and trivially on V and all the other
directions. Replace h successively by [τⱼ,h], starting at h₀.
The cocycle value changes by applying τⱼ−1 since h acts trivially
on M. The result on a proper subset is zero. On J the product of
the operators is the sum over the regular group, hence the diagonal
of N a(h₀). Pairing such a diagonal with b(k) gives
⟨N a(h₀),N b(k)⟩. This includes J empty.

The values on h₀ and k of a basis of the span of the projected
classes can be prescribed independently. Indeed restriction to H
is injective on H¹ classes by inflation-restriction since the
quotient S₃ × Gal(K(J)/Q) has a normal three-group with zero
V-invariants and zero H¹. The joint evaluation image is a submodule
of a direct sum of simple copies of V, and End(V) over S₃ is F₂.
A proper image would be annihilated by a nonzero equivariant map
to V, contradicting independence. Choose the two evaluations to
detect a nonzero coefficient of Ω using vectors pairing to one.
The commutator now reverses the combined sign and preserves all
profile characters.

By Chebotarev each product with a profile character therefore has
prime mean zero when extended by zero off the inert primes.
The [frobenian estimate of Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=12)
gives cancellation on squarefree products. Expand the local profile
indicator by finite characters. The unsigned count is asymptotic
to a positive constant times X/(log X)^(2/3), as in the
[inert product count](../inert-products/README.md). For positivity,
a profile character constant on three-cycles must have value +1
there since a transposition in S₃ generates the only nontrivial
abelian quotient and a three-cycle maps to the identity. More
explicitly such a character kills the kernel of the S₃ action
by translation, and hence factors through S₃. These characters
are trivial on every occurring profile. Finite exclusions preserve
the argument. This proves the base case on paper. [pcc:unverified]

## 5. The step from m−1 to m

Take a finite set P of fresh inert primes locally square at Σ,
avoiding all fixed supports and exclusions. They are available with
positive prime density by Chebotarev, since a three-cycle fixes
the intersection of the S₃ field with the multiquadratic local
condition field. Denote the bounded function in §3 by f.

For distinct subproducts r,t of P compare f(rn) f(tn) with n
avoiding P. Add the single new direction u=rt in square classes.
For each top-level object the two copies have multipliers br and
bt. On the product of history indicators their T_m spaces agree
and every argument lifts at both twists. Apply §2 to replace each
pair of level-m entries by one level-(m−1) entry on the enlarged
subset, with multiplier br. The distinguished object now uses
J ∪ {u}. Every other enlarged subset is still proper.

Here are details ensuring that this is a legitimate reduction of
the weights.

1. Partition into histories through level m−2 for every object
   involved, including the two original copies and the enlarged
   objects. All spaces at level m−1 are then fixed. All original
   history conditions still to be imposed are functions of
   level-(m−1) forms on proper subsets of the enlarged list.
2. For the enlarged distinguished object, select lifts in §2 by
   a fixed order using only entries against L. Partition by those
   entries. If suitable lifts do not exist, the original joint
   event is empty on that piece. The same may be done on the other
   enlarged objects. On each remaining piece the replacement
   arguments are fixed vectors.
3. Expand the remaining finite indicators into binary characters
   of the relevant entries. Terms added on the enlarged distinguished
   object have a leg in L, so their projections under its total
   norm are zero. Indeed the new total norm is the old one composed
   with ν. Each replacement wedge projects to precisely its old
   value. Consequently **every summand retains Ω≠0**. No unrestricted
   level-(m−1) condition on the enlarged distinguished object has
   been used.

The induction hypothesis applied term by term gives limiting
correlation zero. This argument accommodates common prime factors
of r and t. The old multipliers are permitted to overlap the new
direction and all primes of P are excluded from n.

### From correlations to the mean

Write M=∏_{p in P}(1+1/p)=Σᵣ 1/r over the subproducts. The count
of n avoiding P up to X in the profile is asymptotic to 1/M times
the original count by the squarefree Euler factors, since P has
trivial local profile. Write each original product uniquely as rn.
Split n/X at the finitely many thresholds 1/r. On each interval
the active sum of f(rn) has limiting upper second moment at most
the number N(s) of active terms, by the correlations and |f|≤1.
Correlation cancellation on each interval follows by subtracting
partial sums. Relative interval masses tend to their lengths.

Cauchy–Schwarz bounds the limsup absolute mean by

    M⁻¹ ∫₀¹ √N(s) ds ≤ M⁻¹ ∫₀¹ √(M/s) ds = 2/√M.

Indeed 1/r≥s on active terms. Now enlarge P. Its available primes
have divergent reciprocal sum. This finishes the proposed induction
without exchanging an infinite family of field estimates with the
height limit.

## 6. Passing to a rank statement

The state dimension cannot increase. An alternating matrix has even
rank and at dimension j≥2 the chance of no drop is 2^(−j(j−1)/2),
at most 1/2. The limiting chain thus reaches dimension zero or one
almost surely. For each fixed m the rational rank is at most dim T_m,
since E has no rational two-torsion. First take the upper density
of rank above the terminal dimension using that fixed level.
Then let m increase. This argument does not assert one common finite
level sufficient for every twist.

For conductor 389 the common dimension is two in every profile.
The predicted relative density with dim T_{m+1}=2 is 2^(−m).
The mean rank bound at that level is 2^(1−m), giving the stated
limit. Even for an odd-dimensional starting space, survival of
a line need not supply a rational point. No individual high rank
is ruled out by these estimates.

## 7. Verification boundary

[InertTower.lean](InertTower.lean) in EllipticRank.InertTower checks
sameReduction, pushPull, reducedNorm, orthogonal, scalePair,
independent, projectedKernel and simultaneous for the norm step.
commutator, shift, toggle and central are scalar or additive identities
for §4. interval, parityStep and plane check numerical consequences.
The [native tests](controls.c) enumerate the orthogonal lift problem
for a projection from dimension five to two, trace operators through
four directions, and alternating matrices through dimension six.
The controls drop orthogonality or omit a trace direction.
See the [replay](verification.log).

These are finite algebra checks. The actual Selmer tower, functoriality,
local conditions, cohomology, finite Fourier induction and density
theorem are outside Lean. Review should especially check the use of
matched lifts in §2 and the restriction on Fourier weights in §5.
An extra unrestricted condition on the enlarged distinguished form
could cancel Ω and break the argument.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
