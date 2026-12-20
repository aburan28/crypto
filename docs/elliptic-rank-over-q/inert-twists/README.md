# How much of 2-descent can one inert prime change?

**Status.** This is a paper argument for independent review. The finite sign
argument, its exact dimension formula and selected algebraic steps have Lean proofs. The global
arithmetic and the rank-zero construction remain unverified in Lean.
No assertion of novelty or universal rank bound is intended.

The question is whether the Mordell–Weil ranks of **all** elliptic curves
over Q have a common upper bound. A minimum over twists cannot give such a
bound on its own. Here we propose a formula for how far **each** twist is
from the minimum, including the original member before twisting.

## Proposed formula

Write E₀ as y² = f(x) = Norm(x−θ), with f an integral monic irreducible
cubic, K = Q(θ). This is possible after scaling for any curve over Q
without rational 2-torsion. Identify all two-torsion modules by labeling
the roots by the three embeddings of K. Write S for any finite set of
places containing infinity, 2 and the divisors of disc(f).

Take coprime integers a,b with a ≡ 1 and b ≡ 0 modulo 8 and modulo
each odd prime in S. Require that w = aθ+bθ² preserve the ordering of
the real conjugates. Let E be y² = Norm(x−w). Let J be **all** primes
outside S where two conjugates of w coincide modulo the prime. At each
such prime the third conjugate is isolated and rational locally.

The allowed twists Eᵈ have roots dw, with d a positive prime outside
S ∪ J, inert in K and a local square throughout S. Also include d = 1.
Record the binary vector h(d) of nonsquare residues of d at J. Define

    C = ker(Sel₂(E₀/Q) → F₂^J)
    x ↦ (quadratic character bit of the isolated component of x at ℓ) for ℓ ∈ J.

The old classes are unramified at J, so divide away even valuation
powers before taking a residue. Write m = dim C. Let D be the set of
sign vectors giving minimum 2-Selmer dimension. Our proposed identity is

    dim Sel₂(Eᵈ/Q) = m + min_{e ∈ D} HammingDistance(h(d),e).

Every vector occurs for a positive density of primes d for fixed a,b.
The minimizing Selmer group equals C under the common identification.
The proof gives D implicitly. Finding it could require knowledge of the
global Selmer conditions. There is no assertion of a density lower bound
independent of J.

**Consequence for rational rank.** The right side bounds rank Eᵈ(Q),
by Mordell–Weil and the Kummer injection. When m = 0 the minimizing
members have rank zero. We explain how to force m = 0 with infinitely
many distinct j-invariants, keeping the original two-torsion representation
and prescribing arbitrarily many extra multiplicative primes. The argument
does not bound m or the distance for general inputs, or control how much
of Sel₂ comes from rational points. A nonzero minimum is compatible with
rank zero because of Sha[2].

## 1. A finite lemma

Let R be a finite binary vector space with linear maps T,Z to F₂^J. Suppose

    T(x) · Z(y) = Z(x) · T(y)                    for every x,y in R.

For a vector δ define L(δ) by Z = δT, using coordinatewise multiplication.
Every L contains the common kernel C of T and Z. If x in L(δ) has Tᵢ(x) = 1,
flip δᵢ. Pairing x with any new solution y forces Tᵢ(y) = 0, since all
other terms cancel. Consequently the new solution space is exactly
L(δ) ∩ ker Tᵢ. This cuts dimension by one. If L strictly contains C
some such x,i exist. Iterate to reach C. Conversely changing k signs
retains the kernel in L of the k affected coordinates, losing at most
k dimensions. This gives the distance formula for the sign problem.

Equivalently select coordinate functionals Tᵢ forming a basis of the dual
of L/C, and flip exactly these. For each selected i take an old solution
whose selected bits are the i-th unit vector. Pairing with it kills that bit
in every new solution. All new solutions are then old ones in C. This
gives sufficiency in one step. The lower bound uses injectivity of the
selected projection on L/C whenever the flipped space is C.

## 2. Common local conditions

Use the norm kernel on K×/K×² and its local analogues for H¹ of the
common module V. The permutation representation on three binary coordinates
splits into constants and the even-sum plane V. The coordinate pairing
restricted to V is the Weil pairing in bit notation, since distinct
nonzero vectors pair to one. The Kummer map is x−θ, or x−dw on the new
curve. In each local Kummer coset choose a finite point avoiding all
roots. This is possible because the cosets are open and infinite.

* At S remove d by a local isomorphism. For integral x replace x by
  ax+bx². The ratio of new to old Kummer representatives is a+b(x+θ),
  a square by the congruences and Hensel's lemma. For nonintegral x
  keep x fixed. The ratio is 1+((1−a)θ−bθ²)/(x−θ), again a square
  in every component, including above 2. Thus the new norm is a square
  too. Equality follows from inclusion and the local size formula, which
  depends only on the local base field and V. At infinity use the same
  interval between ordered roots to preserve signs. For one real root
  the local norm kernel is trivial.
* At d the algebra is an unramified cubic field at an odd prime.
  Norm on square classes is an isomorphism. Both groups have order
  four and the composite with inclusion is cubing. Thus H¹ vanishes,
  including for the twist with bad reduction there.
* Elsewhere outside J both curves have good odd reduction, so both
  conditions are the unramified subgroup. Equivalently, valuations of
  all Kummer coordinates are even by separation of the roots and the
  norm condition, and the sizes agree.

The Kummer description and local orders are in [Barrera Salazar, Pacetti
and Tornaría, §1, particularly Lemmas 1.1 and 1.3](https://arxiv.org/pdf/2001.02263).
For unramified conditions and twisting see [Mazur and Rubin, §§2–3](https://arxiv.org/pdf/0904.3709).

## 3. Local condition at a collision

Differences become (x−y)(a+b(x+y)). The old roots are distinct modulo
ℓ outside S. Two different pairs cannot collide there since a,b are
coprime. Frobenius preserves the isolated root, so the local algebra is
split or Qℓ times the unramified quadratic field. Write α for the
isolated root of the new twisted polynomial and β,γ for the pair,
n = v(β−γ) ≥ 1. The sign δ is the nonsquare bit of β−α modulo ℓ.
This residue is rational. Relative to the untwisted value it changes by
h(d) at that prime.

For a class impose even valuation on the isolated coordinate.
The other two geometric valuations then have equal parity t by the norm
condition or conjugacy. Let z be the unit bit of the isolated component.
For a Kummer representative with integral x, that component has even valuation
because if x is close to α the other factors are units, and otherwise x−α
is a unit. Set r = min(v(x−β),v(x−γ)). Then t = r mod 2 and r ≤ n.

* For r > 0 the isolated bit is δ.
* For r < n both paired factors have the same leading unit after division
  by ℓʳ, defined over the residue field of the base. Their product has
  square leading unit, so z = 0 by the norm condition.
* For nonintegral x all valuations are equal and even. Their leading
  units coincide and have square product, hence z = t = 0.

For odd n these observations give z = δt. For even n a square gap
forces z = 0 and a nonsquare gap forces t = 0. Thus in both cases take

    T = t + [n even] z,       Z = z,       Z = δT.

These equations with the parity restriction give the entire local image.
In the split case the local norm kernel has four bits. The isolated
valuation condition removes one and the graph equation removes one more.
The bits t,z can be chosen independently before the graph equation by
choosing paired valuations and unit characters. In the conjugate case
the isolated class is the norm of the quadratic component, so its
valuation is automatically even and its unit bit is the residue
character of that component. There are two free bits t,z before imposing
the graph equation. The resulting dimensions two and one equal the
respective local Kummer dimensions. This count includes arbitrarily
large n and both splitting types.

## 4. Why the global relation is symmetric

Take R to consist of global norm-kernel classes meeting the common
conditions outside J and the isolated parity restriction at J. This
is finite by the finiteness of the class group and finite generation
of S-units, allowing also the primes over J. Use the maps T,Z just
defined. The Kummer conditions are self-orthogonal under local Tate
duality. Consequently global reciprocity for the cup product gives
zero for the sum of the local pairings at J. More explicitly, the
permutation-module description gives a sum of Hilbert symbols over
the field factors, by Shapiro and compatibility of corestriction with
the local invariant. This is the usual product formula over K.

For odd residue characteristic the Hilbert bit of two elements with
valuation bits t,r and leading unit bits u,v is

    [−1 nonsquare] tr + tv + ru.

This follows by bilinearity from the unramified quadratic norm criterion
for a nonsquare unit and (π,π) = (π,−1) for a uniformizer π.
The isolated units pair to zero. In the split pair the two tr terms
cancel. The sum of the paired unit bits is z by the norm condition.
In the quadratic pair −1 is square and the unit bit equals z by the
residue norm. Both cases give t(x)z(y)+z(x)t(y). Replacing t with
t+[n even]z preserves this expression. Summing gives §1's symmetry.

The common kernel now requires even valuations everywhere at J and
zero isolated bits there. Even valuations alone are the old unramified
conditions at these odd primes. This identifies the common kernel with
C in the statement. Translating all signs by the untwisted gap vector
preserves Hamming distance.

## 5. Realizing the choices

Let M be the normal closure of K. Use the compositum B of Q(ζ₈) and
the fields Q(√p) for odd p in S or J. Prescribe identity at ζ₈ and
at the square roots from S, and independently prescribe signs on the
remaining square roots. Independence follows from odd prime valuations.
For d ≡ 1 mod 8 quadratic reciprocity converts these to the desired
symbols of d at the odd primes.

The chosen automorphism of B fixes B ∩ M. Indeed this intersection is
unramified at J, so inertia at each prime of J acts trivially on it.
In B these inertia groups give precisely the independent sign changes
at J. A three-cycle of Gal(M/Q) acts trivially on the intersection
too because Gal(B/Q) has exponent two. Thus the prescriptions extend
jointly. Chebotarev produces a positive density of primes with the
required signs and inert in K. This also covers cyclic cubics without
requiring d ≡ 1 modulo the conductor of K.

### Forcing the common kernel to vanish

Start from any E₀ as above. For each nonzero old Selmer class we can
choose a fresh completely split prime where one of its three unit bits
is nonzero. Here is the detection argument.

1. For G = Gal(M/Q), H¹(G,V) vanishes. On the normal subgroup of order
   three, averaging makes a cocycle a coboundary. Indeed if w is the
   sum of its three values then g w = w − 3c(g) on that subgroup.
   Subtract the coboundary g ↦ w−g w. The resulting cocycle vanishes
   on the subgroup. Normality forces each remaining value to be fixed
   by it, and its invariant plane is zero.
2. By inflation-restriction a nonzero class restricts to a nonzero
   homomorphism on the absolute Galois group of M. Apply Chebotarev
   in the finite extension cut out by the action and the cocycle to
   an element in this subgroup with nonzero value. Conjugacy permutes
   the coordinates. At a fresh prime the Frobenius bits of the
   unramified class are exactly its residue bits, by quadratic Kummer
   theory. Choose a nonzero coordinate to be isolated.
3. Repeat on the kernel of the selected functionals. Each choice
   lowers that dimension by one. Add any further finite list of
   distinct split primes outside S with arbitrary isolated labels.
   One may fix this extra list first and avoid it in the detection step.

Choose b positive with prime factors exactly the finite primes of S
and the required divisibilities there. At each selected split prime
choose a modulo ℓ² so the other two roots x,y give a+b(x+y) of
valuation one. Hensel lifts the roots and exactly one lift of the
residue for a must be avoided. This gives multiplicative reduction of
type I₂ since the discriminant has valuation two and the reduction
has a simple root and a double root in odd characteristic. Choose
a ≡ 1 at S to the required precision. CRT gives an infinite progression
of positive a preserving real order for large a. Coprimality follows
from the support of b. Further prime factors of the discriminant can
only impose additional conditions on C.

For each such a, C vanishes. Some sign vector gives trivial Sel₂
and is realizable by a positive density of inert prime twists. The
j-invariant is nonconstant as a function of a. Over the algebraic
closure each value −b(x+y) causes exactly one collision, with nonzero
c₄ and zero discriminant, hence a pole. Thus infinitely many distinct
j-invariants occur. The prime d is chosen **after** a.

### A local approximation consequence

The argument would also give rank-zero models dense in every finite
product of local spaces of smooth monic cubic equations over Q.
First approximate any such coefficient data by a rational cubic,
also requiring separable irreducible reduction at an auxiliary prime.
This uses weak approximation and an irreducible cubic over a finite
field. Clear denominators by square scaling the roots and transport
the neighborhoods accordingly. Include all prescribed finite places
in S. Take b sufficiently divisible and a sufficiently close to 1
there. For a chosen d the roots can be scaled by a single rational
square λ², with λ arbitrarily close to a local inverse square root
of d at every prescribed finite place. At infinity take λ close to
1/√(ad). The resulting real polynomial approaches the desired one
as b/a tends to zero. Weak approximation permits all these choices
simultaneously. Undo the initial scaling. The rank is unchanged under
these rational square scalings. Density in this topology gives no
frequency estimate when ordering curves by height.

## Verification boundary and reproduction

All Lean names below are in [Inert.lean](Inert.lean) in the namespace
`EllipticRank.Inert`. The hypotheses are part of the declarations.

| Step | Declarations | Scope |
| --- | --- | --- |
| Finite sign problem | crossBit, smaller, memSurvivors, drop, minimum, annihilate | Finite domain and symmetry suffice for the minimum. Annihilation also needs detection. |
| Coordinate test | necessary, sufficient | Necessity of detecting the old bits and sufficiency given the unit-vector witnesses. The alternative basis selection in §1 is on paper. |
| Exact distance | coreLe, changesSelf, oneStep, distanceLower, distanceUpper, distanceFormula | For linear T,Z in finite dimension, restriction to changed coordinates gives the lower bound. Strict dimension descent under symmetry gives equality and a nearest minimizer. |
| Pairing | splitPair, conjugatePair, reciprocity | Hilbert bit algebra and passage from zero sum to symmetry assuming the local formula and reciprocity. |
| Multiplicity | localGraph, evenInert, evenSquare, evenGraph, twice, symplectic, sameCore, commonKernel | Consequences of the valuation inequalities and unit implications in §3. |
| Pencil | difference, oneCollision, isolatedGap, crtLift, examplePoly | Algebraic identities and no triple collision under the displayed distinctness and coprimality conditions over a field. |
| Detection | fixedPlane, normalDetection | Invariants and the normal-subgroup step after killing a restricted cocycle. |

**Imported on paper.** In addition to the descent references in §2, the
argument uses Mordell–Weil, Hensel's lemma, the local square criterion,
the multiplicative reduction criterion, finiteness of the class group,
the S-unit theorem, local Tate duality, Shapiro's lemma, Hilbert
reciprocity, inflation-restriction, quadratic reciprocity, Chebotarev,
CRT and weak approximation. The local pairing and global duality setup
is also discussed in [Mazur–Rubin, Lemma 3.2](https://arxiv.org/pdf/0904.3709).
The arithmetic identifications, realization, density and rank statements
remain paper deductions. Any wrong local graph, an obstruction to the
simultaneous signs, or an undetected nonzero class invalidates the
corresponding deduction.

**Finite checks.** [controls.c](controls.c) enumerates the 514 isotropic
subspaces of the six-dimensional binary symplectic space and tests the
distance formula on each. The nonisotropic control contains both
coordinate axes in one hyperbolic plane and never reaches zero. The
local check enumerates integral abscissas for
y² = (x−c)(x²−hℓ²ⁿ), with ℓ = 5,7, both splitting types and n = 1,…,4.
It tests 80 projections. Reversing the gap character changes all 80.
Treating every separation as odd fails 20 times.

[models.gp](models.gp) uses PARI's independent
[ell2cover](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ell2cover)
on seven choices of (f,a,b), one inert prime per sign vector. The
base class of (0,1) is detected at a separate prime. The script
compares the predicted common dimension with the observed minimum
and every excess dimension with the distance to the observed minimizers.
It does not compute individual global classes or certify the common
subspace identity. In the first row of [models.expected](models.expected),
f = x³−x+1 and (a,b) = (1,184). The primes 59,173,607 give eight
dimensions 2,1,1,2,1,0,0,1. Twists 929 and 577 attain zero.
Flipping the bit at 59 from mask 5 to mask 4 gives dimension one.
At 59 the isolated root 17 detects the class whereas 55 misses it.
Two of the seven examples have minimum one. These are experimental
checks only, with no assumption that PARI is a proof certificate.

Run from this directory with the cached mathlib checkout pinned in
[verify.sh](verify.sh), Lean, a C11 compiler and PARI/GP.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -

The [transcript](verification.log) lists every theorem's axiom report.
The script requires exact names and accepts only propext,
Classical.choice and Quot.sound. It compares the GP output to the
archived table. No large build is needed.
