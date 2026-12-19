# What happens to the large Selmer space under one further twist?

**Paper argument for review.** The five Lean declarations below check
parts of the finite argument. The arithmetic hypotheses, comparison of
pairings and distribution statement remain unverified in Lean. There is
no claim of novelty. The result would control a specified set of twists.
It leaves uniform rank over Q open.

## Proposed fixed-curve statement

Let E/Q have irreducible two-torsion V. Write W = Sel₂(E/Q), n = dim W.
Use additive binary notation for the Weil pairing B. Suppose there is
a finite list of odd primes where V is unramified, with a choice of inertia
element τₗ at each of them, such that

    a(τₗ) = tₗ(a) vₗ    for every a in W,

where vₗ is a fixed nonzero vector of V, tₗ is a linear functional on W,
and the tₗ jointly detect W. The evaluations are independent of cocycle
representatives since inertia fixes V. The primes can be bad for E.

Fix any finite Σ containing infinity, 2, the bad primes and these test
primes. Consider positive primes p outside Σ inert in the cubic root field
of E and square in Qᵥ throughout Σ. Under the usual identification of
two-torsion, the proposed conclusions are

1. Sel₂(Eᵖ/Q) = W.
2. The Cassels–Tate pairing on W is uniformly distributed over all
   alternating binary forms, in relative natural density within these
   primes. Each form has relative density 2^(−n(n−1)/2).
3. A relative proportion at least 1/3 have rank at most n mod 2.
   For even n the nondegenerate forms give rank zero and
   Sha(Eᵖ/Q)[2^∞] isomorphic to (Z/2)^n.

The finite places in Σ can vary with the starting curve. The proportion
is conditional on the prime restrictions. It gives no absolute positive
lower bound uniform in E among all primes or among all curves by height.

## Comparison input

Use [Adam Morgan, *Hasse principle for Kummer varieties in the case of
generic 2-torsion*, Lemma 2.8, Definition 3.1, Remark 3.2 and
Proposition 3.3](https://doi.org/10.1112/plms.70066)
([open text](https://api.repository.cam.ac.uk/server/api/core/bitstreams/cd15c83e-4515-41c7-b6bc-daf3c3b6f2c3/content#page=13)).
We use the comparison formula from §3 and give a separate argument for
the needed Frobenius variations. In particular the cyclic cubic case
below does not invoke the generic-image hypotheses of his Theorem 5.8.

Choose n of the tests forming a dual basis and cocycles aᵢ representing
the corresponding basis of W. The cup of any two is locally trivial by
Kummer isotropy and globally trivial by Brauer reciprocity (the injectivity
in the Brauer local-global sequence). For each i < j choose a continuous
binary cochain γᵢⱼ satisfying

    γᵢⱼ(gh) = γᵢⱼ(g) + γᵢⱼ(h) + B(aᵢ(g), g aⱼ(h)).

We may take all γ unramified outside Σ. Indeed at a good odd place
outside Σ both basis cocycles vanish on inertia, since their classes
are unramified and V is unramified. The restriction of γ to inertia is
a homomorphism, and the only possible nonzero quadratic character of
odd-residue-characteristic inertia is the mod-two tame character. Add
the global quadratic character of the product of those odd primes
outside Σ where this restriction is nonzero. This cancels them all
and introduces no new ramification outside Σ. The set is finite by
continuity and compactness. The cochain identity then gives constancy
on inertia cosets at each such place.

For our primes p the quadratic character of p is trivial on Σ and
ramifies only at p, since p ≡ 1 mod 8. Frobenius acts as a three-cycle
with no nonzero fixed vector. The local conditions agree everywhere
by Morgan's lemma, or directly by H¹(Qₚ,V) = 0 and equality of the
good unramified conditions away from Σ and p. For σ a Frobenius at p
define Pᵢ by (σ−1)Pᵢ = aᵢ(σ). The cited comparison says that the change
in pairing entry i,j equals

    ψᵢⱼ(σ) = γᵢⱼ(σ) + B(Pᵢ, aⱼ(σ)).

Each ψ is constant on conjugacy classes on this domain. The pairings are
alternating since the canonical principal polarization on an elliptic
curve is represented by the rational origin divisor. Thus these entries
determine the entire form.

## Why the variations are independent

Work in one finite Galois quotient carrying the action on V, all the
cocycles and cochains, and the abelian congruence conditions for Σ.
Such a quotient exists since these finitely many continuous functions
to finite sets factor through a common finite quotient. The eligible
subset X consists of elements acting by three-cycles and satisfying the
congruences. It is nonempty. The field for the latter can be taken to
be the compositum of Q(ζ₈) and the quadratic fields Q(√ℓ) for odd
ℓ in Σ, using quadratic reciprocity. Its Galois group has exponent two,
so a three-cycle fixes its intersection with the two-torsion field.
Use the identity on this abelian field.

On the kernel H of the action on V the aᵢ are homomorphisms.
By the dual basis choice the inertia element for test i has exactly
one nonzero cocycle value, in slot i. Conjugating by an element of
the full group rotates this value through all three nonzero vectors,
since aᵢ(shs⁻¹) = s aᵢ(h) for h in H. This works for both C₃ and S₃.

Fix i < j. Choose conjugates g,h of the corresponding inertia elements
with distinct nonzero values in slots i and j. Thus these two values
pair to one. The commutator c = gh(hg)⁻¹ fixes the congruence field
and V and has all aₖ(c) = 0. Comparing gh with c(hg) gives

    γₖₗ(c) = B(aₖ(g),aₗ(h)) + B(aₖ(h),aₗ(g)).

For k < l this toggles only the entry (i,j). Left multiplication
σ ↦ cσ preserves X bijectively and leaves every Pₖ unchanged. In the
cochain formula the cross term vanishes because aₖ(c) = 0. Thus
ψ(cσ) differs from ψ(σ) by exactly that one bit. Composing such
bijections gives equicardinal fibers for all bit patterns. We count
**elements** in X. Each fiber is conjugacy stable, so Chebotarev gives
the asserted relative densities. The starting pairing merely translates
the resulting uniform distribution.

## From a pairing to a rank bound

In even dimension 2m the fraction of nonsingular alternating forms is

    ∏_{j=1}^m (1 − 2^(1−2j)) ≥ 1 − ∑_{j=1}^m 2^(1−2j) ≥ 1/3.

Indeed the first row off the diagonal must be nonzero. Conditional on it,
choose a partner pairing to one and complementary vectors orthogonal to
the first vector. Clearing their pairings with the partner leaves a uniform
alternating form on the remaining coordinates. This follows since for a
fixed row the other entries are uniform, and adding multiples of the
first vector to the complementary vectors preserves their mutual pairings.
For odd dimension require a nonsingular restriction to the first n−1
coordinates. This suffices for radical dimension one.

The Kummer sequence identifies W modulo the rational image with Sha[2].
The rational image lies in the radical, and has dimension rank since
V has no rational invariants. For a nondegenerate form the image is
zero. An element of order four in Sha would double to a nonzero element
of Sha[2] orthogonal to Sha[2] by bilinearity, a contradiction. This
uses no conjecture on the finiteness of Sha. Conversely a zero pairing
can also arise from divisible classes or classes lifting to order four.

## Application to the collision construction

In the [sign-distance family](../sign-distance/README.md) every collision
has order one. The local equation is z = δt. Under the norm-kernel
identification, evaluation on a tame inertia generator is the vector of
valuation parities (0,t,t) with isolated coordinate first. This follows
by applying quadratic Kummer theory to each geometric component over the
maximal unramified extension. Consequently a class with all t zero has
all isolated bits zero and lies in the old common kernel, which is zero.
The same argument holds for every allowed sign vector in that family.

Given a target 2m, choose k = 2m+4 selected primes. The untwisted
dimension is at least 2m, while a minimizing vector gives zero. A
path of single flips between these two vectors visits dimension 2m,
since [distanceLower](../inert-twists/Inert.lean) in both directions
bounds each jump by one. Realize that vector by an allowed prime q,
or use the original model if it already has that dimension. Apply
the fixed-curve statement to this model, including q when used in Σ.
The new twist by p is a separate step. Morgan's comparison does **not**
permit freely changing the sign at a bad place.

Subject to those arithmetic arguments this gives infinitely many distinct
j-invariants with rank zero and Sha[2^∞] exactly (Z/2)^(2m) for each m,
keeping the initial irreducible two-torsion representation. A 2-Selmer
space of arbitrarily large dimension can therefore be entirely accounted
for by Sha on these twists. Nothing here forces a large pairing on an
arbitrary input curve. A rank bound valid only after changing the curve
does not resolve the uniform question.

## Evidence and limits

[Pairing.lean](Pairing.lean) contains EllipticRank.Pairing.twice,
commutator (cochain algebra on H), oneEntry (ordered indices), translate
and equalFibers (bijections from given individual toggles). The Kummer,
Galois, local-global, Chebotarev, density and rank arguments are on paper.
The earlier family inherits all unverified inputs recorded in its notes.

[controls.c](controls.c) enumerates alternating forms up to dimension
six and checks every pair of nonzero binary plane vectors. Reusing the
same vector kills the desired change. [models.gp](models.gp) reuses
the cubic x³−x+1 with (a,b) = (1,184) and initial twist 41. The old
class is detected at 59 as in the [first example](../inert-twists/README.md).
The script checks the primes and congruences directly. Both fresh twists
have dimension two. PARI reports pairing rank zero for 4057 and two
for 10529. The first rational rank remains in [0,2] in this computation.
See the [PARI ellrank conventions](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellrank).
No specific governing cochain was computed. Two examples cannot verify
a density statement.

Replay the [transcript](verification.log) from this directory with the
cached mathlib revision pinned by the script.

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
