# First pairing variation by adding three lifts

For a fixed pair of mod-two Selmer classes let q(v) be the first
Cassels–Tate entry at the twist indexed by v. The identity needed by
[the level-four comparison](../selmer-comparison/README.md) is

    q(a+b+c) = q(a)+q(b)+q(c).

This gives zero second differences, even when q(0) is nonzero. The
argument below uses a single pullback of three sequences. In particular
it needs no choice of a global primitive for a cup product. The Lean
file proves the module and local calculations and the implication from
the stated naturality inputs. Its arithmetic application is on paper
for independent review. [pcc:unverified]

## Scope over Q

Fix an elliptic curve E and a finite set Σ containing 2, infinity and
the bad primes. Take a binary space of square classes trivial locally
at Σ. Require every prime outside Σ ramifying in any of the quadratic
characters to have Frobenius acting as a three-cycle on E[2] minus zero.
Allow a fixed twist and a fixed multiquadratic Weil restriction of E
with the same restrictions on ramification. Denote the resulting
abelian variety by A. The variable twists are by the scalar signs on A.
Use the product principal polarization over the splitting field, which
descends since the factors are permuted. In the two-level application
one uses the quadratic algebra attached to h, allowing h itself in
the space of variable twists. No disjointness of h and v is needed.

Write M=A[2], F=A[4] as geometric groups. On M the scalar signs act
trivially. The local conditions on M agree by the three cases below,
so the Selmer classes and the dual arguments can be fixed across v.
Use the usual Kummer conditions for each sequence

    0 → M → F_v → M → 0

where the quotient is doubling. For exactness and identification
with the first pairing see [Morgan–Smith, Example 1.4](https://arxiv.org/pdf/2103.08530#page=5).
These sequences, their polarizations and their arithmetic local
interpretation are imported mathematical inputs. [pcc:unverified]

## A map from the pullback

Take the direct sum of the sequences at a,b,c and pull back the
quotient along the diagonal M → M³. This gives the middle module

    P = { (x,y,z) in F³ | 2x=2y=2z }.

Its kernel is M³. Use [Definition 4.1 and Proposition 4.2](https://arxiv.org/pdf/2103.08530#page=18)
for exactness and local conditions on this pullback. A permitted
local cocycle into P has three permitted coordinate cocycles, with
equal doubles pointwise. The argument only uses this implication.

The sum map P → F at a+b+c induces the identity on the quotient
since three copies of 2x sum to 2x. It induces addition on the
kernel. It commutes with the twisted actions. Indeed negating any
two of the three entries preserves the sum because their doubles
agree and have order dividing two. This applies after the common
untwisted action. The product of the three signs therefore determines
the resulting sign. [pcc:unverified]

## Local conditions for the sum

* At Σ each variable sign is locally trivial. The coordinate cocycles
  satisfy the same Kummer condition, closed under addition.
* Away from Σ and all ramifying primes, all four varieties have good
  reduction. Use the unramified condition, which on cocycles here is
  vanishing on inertia. This is the same additive test for every v
  even when unramified Frobenius signs differ. For the usual local
  fact at odd p, the reduction kernel is uniquely divisible by 2
  and 4. Division of integral points is possible over the unramified
  extension by étaleness and Hensel lifting. The finite reduction
  quotient by multiplication by m has size equal to its m-torsion.
  This equals the size of the unramified group on m-torsion, the
  cokernel of Frobenius minus one, for m=2,4.
* At any remaining prime the local H¹ on E[2] vanishes. Indeed
  Frobenius minus one is invertible, killing the unramified part.
  Inertia acts trivially and its maximal elementary abelian
  two-quotient is cyclic of order two by tame inertia at odd p.
  The invariant homomorphisms from inertia to E[2] therefore vanish
  as well. For M use a filtration of the binary permutation module
  with trivial factors, tensored with E[2]. Such a filtration comes
  from the finite 2-group acting on the factors. The long exact
  sequence passes H¹ vanishing through each extension. This step
  permits ramification in the fixed restriction itself.

In the last case every cocycle f into F_v is a coboundary. Write
2f as the coboundary of a point x in M. Lift x to y in F with 2y=x.
Subtracting the coboundary of y leaves a cocycle into M, hence another
coboundary. Thus the sum cocycle satisfies the target Kummer condition.
In Lean the cocycle calculation is algebraic. Galois cochains in the
application are continuous. At a fixed local group all continuous
cochains involved can also be treated on a common finite quotient
through which the actions and cochains factor. Vanishing for cocycles
on that quotient follows by inflation and surjectivity onto it.
[pcc:unverified]

## Pairing and audit boundary

Apply [Morgan–Smith, Theorem 1.3(ii)](https://arxiv.org/pdf/2103.08530#page=5)
to the three projections and to the sum, now a morphism respecting
the local conditions. Fix the first Selmer argument. For the pullback
pairing in its second variable, the three projections insert the dual
argument y into individual coordinates. The sum inserts (y,y,y).
Additivity gives the displayed identity. With a=x+k, b=x+h, c=x,
the second difference in h,k vanishes. This supplies the type low 2
required by Family.affine in [SelmerComparison.lean](../selmer-comparison/SelmerComparison.lean).
Instantiation of that family on Galois cohomology remains outside Lean.

All names in [Affine.lean](Affine.lean) are in EllipticRank.Affine.
The [audit](verification.log) includes eight theorems and five definitions.

| Declarations | Checked statement or role |
|---|---|
| sign, cancelPair, signs | Signed sum on an equal-double fiber of an exponent-four group. |
| equiv, equivariant, quotient | Compatibility with the action and the quotient under Twists. |
| coc, bd, vanishFour | Cocycle and coboundary definitions and the reduction under Vanish. |
| preserves, localSum | Preservation for a common additive predicate or the vanishing case in Place. |
| triple, affine | The identity and zero second differences from Natural. |

Natural assumes additivity, the projection identities and the naturality
rule for a sum satisfying the three morphism checks. Place assumes the
local alternatives. The code does not construct Selmer categories or
verify the arithmetic hypotheses above. Affine first variation alone
places no uniform bound on the surviving rational image. [pcc:unverified]

## Independent finite controls

[The C test](controls.c) uses two copies of (Z/4)². Frobenius acts by
(x,y) ↦ (−y,x−y) on both. The inertia generator exchanges the copies
with either scalar sign. For C₃ × C₂ it tests the order and commutation
relations on every pair of cocycle generator values. Both choices
give 256 cocycles, equal to the separately enumerated coboundaries.
All 524,288 signed triples with equal doubles pass the sum check.
Reversing the target sign fails 491,520 times. This finite example
does not certify the local Galois hypotheses. [pcc:unverified]

    sha256sum -c SHA256SUMS
    exp build -- env LEAN_NUM_THREADS=4 bash verify.sh /path/to/mathlib4 | diff -u verification.log -
