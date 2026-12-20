# Ordinary class group tests of degree six and twelve

**Arithmetic argument for review.** Start with any elliptic curve over
ℚ. Choose the representative E in its rational isogeny class below.
Put b = dim E(ℚ)[2], t = dim E(ℚ₂)[2] over the binary field, and
c(F) = dim Cl(F)[2] for the ordinary ideal class group. Let S be the
full 2-Selmer group of E and r the rational rank of the original curve.
The construction gives two auxiliary fields with

    [F:ℚ] ≤ 6,    r+b ≤ dim S ≤ c(F)+t,
    [D:ℚ] ≤ 12,   r+b ≤ dim S ≤ c(D).

If b=1 the degrees are at most four and eight. For t=0 the first
field already has no loss. If b=t the first bound on rank is c(F).
The choices use local arithmetic and weak approximation. They require
no Mordell–Weil basis or finiteness of Sha. No priority claim is made.
[pcc:unverified]

## A single field for the descent coordinates

When all three roots a < b₀ < c of the cubic are rational, translate
the middle root to zero. Write the resulting equation as
y² = x³ + Ax² + Bx. Here B=(b₀−a)(b₀−c)<0. Quotient by (0,0).
The quotient has coefficients −2A and A²−4B in this form, and the
remaining quadratic has discriminant 16B < 0. Thus this quotient
has just one nonzero rational point of order two. Use it as E.
In every other case retain the original curve. Rational isogeny
preserves rank by the dual isogeny identity.

Write E in monic cubic form. Its root algebra is a cubic field L or
ℚ × L with L quadratic. By [cubic algebra descent](https://intlpress.com/api/bgcloud-front/resource/pdf/volume/1806601872339267586-1806601872339267586-d977787ae6f21177d2be4babf8289aad.pdf#page=4),
H¹(ℚ,E[2]) is the square-norm kernel on squareclasses of this
algebra. Projection to L is injective since the missing rational
coordinate is determined by the norm. Equivalently E[2] is the
even-sum submodule of the three permutation coordinates, split
off by the diagonal. Use Shapiro and Kummer. The point map is
x−θ at a nonzero coordinate, with θ the corresponding root.

View S as quadratic characters of L. Their odd ramification is
confined to places over a finite set U. One can take all odd bad
primes and odd primes of nonintegrality or discriminant of the
chosen equation. Outside U the good reduction Kummer condition
is unramified and the root algebra is unramified. At 2 all restrictions
factor through the local Kummer space V = E(ℚ₂)/2E(ℚ₂) of dimension
1+t by the open subgroup isomorphic to ℤ₂ and the finite torsion
subgroup. This is a space of local squareclass tuples at w | 2.
See [Silverman, Chapters III, VII and X](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf)
for the elliptic curve inputs.

## One quadratic extension over L

Choose a nonzero v in V. Prescribe α in L as follows.

* At each w | 2 prescribe the squareclass of the corresponding
  coordinate of v, allowing the trivial class.
* At every place over U prescribe valuation one. Require α negative
  at every real embedding.
* At a further odd place of L outside U prescribe valuation one.

Weak approximation applies because these local conditions are open.
Take F = L(√α). The last place ensures that the nonzero character
cutting out F is ramified there and hence outside S. The kernel of
restriction on quadratic characters is spanned by that character.
Thus restriction is injective on S. At odd places over U every
quadratic character becomes unramified after this ramified quadratic
extension. Indeed its valuation becomes even and a unit defines a
split or unramified extension in odd residue characteristic. Previously
unramified characters stay unramified under arbitrary base change.
All real places become complex.

The remaining inertia map at 2 factors through V and kills v, so
costs at most t dimensions. Its kernel on S injects into the
everywhere unramified quadratic characters of F. By
[ordinary class field theory](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)
these have dimension c(F). Kummer gives the lower inequality r+b.
[pcc:unverified]

## Two quadratic extensions over L

For t ≤ 1 prescribe the coordinates of a basis of V at the dyadic
places using α and β, filling any missing slot by one. For t=2
the cubic splits over ℚ₂, so every L_w above two equals ℚ₂.
Prescribe −1 and 2 there instead. Together with 5 these span
ℚ₂ squareclasses and √5 gives the unramified quadratic extension
by the polynomial X²−X−1. Hence every quadratic character becomes
unramified over the local compositum. This works separately at
every dyadic place even though V can have dimension three.

Keep the conditions on α over U and at infinity. Use two new odd
places with valuation pairs (1,0) and (0,1) for (α,β). The three
nontrivial quadratic subextensions of D = L(√α,√β) each ramify
at a new place, ensuring injectivity on S. All restricted classes
are now unramified, giving the second inequality. [pcc:unverified]

## An exact sextic test

Take E given by y² = x³+x+9, θ³+θ+9=0 and F = ℚ(√(7θ)).
The cubic has no root modulo two and discriminant −7·313.
Here b=t=0. The radical α=7θ is negative at the unique real
embedding and has negative norm. It cannot represent a Selmer
class, so restriction is injective without an extra witness prime.

At odd primes every Selmer coordinate has even valuation. To see
this directly for a local point with nonintegral x, its valuation
is even by the equation and θ is integral. For integral x, away
from the discriminant at most one prime can divide x−θ and it
has residue degree one. At a discriminant prime the same holds
because the simple and repeated roots are distinct and the cubic
order is maximal by squarefreeness of the discriminant. The norm
is a square, forcing even valuation there too. Points at roots or
infinity follow by local constancy of Kummer and approximation by
other local points.

At two the extension generated by θ is unramified cubic. The
coordinate −θ of (0,3) is nonsquare. Otherwise its seventh power
would be a square of a unit congruent to one modulo two, hence
one modulo four. Instead

    (−θ)^7 = −18θ² − 80θ + 9 ≡ 1 + 2θ² mod 4.

It therefore spans the one-dimensional local Kummer image.
Since −7 is a square in ℚ₂, adjoining √(7θ) kills this image.
The absolute polynomial is X⁶+49X²+3087. [field.gp](field.gp)
uses [PARI bnfcertify](https://pari.math.u-bordeaux.fr/dochtml/html/General_number_fields.html#bnfcertify)
to certify Cl(F) ≅ ℤ/4 × ℤ/4. Thus r ≤ 2. At the primes θ ≡ 4,6
modulo eleven the squareclass signatures of (0,3) and (8,23)
are (1,0) and (0,1), so r ≥ 2 as b=0. This gives rank exactly two
without using the separate GP rank comparison. [pcc:unverified]

## What is still missing

Even fixing E, the permitted fields can have unbounded c(F).
Choose arbitrarily many distinct odd rational primes completely
split in L away from all constraints, and make α have valuation
one at every place above each. The corresponding positive rational
prime squareclasses are independent in L by valuations and remain
independent in F by the extra witness place. They are unramified
there at odd places by the same even valuation argument. Choose
the primes 1 modulo eight by splitting also in the eighth cyclotomic
field to obtain trivial dyadic coordinates. They give independent
ordinary class characters by Chebotarev and class field theory.
The span of these h characters intersects the restricted Selmer
image trivially. Indeed a relation upstairs descends to one up to
the class of α. The witness place excludes α, then valuations at
the h new primes force every coefficient to vanish. In this construction
one can therefore sharpen the first estimate to dim S + h ≤ c(F)+t.
A uniform estimate would need better control of the chosen fields
or of the subspace coming from points. Uniform rank over ℚ remains
open. [pcc:unverified]

## Formal scope

[Sextic.lean](Sextic.lean) and the [audit](verification.log) cover
ten names under `EllipticRank.Sextic`.

| Names | Scope |
| --- | --- |
| F, oneLine, allLines | Binary field and dimension implications under Kummer size, local dimension and injection hypotheses as applicable |
| middle | Sign of the middle-root product |
| points, cubic, seventh, sextic, signs, fourth | Point equations, mod-two cubic, polynomial reductions, mod-eleven signs and square identity |

The isogeny, descent, local field and class group arguments remain
outside Lean. [controls.py](controls.py) enumerates 64 residues,
rejects a changed dyadic multiplier and checks the point signatures.

```sh
sha256sum -c SHA256SUMS
exp build -- env LEAN_NUM_THREADS=4 bash verify.sh "$MATHLIB" | diff -u verification.log -
```
