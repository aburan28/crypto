# Non-split V4--Segre exponent candidate

Status: candidate theorem synthesis pending independent external review,
2026-12-04.  The cover geometry is partly prior art, the exponent deduction
uses Diem's published plane-model algorithm, and no infinite hard-prime source
family is proved.  Consequently the novelty, hard-family, end-to-end, and goal
gates remain false.

## Construction

Let `p` be odd, let `nu` be a nonsquare in `F_p`, put
`K=F_p(theta)` with `theta^2=nu`, and fix `g` in `{3,4}`.  Set `b=g+1`.
Choose coprime degree-`b` binary forms `A,B` over `F_p` on the open where `B`
and `A^2-4 nu B^2` are geometrically squarefree of their expected degrees.
Define

```text
C_+/K: y^2 = B(A+2 theta B)
```

and compactify

```text
X/F_p: B(x)(t^4+nu)-A(x)t^2=0
```

as a bidegree-`(4,b)` curve in `P^1_t x P^1_x`.  The stated open conditions
make `X` smooth and geometrically integral.  Hence

```text
genus(X)=(4-1)(b-1)=3g.
```

Over `K`, the maps

```text
a:t |-> -t,  b:t |-> theta/t,  c:t |-> -theta/t
```

form a `V_4`; Frobenius fixes `a` and swaps `b,c`.  The three quotients are

```text
C_+: y^2=B(A+2 theta B),
C_-: y^2=B(A-2 theta B),
D/F_p: y^2=A^2-4 nu B^2,
```

all of genus `g`.  Character idempotents, or pull-push on the three quotient
maps, give an `F_p`-rational isogeny

```text
Res_(K/F_p) J(C_+) x J(D)  -->  J(X)
```

of degree `2^(3g)`, hence with 2-primary kernel.  On affine points the three
quotient maps can be written

```text
pi_+(x,t)=(x,B(x)(t+theta/t)),
pi_-(x,t)=(x,B(x)(t-theta/t)),
pi_D(x,t)=(x,2B(x)t^2-A(x)).
```

For a degree-zero divisor class `P` on `C_+`, the descended transport is

```text
T(P)=pi_+^*P + pi_-^*(P^sigma) in J(X)(F_p),
Nm_(pi_+)(T(P))=2P.
```

Thus it is injective on every odd-prime source subgroup and preserves the
discrete logarithm.  Isogeny invariance of the Weil polynomial also gives the
exact order identity

```text
#J(X)(F_p)=#J(C_+)(F_(p^2)) * #J(D)(F_p).
```

The extra `J(D)(F_p)` factor has order only `p^(g+o(1))`, below a requested
source prime `r=p^(2g-o(1))`.  Diem's full class-group algorithm does not
require this extra factor to be removed.

## Low-degree plane model

The restriction of `O(1,1)` to `X` is an `F_p`-rational complete series

```text
g^3_(g+5).
```

It is the restriction of the Segre embedding, so it embeds `X`.  One can make
the projection center explicit by taking `B(X,Z)=Z B_0(X,Z)` and choosing the
remaining coefficients in the same smooth open.  Then
`P=([1:0],[1:0])` is rational and projection from `P` gives

```text
B_0(Y_1,Y_2)(Y_0^4+nu Y_2^4)
  - A(Y_1,Y_2)Y_0^2Y_2 = 0.
```

More generally, Weil supplies a rational smooth point for all sufficiently
large `p`.  Projection from such a point is birational: a line through `P`
not lying on the Segre quadric has only one further quadric intersection,
while the two ruling lines through `P` create only finitely many
identifications.  The resulting plane model has

```text
degree d=g+4,       residual parameter c=d-2=g+2.
```

For `p>d` the model is reflexive.  The special coefficient constraint thus
produces a much lower plane degree than a generic genus-`3g` model.

## Conditional exponent ledger

Diem's 2012 randomized plane-model theorem accepts arbitrary `a,b` with
`b in <a>` once the exact class-group order is supplied; it does not require
the whole class group to be cyclic.  The order above is theoretically
computable in `log(p)^O_g(1)` time by fixed-genus point counting.  Target
arithmetic, construction, and the explicit quotient/normalization maps have
the same fixed-genus bit complexity.  Applying the theorem to the degree-`d`
plane model gives total expected time

```text
p^(2-2/(d-2)+o(1)) = p^(2-2/(g+2)+o(1)).
```

Writing the source-field cardinality as `Q=p^2`, this is

```text
Q^((g+1)/(g+2)+o(1)).
```

| source genus | candidate exponent | classical quadratic-restriction control | gap |
| ---: | ---: | ---: | ---: |
| 3 | `4/5` | `5/6` | `1/30` |
| 4 | `5/6` | `7/8` | `1/24` |

Put `alpha=(g+1)/(g+2)`.  The factor base has size
`p^(alpha+o(1))=Q^(alpha/2+o(1))`, while the total one-shot cost is
`p^(2 alpha+o(1))=Q^(alpha+o(1))`.  Diem's staged tree/storage bound is

```text
p^(1-alpha/(3g)+o(1)),
```

namely `Q^(41/90+o(1))` for `g=3` and `Q^(67/144+o(1))` for `g=4`.
Diem's theorem includes the randomized potential-generator, staged tree,
relation generation, sparse linear algebra, and the input individual
logarithm.  This note therefore makes no stronger standalone online
individual-log claim.

## Prior-art and acceptance boundary

The generalized Howe/Kani--Rosen decomposition is standard.  In genus three,
Iijima--Momose--Chao, ePrint 2009/613 (2013 revision), already contain the
quadratic-source/genus-nine row `(n,d,g_0,e,S)=(2,2,3,3,12)`; specializing
their factors to `h_1=B` and `h_2=A+2 theta B` recovers this cover in
substance.  The genus-four case is the standard generalized-Howe continuation.
Diem's plane algorithm is also prior art.  The audit found no source that
states this `O_X(1,1)` projection, degree-`g+4` plane model, or the two
displayed exponents, but an absence search is not a novelty proof.  Any
possible novelty is therefore only the synthesis of

1. this special coefficient subfamily,
2. its `g^3_(g+5)` Segre series and degree-`g+4` plane projection, and
3. the resulting published-algorithm exponent.

That synthesis has not received external novelty or theorem review.

More importantly, no theorem proves infinitely many members for which

```text
#J(C_+)(F_(p^2)) = r * p^o(1),    r prime,    r=p^(2g-o(1)).
```

This obstruction is specific to curves, not merely to finding a suitable
group order.  The prescribed-order theorem of van Bommel--Costa--Li--Poonen--
Smith, combined with Baker--Harman--Pintz short prime gaps, produces ordinary
abelian varieties of order `r` or `2r` with `r=Q^(g-o(1))`; in dimension
three, Howe's theorem also supplies a principally polarized member.  That
does not force a Jacobian, a trivial Serre twist, or this special cover.  The
V4 source has the much stronger coefficient constraint

```text
gcd(f,f^sigma)=B of degree g+1,
Im(f/B) proportional to B,
```

not merely rational 2-torsion.  A sufficient missing result would be a
vertical Koblitz theorem for this exact `(A,B)` family: inverse-polylogarithmic
sampling density, a known `Q^o(1)` cofactor, a prime remaining factor, and an
absolutely simple Weil polynomial for infinitely many fields.  The last
condition excludes a geometrically split easy source; near-full prime order
alone only rules out decomposition over the base field.  No such theorem is
known.

The Rust evidence replays the exact genus-three/four ledgers and bounded
`F_11` quotient identities.  A separate fixed `F_(11^2)` control recovers an
independently committed genus-three source DLP with Cantor arithmetic and
BSGS, then enumerates the two point-level quotient fibres and verifies that
their four-point positive support is Frobenius invariant on `X`.  It does not
construct arbitrary degree-zero pullbacks, execute target-Jacobian arithmetic,
run Diem's staged collector/linear algebra/individual logarithm, or measure
varying-field scaling.  Until those items, external review, and the hard-prime
theorem exist, this is an exponent-moving candidate synthesis, not the
requested breakthrough.
