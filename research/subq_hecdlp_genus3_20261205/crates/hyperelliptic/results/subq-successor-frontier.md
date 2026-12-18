# Successor audit: the dimension cap and the remaining sub-`Q` frontier

Status: **one exponent-moving candidate synthesis, not an accepted novel
algorithm**, 2026-12-04.  This successor audit
separates the following theorem and implementation advances from the exponent
claim that they do not prove:

- a non-split `V_4` construction transports every odd-order source DLP into a
  genus-`3g` target with a special degree-`g+4` projected Segre model.  Diem's
  full plane-model theorem yields conditional one-shot costs `Q^(4/5+o(1))`
  and `Q^(5/6+o(1))`; the geometry is largely prior art, while the low-degree
  projection/exponent synthesis awaits external novelty review and an
  infinite hard-prime source family.  A fixed `F_(11^2)` Rust control recovers
  an independently committed source DLP and verifies the Frobenius-invariant
  positive support of its point-level pullback, but does not execute target
  Jacobian arithmetic or Diem's algorithm; and
- a hard-subgroup dimension cap rejects every subpolynomial-kernel decomposition
  into lower-dimensional targets; and
- a proof-carrying arbitrary-precision Rust backend evaluates the normalized
  genus-three/four Riemann--Roch formulas on valid deterministic synthetic
  curve-and-target inputs past the machine-word boundary; a resource-capped
  bridge constructs and hashes the six-variable Jacobian determinant and
  Rabinowitsch equations at a certified 133-bit prime.  A valid deterministic
  target has an explicit nonsingular witness, and a bounded BigUint
  grevlex-to-shape solve completely enumerates its six-variable rational
  fiber.  Independent determinant checks and unique inverse lifts replay all
  seven equations.  A shape-level saturation certificate then computes the
  determinant in the primitive coordinate, removes its gcd-at-infinity
  factor, records the saturation power and extended-Euclid inverse, transforms
  the appended-`z` basis, and proves both ideal containments by replayable
  cofactors.  The fixed 133-bit affine saturated-ideal gate is therefore
  closed; a direct seven-variable Groebner computation, a complete genus-four
  solve, and varying-field grids remain open.  Its `F_169` projection
  separately agrees with the word backend and has three nonsingular
  solutions; and
- a dense finite collector contract selects a kernel without answer
  coefficients, proves its raw combination nonzero, checks `v_r(N)=1`, and
  exhaustively obtains the exact `1/r` restart rate; and
- an internal theorem candidate proves the finite-etale geometry, staged-grid
  bad-locus bound, exact group randomization, and cofactor-projected
  left-kernel extraction for one explicit descended family.  This theorem
  candidate still needs independent external review; and
- an exact mixed-`Q(i)` finite certificate proves principal polarization,
  Rosati-compatible integral action, absolute simplicity, and existential
  hyperelliptic realization for one order-`64r` class over `F_(1993^2)`; a
  bounded Rust verifier obtains complete point counts for a second, fully
  explicit curve over `F_229` from verified sign-orbit representatives,
  reconstructs its Weil polynomial, proves absolute simplicity, and
  verifies its order `64r`.

None of these results establishes a new relation or linear-algebra algorithm.  The
novelty and goal-completion gates remain false.

## Outcome table

| route | strongest audited conclusion | exponent verdict |
| --- | --- | ---: |
| non-split `V_4` Segre cover | `Res J(C) x J(D)` maps to a genus-`3g` target with 2-primary kernel; a special degree-`g+4` plane model feeds Diem's prior-art algorithm; fixed source DLP and point-level pullback support execute | candidate `Q^(4/5)` / `Q^(5/6)`; hard-prime family, target-Jacobian/staged implementation, and external novelty review remain open |
| cyclic triple Prym in genus four | every prime away from 3 is at most `Q^(3+o(1))` | cannot meet the `Q^(4-o(1))` subgroup gate |
| extra-involution `2+2` split | every prime away from the kernel is at most `Q^(2+o(1))` | cannot meet the subgroup gate |
| fixed-level same-dimension genus-three transport | generic audited target is a plane quartic | `Q^(1+o(1))`, not strict sub-`Q` |
| fixed-level same-dimension genus-four transport | best audited bounded-linear-series target has `c=d-r=3` | `Q^(4/3+o(1))` |
| nonbirational low-`c` series on a hyperelliptic source | positive-genus quotients fail subgroup coverage; `g^1_2` fibre rows are principal | no nonzero-target relation rank |
| all rational trigonal pencils on a plane quartic | optimized full / one-LP / two-LP collection: `Q^(4/3)`, `Q^(6/5)`, `Q` | reaches, but does not cross, `Q` |
| full-entropy structured rows | common-recurrence and classical displacement routes fail on uniform models; a precommitted low-treewidth filter loses too many rows; under an additional independent-uniform terminal-support hypothesis, a balanced-separator bound gives linear post-LP treewidth | the terminal-support hypothesis is unproved for curve rows, and the displayed exponents apply only to treewidth-based symbolic LU |
| finite-etale RR polynomial-system enumeration | valid arbitrary-precision genus-three/four targets, a complete fixed 133-bit six-variable shape solve, an ideal-level determinant-saturation certificate with both containments, a complete `F_169` word projection, and a split `F_(19^2)` genus-four witness execute | a direct seven-variable Groebner solve, complete genus-four enumeration, varying grids, and external theorem review remain open |
| prescribed fixed-cofactor threefold | internally proved absolutely simple near-full prime subgroup at the PPAV level on an inert-prime subsequence | external review of the synthesis and hyperelliptic theta-null realization remain open |
| mixed `Q(i)` CM | exact moving-lattice reduction; maximal-order polarization and hyperelliptic realization chain; existential `p=1993` certificate and an explicit `F_229` curve of order `64r` | the required Gaussian prime in a moving non-ideal lattice is unproved; neither finite point is an infinite family or exponent result |
| genus-three elliptic weak cover | order `2r` is incompatible with every Momose--Chao family; infinitely many prime bases have an ordinary non-descending full-`E[2]` ambient class of order `4r`, `r=Q^(3-o(1))` | no theorem makes a compatible trace class meet the weak-cover locus |
| genus-four quadratic restriction | explicit degree-16 hyperelliptic restriction family | prescribed genus-two order classes are not controlled on the branch-overlap locus |
| simple supersingular pairing templates | explicit cyclic orders and embedding degrees 7 / 8 | near-full greatest prime factor is unproved; attack is classical |

## The hard-subgroup dimension cap

Let `A/F_Q` have dimension `g`, and suppose an `F_Q`-rational homomorphism

```text
Phi: A -> product_i B_i
```

has kernel killed by an integer `M=Q^o(1)`.  Let `G` be a subgroup of prime
order `r` with `r` not dividing `M`.  The restriction of `Phi` to `G` is
injective.  Each component map on the prime-order group is either zero or
injective, and at least one component is nonzero.  If that component has
dimension `d_i`, the Weil bound gives

```text
r <= #B_i(F_Q) <= (sqrt(Q)+1)^(2 d_i) = Q^(d_i+o(1)).
```

Consequently a subpolynomial-kernel transport whose largest target factor has
dimension strictly below `g` is incompatible with
`r=Q^(g-o(1))`.  This is a subgroup-coverage obstruction, not merely a
genericity or construction objection.

For the merged cyclic-triple family

```text
H: y^2=f(x^3),
```

the rational transport `J(H) -> E x J(D)` has kernel contained in `J(H)[9]`.
Every prime `r != 3` therefore satisfies

```text
r <= max(#E(F_Q), #J(D)(F_Q)) <= Q^(3+o(1)).
```

The required genus-four `Q^(4-o(1))` prime is impossible on this family.
Even granting every missing Prym, principalization, Serre-descent, and
correspondence construction at exponent zero, the plane-quartic target costs
expected `Q^(1+o(1))`.  The family reaches the boundary and fails the hard
subgroup gate.

The same lemma rejects Kani--Rosen, Richelot, Howe, and other decompositions
whenever their speedup comes from factors of smaller dimension.  It does not
reject a same-dimension isogeny or a pairing target; the latter is evaluated
in the main sub-`Q` audit rather than by this lemma.

## A fixed-cofactor PPAV candidate is enough at the group level

Prime *total* order is stronger than the acceptance target.  A fixed
cofactor is harmless.  Restrict to primes `p congruent to 3, 5, or 6 (mod 7)`,
write the source-field size as `Q=p^2`, and choose

```text
m=2r in [Q^3+Q^(5/2), Q^3+2Q^(5/2)]
```

with `r` prime.  The interval for `r` has length `Theta(Q^(5/2))` around a
quantity `x=Q^3/2`.  Thus its length is `Theta(x^(5/6))`.  The
Baker--Harman--Pintz prime-gap exponent is `0.525<5/6`, so the interval
contains a prime for every sufficiently large selected `p`.  Dirichlet's
theorem supplies infinitely many such base primes.  This statement is not
quantified over arbitrary large prime powers `Q`.

Feeding `m` to Theorem 1.7 and Remark 1.11 of the prescribed-order theorem
gives an ordinary three-dimensional abelian variety of order `2r`.  The
remaining candidate chain is:

1. An `F_Q`-isogeny decomposition would factor `2r`.  For large `Q`, every
   positive-dimensional factor has order greater than two by the Weil lower
   bound.  At most one factor can contain `r`, so no decomposition exists.
   This proves `F_Q`-simplicity, not absolute simplicity.
2. Howe--Zhu's published criterion makes absolute simplicity unconditional
   on this residue-class subsequence.  If `d` is the first splitting degree,
   either the Frobenius polynomial is in `Z[T^d]`, where ordinarity forces
   `d=3`, or the Frobenius field is `L(zeta_d)` for a quadratic field `L`.
   The first case has order within `O(Q^(3/2))` of `Q^3+1`, missing the
   selected `Q^(5/2)` offset.  In the second case relative cyclotomic norms
   exclude `d=9,14,18`; the surviving `d=7` case has
   `L=Q(sqrt(-7))`.  The selected residues make `p` inert in `L`, whereas an
   elliptic factor with that Frobenius field would then be supersingular.
   This contradicts ordinarity, so the selected isogeny class is absolutely
   simple.
3. Howe's Theorem 1.2 supplies a principally polarized member of the same
   isogeny class, preserving order, ordinarity, and absolute simplicity.
4. Since `2r` is squarefree, the finite abelian group of rational points is
   cyclic and has a unique subgroup of order `r=Q^(3-o(1))`.

For the reciprocal Weil polynomial

```text
P(T)=T^6+sT^5+tT^4+uT^3+QtT^2+Q^2sT+Q^3,
```

odd `Q` gives `P(1) congruent to 2+2s+2t+u congruent to u (mod 2)`, hence
`P(1)=2r` forces `u` even.
This removes only Costa et al.'s proved `t`-even / `u`-odd obstruction; it
does not establish Jacobian realization.  In particular, it does **not**
prove that the PPAV is a hyperelliptic Jacobian.  Absolute simplicity makes
the three-dimensional PPAV geometrically indecomposable, placing it in the
geometric genus-three Jacobian locus by Oort--Ueno.  Serre descent gives a
genus-three curve over `F_Q` only after a possible `[-1]` twist; a
hyperelliptic Jacobian has trivial sign, while a nonhyperelliptic plane
quartic selects exactly one of the two signs.  The choice matters here.

Indeed, the other twist has order `P(-1)`.  If its near-full prime `r`
survived, Weil bounds would force `P(-1)=2r=P(1)` for all large `Q`.  Comparing
the reciprocal coefficients gives

```text
(Q^2+1)s+u=0.
```

Since `|u|<=20 Q^(3/2)`, large `Q` forces `s=u=0`, and then

```text
P(T)=(T^2+Q)(T^4+(t-Q)T^2+Q^2).
```

Distinct factors contradict `F_Q`-simplicity; the coincident case `t=3Q` is
the elliptic-power polynomial `(T^2+Q)^3` and also contradicts absolute
simplicity.  Thus `r` does not survive on the opposite twist.  Rational
hyperelliptic realization is an essential subgroup gate, not a cosmetic
model conversion.

Geometrically, the missing condition is theta-null control: in odd
characteristic an indecomposable PPAV threefold is hyperelliptic exactly on
the codimension-one singular-theta / vanishing-even-theta-null divisor.
Howe's theorem supplies a principal polarization but does not place it on
that divisor.  The parity calculation above removes only the known mod-two
obstruction; one rational nonzero two-torsion point does not provide an
effective even theta characteristic.  Fixed-degree Hecke correspondences do
not force a repair because the preimage of the hyperelliptic divisor remains
proper.

The 2025 Borodin--May work gives necessary and conjectural asymptotic
obstructions, not sufficiency on this thin exact-order slice.  Even a global
`o(Q^3)` exceptional set could contain all `O(Q^3/log Q)` prime-order
candidates.  The sharp missing theorem is to find, for infinitely many of the
selected `Q=p^2` classes above, an `F_Q`-rational principal polarization on
the hyperelliptic theta-null divisor and construct its model in strict
sub-`Q` work.  The absolute-simplicity repair is internally theorem-level,
but the result remains only PPAV-level and the new synthesis still needs
independent external review.

## Restriction families move the hard-order blocker into geometry

Two restriction constructions sharpen the hard-family boundary.  They do not
yet close it.

For genus three, the Momose--Chao weak-cover construction gives explicit
hyperelliptic curves whose Jacobians are isogenous to
`Res_(F_(Q^3)/F_Q) E` for special non-descending elliptic curves
`E/F_(Q^3)`.  Therefore

```text
#J(C)(F_Q)=#E(F_(Q^3)).
```

The previously recorded cofactor-two ambient theorem is arithmetically
irrelevant to this locus.  Every elliptic target in Momose--Chao Theorem 1,
under its isogeny condition, has order divisible by four over `F_(Q^3)`.
Type I/II are twisted Legendre curves and have full rational `E[2]`.  In the
degree-eight family, linear or split `g` gives the same conclusion.  If
quadratic `g` is irreducible, the original elliptic curve has one rational
two-torsion point `T`; after sending a branch point `a` to infinity, the model
is

```text
y^2=x(x^2+A x+B).
```

Up to a harmless square scaling,

```text
B = g(a)^(Q-1)/(a^Q-a)^2.
```

Thus `B` is a square.  The other quadratic factor remains irreducible over the
odd-degree extension, so the finite-field halving criterion gives a rational
half of `T`.  Hence `4` divides the order in this stratum too.  An order `2r`
with odd prime `r` cannot intersect any of these weak-cover families.

There is an unconditional order-compatible cofactor-four replacement.  On a
fixed-ratio interval `m in [M,cM]`, with `1<c<2^(1/3)` (or after partitioning
`[M,2M]` into a constant number of output-dyadic blocks), restrict to prime
`Q=4m+3` and put

```text
G(m)=((4m+3)^3-3)/4=16m^3+36m^2+27m+6.
```

This integer function has Bazzanella type three.  At `theta=1/2`, the same
`mu<=3/4`, `eta<=1/4` bounds leave only
`O(M^(3/4+3epsilon))` exceptional `m`; choose `epsilon<1/30`, which also
meets the short-interval hypothesis.  The prime number theorem in the
progression `3 mod 4` supplies `Theta(M/log M)` prime values of `Q`.  For
infinitely many such `Q`, the
interval `[G(m),G(m)+M^(3/2)]` therefore contains
`Theta(M^(3/2)/log M)` primes `r`.  Writing `r=G(m)+s` gives

```text
4r-(Q^3+1)=4s-4,
```

which lies strictly inside the elliptic Hasse interval over `F_(Q^3)`, and
`r=Q^(3-o(1))`.  Traces divisible by `Q` and cubic base-change traces remove
only `O(Q^(1/2))` candidates, leaving an ordinary non-descending Waterhouse
class of order `4r`.

The ambient class can also be chosen with full rational two-torsion.  If `pi`
is Frobenius and `t=Q^3+1-4r`, then `alpha=(pi-1)/2` satisfies

```text
alpha^2-((t-2)/2) alpha+r=0.
```

Waterhouse Theorem 7.4 realizes the ordinary order `Z[alpha]` as an
endomorphism ring in the class; `pi=1+2alpha` then fixes all of `E[2]`.
This proves only a compatible ambient class.  No trace-intersection theorem
places it in the Type-I/II or degree-eight weak-cover locus, and no strict
sub-`Q` construction algorithm follows.  Also, the exact
`Q^2-2Q+3` count belongs to the restricted degree-eight model count, not to
that many independent trace opportunities; the Type-I/II `Theta(Q^2)`
lambda locus is separate.

For genus four, let `k=F_Q`, `K=F_(Q^2)`, choose a nonsquare `nu in k` and
`a^2=nu`, and take a squarefree monic quintic `f in k[x]`.  For

```text
C/K: y^2=f(x)(x-a),
```

the normalized fibre product with its conjugate descends to the explicit
hyperelliptic curve

```text
X/k: Y^2=(2t)^5 f((t^2+nu)/(2t)).
```

The Bruin--Kulkarni branch-overlap construction gives a degree-16
`k`-isogeny

```text
J(X) -> Res_(K/k) J(C),
```

so odd hard subgroups transport and `#J(X)(k)=#J(C)(K)`.  Irreducible `f`
removes rational two-torsion.  Prescribed-order theorems and the genus-two
isogeny-class classification provide ambient prime-order abelian surfaces
over `K`, but do not put a prescribed class on this codimension-two
branch-overlap locus.  In the explicit family, a near-full prime factor is
again a Koblitz-type assertion.  The missing theorem is

```text
P^+(#J_(y^2=f(x)(x-sqrt(nu)))(F_(Q^2)))=Q^(4-o(1))
```

for infinitely many allowed triples `(Q,f,nu)`.

## The mixed-`Z[i]` route reduces exactly to a moving skew-lattice prime theorem

This subsection separates proved algebraic geometry from the missing analytic
input.  The explicit PEL-shaped family

```text
y^2=x(x^2-a)(x^2-b)(x^2-c)
```

has `tau(x,y)=(-x,i y)` and `tau^2` equal to the hyperelliptic involution.
For its unitary Frobenius description, let `p=A^2+B^2` be a prime
congruent to one modulo four, choose
`z=A+B*i` with `N(z)=p`, and put

```text
R(T)=T^3+c T^2+z conjugate(c) T+p z,       c in Z[i].
P(T)=R(T) conjugate(R(T)).
```

If the roots of `R` all have absolute value `sqrt(p)`, then `P` is an integral
degree-six `p`-Weil polynomial and

```text
#A(F_p)=P(1)=N(lambda),
lambda=1+p z+c+z conjugate(c).
```

These formulas are forced for any such Gaussian cubic: if its coefficients
are `c1,c2,c3`, then

```text
N(c3)=p^3,       c2=(c3/p) conjugate(c1),       N(c3/p)=p.
```

The real-linear map controlling the available orders is

```text
L_z(c)=c+z conjugate(c),
M_z=[[1+A, B], [B, 1-A]],       det(M_z)=1-p.
```

Its Smith form is exactly

```text
diag(d,(p-1)/d),       d=gcd(1+A,B,1-A) in {1,2}.
```

Thus `lambda` lies in the affine rank-two lattice
`1+p z+image(L_z)` of index `p-1`; this is generally not a Gaussian ideal or
ray class.  When `d=1`, membership is the single coordinate congruence

```text
B*Re(lambda-1-p z)-(1+A)*Im(lambda-1-p z)=0 mod (p-1).
```

After scaling by `sqrt(p)`, the Weil-admissible `c` fill a rotated `SU(3)`
trace deltoid of nonzero area, hence contain `Theta(p)` Gaussian integers.
The singular values of `L_z` are `sqrt(p)+1` and `sqrt(p)-1`.  Consequently
`lambda` occupies a region with axes `Theta(p)` around a center of modulus
`p^(3/2)`: its norm interval has length `Theta(p^(5/2))` and its angular
width is `Theta(p^(-1/2))`.  With `X=p^3`, the exponents are respectively
`X^(5/6)`, `X^(-1/6)`, and lattice index `X^(1/3)`.

The elementary bad loci are lower order.  Reducibility over `Q(i)` forces a
Gaussian integer root of norm `p` and removes only `O(sqrt(p))` values of
`c`; `Re(c)=0` removes `O(sqrt(p))` more.  In the selected mixed valuation
branch, divisibility of the middle Weil coefficient by `p` is equivalent,
up to the chosen conjugate orientation, to one Gaussian factor of `p`
dividing `c`, which removes `O(1)` deltoid points.  Thus a prime theorem with
a main term of order `p/log p` would leave ordinary, irreducible, absolutely
simple classes.  Allowing `N(lambda)=h r` with `h=p^o(1)` and `r` prime only
unions `p^o(1)` transformed cosets; their effective index remains
`p^(1-o(1))`.

The exact missing input is therefore a Gaussian prime, or a Gaussian prime
times a `p^o(1)` Gaussian factor, in this **moving translated non-ideal
lattice** intersected with the moving short annular sector.  No cited theorem
proves this.  Khale--O'Kuhn--Panidapu--Sun--Zhang cover the interval and
sector alone because `1/6<1/5`, but their Bombieri--Vinogradov hypothesis is

```text
2 theta+max(delta,delta') < 1/5.
```

Even the optimistic, inapplicable replacement of the skew lattice by a
standard modulus assigns index exponent `theta=1/3` and misses the bound by
a wide margin (the theorem would require `theta<1/60`).  More fundamentally,
their progressions are norm/Hecke conditions, not the coordinate congruence
above.  Koukoulopoulos's almost-all short-progressions result does not control
this sparse coupled sequence of modulus, center, and sector, and Merikoski's
Gaussian-primes-in-sparse-sets theorem does not impose this simultaneous
moving sector and coordinate lattice.  This comparison is only a boundary
audit, not an application of any of those theorems.

Conditional on such a prime output, the following internal existence-chain
synthesis remains pending external review.  Irreducibility makes `K=Q(pi)` a
degree-six CM field containing
`Q(i)`.  Howe's maximal-order Deligne-module theorem and the surjectivity of
the class-group norm in odd dimension give a principally polarized member
with endomorphism ring `O_K`; hence integral `i` is present.  Rosati restricts
to complex conjugation, so `i^dagger=-i` and `i` preserves the polarization.
For an ordinary simple threefold in odd characteristic, the only
non-absolutely-simple polynomial has shape `T^6+a T^3+p^3`; a nonzero
`T^5` coefficient excludes it.  Oort--Ueno then gives a smooth geometric
genus-three Jacobian.  Strong Torelli forces it to be hyperelliptic, since an
automorphism whose square induces `[-1]` cannot act on a nonhyperelliptic
canonical plane quartic.  In the hyperelliptic case `[-1]` is induced by the
hyperelliptic involution, so the Torelli descent datum lifts and the Serre
sign obstruction vanishes.  If every cited hypothesis and descent step
survives external review, this would prove same-field hyperelliptic existence;
it does not provide or cost an equation-reconstruction algorithm.

There is now a finite explicit control:

```text
C/F_229: y^2=x(x^2-1)(x^2-2)(x^2-5).
```

Direct counts over the first three extensions are `218`, `52768`, and
`12007442`.  Newton identities give

```text
P(T)=T^6-12T^5+235T^4-2760T^3
     +53815T^2-629292T+12008989,
P(1)=11430976=64*178609,
```

where `178609` is prime.  The Rust verifier exhausts the square tables and one
representative of every verified `{x,-x}` orbit in all three displayed
extension fields, recomputes the Newton identities, checks the
Gaussian cubic factorization, and proves irreducibility modulo 11.  It does
not use the ordinary-threefold shape shortcut for absolute simplicity.
Instead, any root-of-unity ratio has order `n` with `phi(n)<=36`, hence
`n<=2592`; the verifier enumerates all 72 such orders and proves that each
transformed roots-to-`n`th-powers polynomial is squarefree modulo 1009.  Thus
no two Frobenius roots have a root-of-unity ratio, so the displayed Jacobian
is absolutely simple.  It has a unique order-`178609` Sylow subgroup, reached
by cofactor multiplication by 64 with no transport.  This one finite curve
executes no DLP and proves no infinite hard family, asymptotic prime theorem,
exponent improvement, or novelty.

The fixed mixed-Gaussian instance at `p=1993` now closes the finite geometric
side of this route.  For its real cubic field,

```text
disc(F)=121093254713=31*10103*386641,
O_K=O_F[i],
Re(pi)=(-1577,-2,0),  Im(pi)=(-254,4,-2).
```

An exact generator `d` of `D_F` has signs `[-,+,-]`; the canonical type has
the same signs, and `xi=i/(2d)` generates the CM codifferent.  The integral
alternating trace matrix is unimodular and its Frobenius satisfies
`M^T E M=qE`; Rust derives the identity from `pi*conjugate(pi)=q` and the
trace form, while PARI/GP explicitly multiplies the full matrices.  Thus
Deligne--Howe gives a principal polarization over
`F_(1993^2)` with Rosati `i -> -i`.  The normal closure is `S_3 x C_2` with
only `mu_4`, while exact gcd tests exclude the three nontrivial `mu_4` root
ratios.  Thus the threefold is absolutely simple.  Oort--Ueno makes the PPAV
a geometric Jacobian, absolute simplicity makes its curve smooth, and strong
Torelli applied to the polarized order-four action forces that curve to be
hyperelliptic.  Hyperelliptic Serre descent then realizes it over the base
field.

The checked [PARI/GP replay](../scripts/verify_mixed_cm_polarization.gp)
constructs no equation.  More importantly, the quotient order as the free
coefficient varies is still an irreducible positive quadratic, but fixed `p`
has only a finite Weil-admissible coefficient window.  Infinitude therefore
requires a uniform simultaneous Gaussian-prime/short-window quadratic-prime
theorem, plus varying polarization and model certificates.  The November
2026 correction to Bergstrom--Karemaker--Marseglia's Proposition 3.27 removes
an arbitrary-duality assertion from the literature; this certificate avoids
it by checking the trace pairing and Frobenius similitude directly.  The
result is one finite realization, not a family theorem or an exponent
improvement.

## Fixed-base extension has an unconditional exponent cap

Let `A/F_(q0)` be fixed of dimension `g`, let `Q=q0^n`, and write `n=a*b`
with `b>=2`.  Field inclusion gives

```text
#A(F_(q0^a)) divides #A(F_Q).
```

The Weil bounds give

```text
#A(F_(q0^a))=Q^(g/b+o(1)),
#A(F_Q)/#A(F_(q0^a))=Q^(g*(1-1/b)+o(1)).
```

Every prime divisor of `#A(F_Q)` divides one of these two factors, hence is
at most `Q^(g*(1-1/b)+o(1))`.  In particular, any extension-degree sequence
with a bounded prime divisor has a fixed exponent gap and cannot contain a
prime subgroup of order `Q^(g-o(1))`.

Prime extension degrees avoid that elementary cap but expose the unresolved
number theory exactly.  If `alpha_j` are the Frobenius roots and `n` is
prime, then

```text
#A(F_(q0^n))/#A(F_(q0)) = product_j Phi_n(alpha_j),
```

a cyclotomic norm of size `Q^(g*(1-1/n)+o(1))`.  A hard subgroup requires one
prime factor to consume essentially the whole norm.  Primitive-divisor
theorems do not imply this: even for elliptic curves, Bilu--Hong--Luca prove
only a factor larger than
`n*exp(c*log(n)/log(log(n)))=Q^o(1)`.  Composite degrees whose least prime
factor tends to infinity similarly reduce to near-full greatest-prime-factor
claims for their cyclotomic norm components.  Thus base extension is either
rejected by the cap or reduced to a disclosed open greatest-prime-factor
problem; it is not an unconditional hard-family construction.

## Explicit pairing templates isolate a number-theory blocker

Two explicit hyperelliptic families make every algorithmic stage cheap once a
near-full prime factor is promised.

- Fix primitive `gamma in F_(13^2)^*`.  For an odd prime `m!=7`, put
  `Q=13^(2m)`.  The Rubin--Silverberg genus-three twist

  ```text
  v^2 = 1-4u^7/gamma
  ```

  is `F_Q`-simple (not absolutely simple), with cyclic rational Jacobian and

  ```text
  #J(F_Q)=Phi_14(13^m)=Phi_14(13) Phi_(14m)(13).
  ```

  Cyclicity follows from the Frobenius-polynomial discriminant support at
  `7,13`, together with `13` not dividing the order and 7 occurring only to
  the first power.
  Every prime divisor other than the exceptional factor `7` has embedding
  degree seven with respect to `Q`.  The hard-subgroup gate would follow from
  `P^+(Phi_(14m)(13))=13^(6m-o(m))=Q^(3-o(1))`.
- For an odd prime `n`, put `Q=2^n`.  The fixed genus-four curve

  ```text
  y^2+y=x^9+x^3+x
  ```

  has Weil polynomial `T^8+Q^4`, an `F_Q`-simple but not absolutely simple
  cyclic rational Jacobian, and

  ```text
  #J(F_Q)=Q^4+1=17 Phi_(8n)(2).
  ```

  Here the Weil-polynomial discriminant is supported at two while the group
  order is odd, giving cyclicity.
  Its odd prime divisors have embedding degree eight.  The required statement
  is `P^+(Phi_(8n)(2))=2^(4n-o(n))=Q^(4-o(1))`.

For a promised prime `r`, factoring the displayed order costs `Q^o(1)`,
subgroup construction and Miller evaluation are polylogarithmic.  Perfectness
of the Tate pairing supplies a nondegenerate auxiliary class over the fixed
degree extension, found by random sampling in expected constant attempts.  The
Kleinjung--Wesolowski theorem solves the target DLP in `F_(Q^7)^*` or
`F_(Q^8)^*` in expected `exp(O((log log Q)^2))=Q^o(1)` time.  This would be an
exponent-zero end-to-end attack, but it is the classical Tate/Frey--Rueck
pairing route, not a novel algorithm.

No known greatest-prime-factor theorem supplies either displayed hypothesis.
Zsigmondy gives primitive divisors but only a polynomial lower bound in the
extension index; Stewart's stronger fixed-base bound is still `Q^o(1)`.
Average-over-bases theorems do not apply to the fixed bases 13 and 2.  Thus
these templates isolate explicit geometry, transport, and a target algorithm
but fail the unconditional near-full prime-subgroup gate.  The Rust artifact
executes only fixed pairing controls; it does not instantiate either infinite
family.

## Finite-etale polynomial-system enumeration is polylogarithmic

Work in odd characteristic with the recorded monic odd-degree hyperelliptic
models and dense targets.  For `g` in `{3,4}`, put `n=2g`.  Let

```text
F_T=(F_1,...,F_n)
```

be the coefficient-descended normalized Riemann--Roch quadrics over `F_p`,
and let `Delta_T` be the determinant of their `n x n` Jacobian matrix.  For
an `F_p`-linear form `ell`, consider

```text
I_(T,ell) = <F_1,...,F_n, s Delta_T-1, t-ell(z)>.
```

On the finite-etale locus, `s Delta_T-1` removes every singular solution.
The remaining ideal is radical and zero-dimensional, with at most `2^n`
geometric points.  A uniformly random `ell` separates those points with
probability at least

```text
1 - binomial(2^n,2)/p.
```

For a separating form, the powers of `t` span the quotient algebra.  A
certified grevlex basis, quotient multiplication, shape conversion, and
Frobenius root factorization therefore enumerate all rational good solutions
in expected `log(p)^O_g(1)` bit operations.  The bounds are 64 geometric
solutions in genus three and 256 in genus four.

The normalized chart is not the unresolved part.  Exact pole degree forces
the leading coefficient used for normalization to be nonzero:

- in genus three, `lead(W)=-B_1^2`, so a degree-six affine decomposition has
  `B_1 != 0`;
- in genus four, `lead(W)=C_2^2`, so a degree-eight affine decomposition has
  `C_2 != 0`.

On the open where `W` is squarefree and the discriminant and recorded
resultants are units, the divisor identities

```text
A=BV+UC,       UW=A^2-B^2 f
```

give regular inverse constructions between normalized coefficients and the
relative divisor `W=0, y=-A/B`.

The new Rust path has two coefficient backends.  A recursive Pratt certificate
proves the 133-bit control prime `21*2^128+1`; a `BigUint` backend then verifies
the quadratic nonresidue and compiles all `2g` equations in genera three and
four with coefficients exceeding `u64`.  On `F_169` those equations agree
term-for-term with the word backend.  The word backend additionally constructs
the exact symbolic Jacobian determinant by subset DP and appends
`s Delta_T-1`.  Its independently certified `F_169` enumeration still has
three solutions, and determinant filtering retains the unique split solution.

The genus-four control is no longer a synthetic smoke test.  Over `F_(19^2)`
it verifies the smooth curve `y^2=x^9+x+1-omega`, a dense Mumford target,
`E=(V^2-f)/U`, the norm identity, eight distinct base-field roots of `W`, the
recovered factor points, a nonzero coefficient Jacobian at the witness, and
the augmented saturation equation.  It does not enumerate every solution.
The arbitrary-precision backend now constructs the determinant, compiles
saturation, and completely solves one fixed 133-bit six-variable projection.
It determinant-filters the complete rational fiber and uniquely lifts it to
the committed seven equations.  Its shape-level certificate also computes
the determinant polynomial, gcd-at-infinity saturation, saturation exponent,
extended-Euclid inverse, transformed appended-`z` basis, and bivariate
cofactors proving both ideal containments.  Thus the fixed 133-bit affine
saturated ideal is certified without claiming that a direct seven-variable
Groebner basis was computed.  A direct seven-variable computation, complete
genus-four enumeration, varying-field grid, and external theorem review remain
open.

### Explicit-family finite-etale theorem candidate

The prior conditional geometry has an internal proof candidate on an explicit
finite-type family.  Fix `g` in `{3,4}`, put `d=2g`, `m=2g+1`, take an odd
prime `p`, choose a nonsquare `nu in F_p`, and let `F in F_p[x]` be monic of
degree `m` on the open where `F-omega` and `F+omega` are squarefree.  Put

```text
K=F_p[omega]/(omega^2-nu),
C/K: y^2=F(x)-omega.
```

The descended factor curve `X/F_p` has affine equations, for
`y=a+omega b`,

```text
a^2+nu b^2=F(x),       2ab=-1.
```

Over an algebraic closure its function field is the biquadratic compositum
generated by `y^2=F(x)-omega` and `z^2=F(x)+omega`.  Their roots are disjoint,
and squarefreeness makes every zero and pole of their quotient have odd
valuation.  Thus
`X` is geometrically integral.  For
`A=Res_(K/F_p) J(C)`, the pullbacks to `X` of the `d` invariant
differentials are

```text
x^i dx/y, x^i dx/z,       0<=i<g.
```

They are linearly independent.  A relation with coefficient polynomials
`a(x),b(x)` of degree below `g` would give
`a(x)^2(F(x)+omega)=b(x)^2(F(x)-omega)`, contradicting the nonsquare quotient.
Consequently the tangent images of `X` span `Lie(A)`.  Some `d` tangent lines
form a basis, so the differential of the exact sum map

```text
mu:X^d -> A
```

is invertible at a geometric tuple.  The map is therefore dominant,
generically finite, and generically etale.  Uniformity can be stated over the
finite-type discriminant open

```text
S_g=Spec Z[1/2,nu,nu^(-1),c_0,...,c_(m-1),D^(-1)],
F=x^m+sum_i c_i x^i,
```

with the quadratic-etale cover `omega^2=nu`, where `D` is the descended
product of the discriminants of `F-omega` and `F+omega`.  The universal tame
biquadratic normalization, restriction of scalars, and sum map have fixed
finite presentations.  On the normalized coefficient chart, an unordered
finite fibre is cut out by `d` quadrics and has degree at most `2^d`; passing
to ordered distinct roots multiplies this by at most `d!`.  Thus one may take
`Delta_g <= d! 2^d` on the good open, without assuming a global choice of
theta embedding.  Global Fitting/Jacobian, diagonal, discriminant, resultant,
and chart ideals then define the remaining bad loci with uniformly bounded
degree.  This general `F` is essential in genus four: the special choice
`F=x^9` has a degree-three elliptic quotient and cannot carry a
`Q^(4-o(1))` prime subgroup.  General `F` removes that exhibited quotient and
the universal family has no evident structural subgroup obstruction, but no
theorem supplies a specialization with the required order or excludes every
same-field lower-dimensional quotient obstruction on that specialization.

The arbitrary-algebra incidence is representable on the recorded open in the
internal proof candidate.  For an `F_p`-algebra `R`, write
`R_K=R tensor_(F_p) K`, first require `D` to lie in the relative Picard/sum
fibre `mu^(-1)(T)`, and let it be a finite-etale degree-`d` divisor whose
`x`-coordinate is a closed immersion.  The kernel of

```text
H^0(C,O(3g infinity)) -> H^0(D+iota(D_T),O(3g infinity))
```

is an invertible `R_K`-module of rank one.  Exact pole order `3g` makes the
genus-three leading `B` coefficient, or genus-four leading `C` coefficient,
an everywhere-nonzero functional; normalization canonically trivializes that
line even over nonreduced `R`.  The normalized function yields

```text
A=BV+UC,       W=UC^2+2BCV+B^2(V^2-f)/U.
```

Galois invariance then descends `W` from `R_K[x]` to `R[x]`.  Conversely these
identities and the resultant units reconstruct `D` functorially by
`W=0, y=-A/B`.  Hence the coefficient scheme is the unordered configuration
fibre of `mu`.  On the ordered distinct-root locus
the free constant `S_d` action is a finite-etale torsor, including when
`p` divides `d!`.  For a fixed target the precise statement is

```text
H_T = (O intersect mu^(-1)(T))/S_d,
```

not `H_T=O/S_d`.  An `F_p`-rational quotient point can have nonsplit support,
so complete linear splitting of `W` remains an explicit postfilter.

Define `O` by the recorded discriminant, branch, denominator, and chart units,
and put

```text
Z=(X^d minus O) union Ram(mu).
```

A separate non-quasi-finite locus is unnecessary: any positive-dimensional
fibre component has a tangent kernel and lies in `Ram(mu)`.  The universal
finite presentation bounds the degree of `Z` uniformly, and tangent spanning
makes it proper in every allowed fibre.  Thus

```text
#Z(F_p)=O_g(p^(d-1)).
```

For every target, even one with an additional positive-dimensional ramified
component, the etale coefficient points are isolated nonsingular zeros of the
`d` quadrics.  Affine Bezout bounds them by `2^d`; ordering distinct roots
contributes `d!`.  Consequently every history-dependent staged set
`G subset X(F_p)^d` satisfies the deterministic inequality

```text
#mu(G minus Z) >= (#G-#Z(F_p))/(d! 2^d).
```

Against the recorded grids this loses only `p^(-1/6+o(1))` and
`p^(-1/8+o(1))` in the genus-three/four double-large-prime stages, or
`p^(-3/13+o(1))` and `p^(-3/17+o(1))` in the one-large-prime stages.

The grids here are literal Cartesian sets of distinct ordered tuples, not
multisets of scalar-labelled records.  Freezing a large-prime tree at each
stage makes the conditional grid deterministic.  Within a stage, maintain a
used-new set and reject repeated fresh endpoints; the last coordinate remains
in `X(F_p)\(B union T union used)`, of size `Theta(p)` because the total tree
has size `o(p)`.  Conditional binomial/martingale domination gives the same
stage cost.  Permutations and the `Delta_g`-bounded fibres give bounded
multiplicity.  This repairs both the prior record-count ambiguity and the
false assumption that all fresh endpoints remain distinct automatically.

### Cofactor projection removes the subgroup-image assumption

Let `Gamma=J(C)(K)` have known order `N`, let `P` have prime order `r`, write
`Q_0=xP`, assume `v_r(N)=1`, and put `h=N/r`.  Include the factor-base columns
and a constant-size exact-uniform auxiliary generating tuple as named columns.
After large-prime substitution, collect more rows than named columns and take
any nonzero left-kernel vector over `F_r`, without inspecting the random target
scalars.  The combined named coefficients are multiples of `r`.  Multiplying
the exact group equality by `h` kills every prime-to-`r` component, while
`h mod r` is nonzero on `<P>`, leaving

```text
A+B x = 0 (mod r).
```

Every derived row has a pivot raw relation with coefficient one that occurs
in no other derived row: the unique nonroot record for one-large-prime
subtraction, or its own final fresh relation after double-large-prime tree
substitution.  This stronger pivot property makes the derived-to-raw
transformation full row rank.  Under the bijection
`(alpha,beta) <-> (alpha+x beta,beta)`, relation acceptance and matrix
selection depend on the first coordinate but not the fresh `beta`.  Therefore
`B=0` with probability exactly `1/r`; otherwise `x=-A/B` and the final scalar
is verified.  This is a Las Vegas extraction and does not require factor-base
generation, a sparse-matrix full-rank heuristic, or a direct lower bound on
the relation image's intersection with `<P>`.

Exact uniform auxiliary elements can be sampled from unique reduced Mumford
representations.  Choose `u` uniformly from the disjoint union of all monic
polynomials of degrees zero through `g`, enumerate all `v^2=f mod u`, accept
with probability `k(u)/2^g`, and select one of the `k(u)` roots.  Every
reduced pair then has the same probability.  Since an
`F_(p^2)`-rational genus-`g` Jacobian group needs at most `2g=d` generators,
`d+1` independent uniform elements generate with probability at least
`product_(j=2)^(d+1) zeta(j)^(-1)>0`.  Capped restarts plus final scalar
verification remove the need for a generation certificate.

The Rust collector contract now executes the algebraic extraction boundary on
a finite dense fixture.  Kernel selection accepts only the named-column
matrix, while a private identity raw column for every derived row proves that
the induced raw combination is nonzero without a relation-rank assumption.
It validates the cofactor-projection parameters `r` prime, `r|N`, and `r^2`
not dividing `N`, exhausts all `5^5` beta vectors in the uniform finite
fixture, observes exactly `5^4` zero-denominator restarts, verifies every
nonzero scalar projection, and serializes no answer-bearing scalar.  It does
not execute cofactor multiplication in an ambient Jacobian.  This is not the
reliable sparse nullspace algorithm, frozen-stage state machine, or full
collector required asymptotically; those gates remain false.

These are internal proof candidates, not externally reviewed theorems, so the
parameterization-etale and varying-family-density machine gates remain false.
The Rust artifact evaluates the normalized equations on deterministic
synthetic arbitrary-precision inputs and verifies valid genus-three/four
curves and targets by degree, squarefreeness, coprimality, and exact-quotient
checks.  It also compiles word-size determinants and saturation equations,
verifies a fixed valid genus-four split witness, and executes the dense
answer-blind extraction contract.  It does not yet implement the full staged
collector, an arbitrary-precision determinant/saturation/solve pipeline, an
exact uniform sampler, or a scalable sparse nullspace.  More importantly,
this candidate proof
would rigorize inversion and extraction for the already-published
Gaudry--Nagao--Diem exponents; it supplies no new relation or solve exponent
and no unconditional hyperelliptic hard-prime infinite family.

## The exact structured-linear-algebra threshold

First hold the full `p`-column factor base fixed: use `Q=p^2`, put `n=p`, and
let the relation arity be `d=2g`.  Suppose the allowed known-target support
ensemble has

```text
#S = n^(d-delta+o(1))
```

and the exact solve costs `n^(lambda+o(1))`.  Collecting `Theta(n)` rows costs
`n^(1+delta+o(1))`, so the total exponent over `Q` is

```text
E_Q = max(1+delta, lambda)/2.
```

Beating the existing `Q^(1-1/d)` control requires both

```text
delta < 1-2/d,       lambda < 2-2/d.
```

The numerical thresholds are:

| genus | entropy deficit | exact solve exponent |
| ---: | ---: | ---: |
| 3 | `delta < 2/3` | `lambda < 5/3` |
| 4 | `delta < 3/4` | `lambda < 7/4` |

No audited ensemble satisfies both inequalities.

Any proper uniformly bounded-degree algebraic support has integer codimension
at least one, hence `delta>=1`; its collection cost is already
`Omega(n^2)=Omega(Q)`.  The remaining opening must be full-dimensional or
`Q`-varying rather than an ordinary fixed-degree subvariety.

- Full ordered-tuple incidence has
  `C^T C=d n^(d-1) I+d(d-1)n^(d-2) J`, but it uses `n^d` labeled rows.
  Restricting to known randomized targets destroys the design; labeling the
  complete tensor is the original DLP.
- An exact constant-weight two-design on `n` columns and `Theta(n)` rows is
  impossible at fixed row weight: the identity
  `b d(d-1)=lambda_design n(n-1)` forces `lambda_design=0` for large `n`.  The exact
  diagonal-plus-rank-one Gram shortcut therefore needs `Omega(n^2)` rows.
- Vandermonde and Khatri--Rao forms are basis lifts.  Fourier diagonalization
  either uses the complete orbit or requires target characters/logarithms.
- More exactly, label the `n` factor columns by distinct `a_j` and transform a
  weight-`d` row to the trace sequence
  `A_(i,k)=sum_j M_(i,j) a_j^k`.  If one recurrence polynomial `q` of degree
  `rho` annihilates every row for `k=0,...,d-1`, rowwise Vandermonde
  invertibility forces `q(a_j)=0` for every covered column.  Full coverage
  therefore requires `rho>=n`.  The degree-`d` recurrence attached to each
  individual support exists for every constant-weight sparse matrix and is no
  extra structure.  Thus this route cannot supply a sublinear common
  recurrence or standard common-companion displacement certificate; this is
  not a lower bound for every generalized displacement operator.
- Standard diagonal/Cauchy displacement also fails on the balanced sparse
  support itself.  For an `m`-by-`n` relation matrix `M`, disjoint point lists,
  and

  ```text
  Delta(M)=D(x)M-MD(y),
  ```

  `Delta(M)_(i,j)=(x_i-y_j)M_(i,j)`, so its support is exactly the support
  graph `G` of `M`.  An induced matching of size `k` exposes a nonzero diagonal
  `k`-minor, hence `rank Delta(M)>=im(G)`.  If the maximum row and column
  degrees are `d_r,d_c`, greedy edge deletion gives
  `im(G)>=|E(G)|/(2d_r d_c)`.  For `Theta(n)` independent constant-weight rows,
  `d_c=O(log n/log log n)` with high probability and therefore the
  displacement rank is `n^(1-o(1))`.  Substitution into the
  Khichane--Neiger advertised bound gives `n^(omega-o(1))`; it only removes
  that solver guarantee and is not a runtime lower bound or a rejection of
  other displacement operators.  The elementary support/rank synthesis is a
  candidate observation pending external novelty review.
- Fixed Toeplitz/Stein and Vandermonde/Sylvester operators have the same
  support obstruction.  Their displacement support is the union or symmetric
  difference of a constant-weight support and one shift.  Under independent
  uniform rows it still has `Theta(n)` edges, `n^o(1)` maximum degree, and an
  induced matching of size `n^(1-o(1))`.  Thus all three classical operator
  families in the current Khichane--Neiger theorem lose their advertised
  subquadratic guarantee on this model.
- Optimizing monomial row and column shifts after seeing the support does not
  repair that model.  If the row shift has `k` cycles or paths, `L` is the
  maximum column degree, and the shifted supports differ in `h` edges, then a
  rank-`rho` displacement forces `h<=8 d L rho`.  The number of support
  matrices admitting such a certificate is at most

  ```text
  (n!)^2 binom(n,d)^k (2n^2)^h.
  ```

  Against `binom(n,d)^n` independent full-entropy matrices, its probability is
  at most `n^(-(d-2)n+d k+2h+o(n))`.  Hence certificates with `k=o(n)` and
  `L*rho=o(n)` occur with vanishing probability for `d=6,8`; this includes the
  square-root block/tensor regime under the audited random-model bound
  `L=n^o(1)`.  This is a model-scoped entropy count, not a lower bound for a
  genuinely correlated curve-generated family.
- Standard algebraic-geometry codes do not transfer their fast encoder to the
  relation matrix.  Their evaluations and residues are `F_p`-linear, whereas
  divisor valuations are integer coefficients reduced modulo
  `r~p^d`; there is no nonzero additive transfer between these coprime
  characteristics.  Fixed-degree divisors give constant code dimension, and
  degree `Theta(n)` gives nonconstant relation weight.
- The audited cyclic and one-parameter low-displacement constructions lose
  `d-1` entropy powers and require an order-`n` geometric orbit that a
  fixed-genus curve does not have.  No claim is made about every possible
  multiparameter low-displacement family.
- In the standard sparse Block Wiedemann model, a linear minimal-polynomial
  degree and `Theta(n)`-cost matrix-vector products give `Theta(n^2)` total
  arithmetic work.  This is not an unconditional lower bound for every
  structured or parallel variant.
- Ordinary uniform rank-density rows have a linear two-core and linear
  treewidth.  Spatially coupled fuse distributions are an important
  exception: they can be peelable at density just below one.  They then have
  full *row* rank and no left-kernel DLP constraint, leaving `Theta(n)` free
  columns.  Inactivation or later relations restore the classical
  `Q^(5/6)` and `Q^(7/8)` envelopes.
- Low support-graph treewidth is now an equally precise non-displacement
  target.  Solomonik's exact arbitrary-field peeled LU costs
  `O(n tau^(omega-1))` from a supplied width-`tau` tree decomposition; the
  full LU has that cost when the near-square matrix has corank `O(tau)`.
  Adding a constant number of target columns raises the width only by a
  constant.  Uniform constant-weight relation graphs instead have linear
  treewidth in the audited random model, and constructing a growing-width
  decomposition after the fact may itself erase the gain.

There is also a sharp no-go for obtaining that structure from a decomposition
fixed before relation sampling.  A width-`tau` chordal completion on `n`
columns contains at most

```text
n * binom(tau,d-1)
```

possible `d`-cliques.  An answer-blind precommitted filter therefore accepts
at most `O((tau/n)^(d-1))` of the independent uniform `d`-supports.  Writing
`tau=n^gamma` forces the collection-loss exponent
`delta >= (d-1)(1-gamma)`.  Even granting an exact solver of cost
`n*tau^c` with `c>=1`, the reoptimized score is bounded below by

```text
c*gamma + 2*(d-1)*(1-gamma)/(d-2) >= 1.
```

Thus a precommitted low-treewidth filter cannot give a strict exponent gain in
this model, even at hypothetical matrix-multiplication exponent two.  This
does **not** cover a decomposition emitted after large-prime recombination or
curve-correlated rows; that narrower route remains open and needs its own
distribution theorem.  The Rust ledger recomputes the genus-three endpoints
`5/2` and `1` and genus-four endpoints `7/3` and `1`.  Novelty of this scoped
synthesis has not been externally reviewed.

While the full base `n=p` remains fixed, a certified displacement rank
`rho=n^gamma` or supplied treewidth `tau=n^gamma`, with exact solve cost
`n^(1+(omega-1)gamma+o(1))`, must satisfy

```text
gamma < 2/(3(omega-1))   (genus 3),
gamma < 3/(4(omega-1))   (genus 4).
```

No curve-generated relation family supplies such a generator or tree
decomposition while also meeting the entropy thresholds and preserving
target augmentation.

The threshold changes if the factor-base size is re-optimized.  Put
`B=p^alpha`, let a structured filter retain a `B^(-delta)` fraction of staged
relations, and let the global nullspace cost `B^(lambda+o(1))`.  The source-
field exponents of collection and solving are

```text
C(alpha)=d-1-(d-2)alpha+alpha delta,
S(alpha)=alpha lambda.
```

For `lambda>=1+delta`, the interior balance is

```text
alpha_*=(d-1)/(d-2+lambda-delta),
E_Q(lambda,delta)=lambda(d-1)/(2(d-2+lambda-delta)).
```

For `lambda<=1+delta`, the optimizer caps at `alpha=1` and
`E_Q=(1+delta)/2`.  In the interior, improvement over the classical exponent
is equivalent to

```text
lambda < 2-2delta/(d-2).
```

The earlier optimized formula is the full-entropy special case `delta=0`:
the classical `lambda=2` values are `5/6` and `7/8`, any `lambda<2` improves
them, and a linear solve gives `E_Q=1/2`.  There is no contradiction with the
stricter `5/3` and `7/4` thresholds above: those hold the full base `B=p`
fixed.  With displacement cost `lambda=1+(omega-1)gamma`, the joint interior
condition is

```text
(omega-1)gamma + 2delta/(d-2) < 1.
```

This identifies a concrete exponent-moving goal.  A full-entropy,
answer-blind curve-correlated family (`delta=0`) with either supported
nonclassical displacement rank `rho=B^(1/2+o(1))` or a post-sampling emitted support treewidth
`tau=B^(1/2+o(1))` would have

```text
lambda=1+(omega-1)/2.
```

At `omega=2.372`, reoptimizing `B` would give approximately `Q^0.7412` in
genus three and `Q^0.7677` in genus four, versus `Q^(5/6)` and `Q^(7/8)`.
These numbers are a target conditional on an explicit generator and rank
certificate, not achieved bounds.  Any proposed family must construct its
generator answer-blindly below the solve cost and preserve the certificate
after large-prime substitution and auxiliary columns.

An optimistic `k`-level tensor parameterization does not produce that family.
Even granting `delta>=d-k` and `gamma>=1-1/k`, its joint score is

```text
F_(d,k)=(omega-1)(1-1/k)+2(d-k)/(d-2).
```

The minimum occurs at `k=d` and is still about `1.143` for genus three and
`1.200` for genus four, both above the strict `<1` condition.  The tempting
two-level square-root construction loses at least `d-2` entropy powers.

Simple locality does not meet the joint inequality.  If every support is
confined to a window `W=B^gamma`, then
`delta=(d-1)(1-gamma)`.  Even granting independent-window Wiedemann cost
`lambda=1+gamma`, the improvement condition reduces, for
`t=1-gamma>0`, to

```text
2-t < 2-2(d-1)t/(d-2),
```

which is impossible.  Likewise, peeling to an inactive core and solving that
core merely reproduces the same optimized balance
`alpha_*=(d-1)/(d-2+lambda)`; triangular shells relocate rather than remove
the hard nullspace.

Local RR resultants, Macaulay matrices, and F4 do not help because their
fixed-`d` cost is already `p^o(1)`, while the global relation matrix has no
inherited low-displacement certificate.

A full-entropy, permutably triangular ensemble would give a linear solve and
`Q^(1/2+o(1))`; no curve-generated construction or rank theorem supplies it.
For independent uniform constant-weight rows above the relevant core
threshold, complete peeling has exponentially small probability.  This
statement does not extend to designed fuse ensembles; those fail for the
separate left-kernel/free-variable reason above.

## Same-dimension transports stop at the target algorithm

A fixed-degree same-field isogeny has exponent-zero setup/evaluation once its
witness is supplied, and it preserves prime subgroups away from its kernel.
It therefore inherits the best target algorithm without improving it.

- Generic audited genus-three Hecke, Smith, Recillas, and Donagi--Livne
  targets are nonhyperelliptic plane quartics, with heuristic expected
  `Q^(1+o(1))` DLP; exceptional Hecke neighbors can remain hyperelliptic.
- Restricting the target to the Picard locus supplies only a constant-order
  `C_3` action.  It splits matrices into a constant number of blocks, not
  sublinear blocks.
- Genus-four Frey--Kani and fixed-Hecke targets retain the standard heuristic
  expected `Q^(4/3+o(1))` plane-model cost.  On a transported proper subgroup,
  these statements inherit the additional Diem--Thome subgroup heuristic.

In the bounded-linear-series framework, write `c=d-r` for a birational
`g_d^r`.  The two-large-prime exponent is `2-2/c`.  Genus three has `c>=2`,
with the canonical plane quartic attaining exactly `Q`; genus four has
`c>=3`, with the plane quintic/canonical systems attaining `Q^(4/3)`.  This
ledger assumes birationality.

There is also a high-degree projected-Abel obstruction.  Let `X` have genus
`G`, let `J(X)->A` be a surjection to a `g`-dimensional simple hard factor,
and project `Sym^e(X)` to `A`.  For `e>=2G-1`, the Abel fibre has dimension
`e-G` and the kernel of the projection has dimension `G-g`; the generic fibre
therefore has exact dimension `e-g`.  Any generic fixed-class divisor family
has relation codimension at least `g`.  Raising the cover or divisor degree
only creates a positive-dimensional fibre whose enumeration must be charged;
it does not produce low-codimension relations.  In low degree, Clifford's
`c=1` exception is the hyperelliptic pencil, whose fibre rows are the
tautological zero relations described below.  This rules out the audited
Prym, cover, norm, and equivariant-RR high-degree shortcuts, not every
nonalgebraic support.

There is a separate obstruction for nonbirational low-`c` series on a
hyperelliptic source.  Factor the separable part of the associated morphism
through the normalization of its image,

```text
C -> D -> P^r,       deg(C/D)=e>1.
```

If `h=genus(D)>0`, the Jacobian--Prym decomposition has factors of dimensions
`h` and `g-h`.  Its Weil-polynomial factorization implies that every prime
dividing `#J(C)(F_Q)` divides one factor and is at most
`Q^(max(h,g-h)+o(1)) <= Q^(g-1+o(1))`.  A fixed- or subpolynomial-degree
positive-genus quotient therefore fails the near-full-prime subgroup gate.

If `D=P^1` and the image has degree `m`, then nondegeneracy gives `m>=r` and

```text
c=em-r >= m(e-1).
```

Within this bounded-linear-series ledger, strict sub-`Q` requires `c=1`,
forcing `e=2` and `m=r=1`: the unique hyperelliptic pencil.  More generally,
every basepoint-free series with `c<g` on a hyperelliptic curve is a subseries
of `m g^1_2`.  Its split hyperplane divisors are complete involution fibres,

```text
sum_j (P_j+iota(P_j)) - m D_infinity,
```

and are principal.  Pair-columns are identical before applying the known
involution identities; after using
`[iota(P)-infinity]=-[P-infinity]`, every row is zero in the Jacobian.  The
`Theta(Q^m)` split supports can therefore have high density but cannot
represent a nonzero target, generate full-rank relations, or support an
individual logarithm.  Large-prime places still occur only in complete
pullback-fibre blocks, so graph elimination does not restore coverage.
Ramified fibres contribute only `O_g(1)` exceptions.  A purely inseparable
Frobenius factor merely multiplies these divisor relations by a power of the
characteristic, which is invertible modulo the near-full prime and does not
repair the rank defect.

This closes nonbirational low-`c` bounded-linear-series relation generation
for hyperelliptic genus-three and genus-four sources.  It is not a lower bound
against every conceivable nonbirational algorithm or against coupled
unrelated pencils on a nonhyperelliptic target.

### Combining every trigonal pencil still reaches only the boundary

The remaining coupled-pencil idea can be counted on a smooth
nonhyperelliptic genus-three target.  In characteristics away from two and
three, every rational separable `g^1_3` is `|K-P|` for a unique
`P in C(F_Q)`: Riemann--Roch gives `h^0(K-L)=1` in degree one.  On the
canonical plane quartic this is projection from `P`, and differences between
two degree-three line fibres are principal.

Let a rational-point factor base have size `b<=Q`, and explicitly bucket its
points under `k` such pencils.  Count the pencil centers as unknowns (safely
`k<=b`), discard the bounded ramified fibres, and use the standard uniform
splitting, birthday, and random-graph heuristics.  One pencil supplies in
expectation

| fibre type | records per pencil |
| --- | ---: |
| three factor-base points | `b^3/Q^2` |
| two factor-base points and one large prime | `b^2/Q` |
| one factor-base point and two large primes | `b` |

Processing all buckets costs `Theta(kb)`.  The resulting optimized collection
ledgers are:

- full relations need `k>=Q^2/b^2`, so collection is at least `Q^2/b`; with
  standard `b^2` linear algebra the optimum is `Q^(4/3)`;
- one-large-prime birthday elimination needs `Theta(sqrt(bQ))` accepted
  records, hence `k>=Q^(3/2)/b^(3/2)` and bucket work at least
  `Q^(3/2)/sqrt(b)`; balancing with `b^2` gives `Q^(6/5)`; and
- two-large-prime graph elimination needs `Theta(Q)` accepted edges before
  useful cycle excess, so `kb>=Q`; standard linear algebra is already `Q`.

Direct random-fibre sampling is no better; its one- and two-large-prime costs
are `Q^(5/2)/b^(3/2)` and `Q^2/b`.  Thus even granting same-dimension
isogeny transport and every rational trigonal pencil, the best audited route
is `Q^(1+o(1))`, not strict sub-`Q`.

This is a scoped heuristic collection barrier, not an unconditional DLP lower
bound.  It does not exclude an anomalously closed structured sublinear factor
base, implicit compressed relations with a sublinear exact solver, coupled
higher-degree functions, or special nongeneric monodromy; none is constructed
here.

## Prior-art and novelty boundary

The recorded literature search was refreshed through 2026-12-04 and
identified no recent classical strict-sub-`Q` prime-field genus-three or
genus-four algorithm; this is not a substitute for external novelty review.
The verified strict-sub-`Q` controls remain the classical extension-field
methods.  Recent results concern quantum algorithms, pseudo-index-calculus
implementation analysis, or explicit isogenies for other applications; none
supplies the missing complete classical ledger here.

Primary boundaries:

- Baker--Harman--Pintz's short-interval prime theorem:
  <https://doi.org/10.1112/plms/83.3.532>.
- van Bommel--Costa--Li--Poonen--Smith's prescribed-order theorem:
  <https://math.mit.edu/~poonen/papers/allorders.pdf>.
- Howe--Zhu's published absolute-simplicity criterion:
  <https://arxiv.org/abs/math/0002205>.
- Novoselov's classification (v1), used only as independent corroboration of
  the omitted `d=7` case: <https://arxiv.org/abs/2611.33638>.
- Howe's principal-polarization theorem:
  <https://arxiv.org/abs/2001.05111>.
- Howe's maximal-order ordinary Deligne-module polarization criterion:
  <https://ewhowe.com/papers/paper03.html>.
- Howe--Pila's polarization-preserving Deligne equivalence, Theorem 8.1:
  <https://people.maths.ox.ac.uk/pila/HyperII.pdf>.
- Dwork--Ogus on the Serre--Tate canonical lift and its endomorphisms and
  polarizations: <https://www.numdam.org/item/CM_1986__58_1_111_0.pdf>.
- Balakrishnan--Ionica--Lauter--Vincent on Weng's `Q(i)` CM
  hyperellipticity criterion:
  <https://arxiv.org/abs/1603.03832>.
- The November 2026 Bergstrom--Karemaker--Marseglia correction to the
  arbitrary-duality form of Proposition 3.27:
  <https://doi.org/10.1093/imrn/rnag227>.
- Oort--Ueno's dimension-three geometric Jacobian theorem:
  <https://ir.cwi.nl/pub/27912/27912.pdf>.
- Serre's arithmetic Jacobian obstruction:
  <https://arxiv.org/abs/math/0104247>.
- Beauville--Ritzenthaler's finite-field descent formulation:
  <https://arxiv.org/abs/1005.3683>.
- Costa et al.'s genus-three Jacobian obstruction:
  <https://doi.org/10.1007/978-3-030-80914-0_7>.
- Rubin--Silverberg's supersingular genus-three family (Theorem 20):
  <https://www.math.uci.edu/~asilverb/bibliography/ssavs.pdf>.
- Scholten--Zhu's characteristic-two supersingular classification:
  <https://arxiv.org/abs/math/0012178>.
- McGuire--Zaytsev's genus-four supersingular curves:
  <https://arxiv.org/abs/0911.2128>.
- Stewart's greatest-prime-factor bound:
  <https://arxiv.org/abs/1008.1274>.
- Bilu--Hong--Luca's largest-prime-factor theorem for extension-field
  elliptic orders: <https://arxiv.org/abs/2112.07046>.
- Khale--O'Kuhn--Panidapu--Sun--Zhang's primes in short intervals and small
  sectors: <https://arxiv.org/abs/2008.09677>.
- Koukoulopoulos's almost-all short arithmetic progressions:
  <https://arxiv.org/abs/1405.6592>.
- Merikoski's Gaussian primes in sparse sets:
  <https://doi.org/10.1112/S0010437X24007632>.
- Kleinjung--Wesolowski's fixed-characteristic target DLP algorithm:
  <https://doi.org/10.1090/jams/985>.
- Gaudry's general index calculus: <https://eprint.iacr.org/2004/073>.
- Nagao's extension-field decomposition: <https://eprint.iacr.org/2007/112>.
- Diem's double-large-prime method: <https://arxiv.org/abs/math/0606607>.
- Dietzfelbinger--Walzer's dense peelable fuse hypergraphs:
  <https://doi.org/10.4230/LIPIcs.ESA.2019.38>.
- Khichane--Neiger's structured nullspace algorithms:
  <https://arxiv.org/abs/2603.02425>.
- Solomonik's exact sparse LU parameterized by support-graph treewidth:
  <https://arxiv.org/abs/2504.20305>.
- Bostan--Jeannerod--Mouilleron--Schost's generalized
  companion-displacement solve:
  <https://arxiv.org/abs/1703.03734>.
- Chowdhury--Jeannerod--Neiger--Schost--Villard's mosaic-Hankel boundary:
  <https://arxiv.org/abs/1402.0643>.
- Tsakou--Ionica's endomorphism-based factor-base folding and its explicit
  large-eigenvalue-order limitation: <https://eprint.iacr.org/2021/721>.
- Diem--Thome's plane-quartic algorithm:
  <https://doi.org/10.1007/s00145-007-9014-6>.
- Smith's genus-three isogeny transport:
  <https://eprint.iacr.org/2007/428>.
- Tian's explicit genus-three isogenies:
  <https://arxiv.org/abs/2007.03172>.
- Borodin--May's hyperelliptic-isogeny-class obstructions:
  <https://arxiv.org/abs/2508.16885>.
- Bazzanella's 2000 general type-`alpha` short-interval theorem:
  <https://www.bdim.eu/item?id=BUMI_2000_8_3B_3_717_0>.
- Bazzanella's later quantitative perfect-power treatment:
  <https://doi.org/10.1017/S1446788709000020>.
- Waterhouse's finite-field isogeny-class classification:
  <https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/>.
- Momose--Chao's genus-three weak-cover construction:
  <https://eprint.iacr.org/2009/236>.
- Tian--Li--Wang--Yu's explicit weak elliptic covers:
  <https://doi.org/10.1007/s10623-018-0457-6>.
- Bruin--Kulkarni's genus-four branch-overlap construction:
  <https://arxiv.org/abs/2309.01959>.

## What remains open

A surviving result now has to do all of the following at once:

1. stay on an `F_Q`-simple dimension-`g` factor capable of containing
   `r=Q^(g-o(1))`;
2. provide either a support ensemble below the entropy threshold and an
   exact solve below the corresponding `lambda` threshold, or a different
   target algorithm altogether;
3. prove a hyperelliptic realization and construct its near-full prime
   subgroup on an explicit infinite family; and
4. count construction, transport, inversion, relation collection, linear
   algebra, and individual logarithms, with their combined expected cost
   bounded by `Q^(1-epsilon+o(1))`.  Individual stages need not have exponent
   zero, but none may erase the strict sub-`Q` margin.

No candidate currently meets those gates.  In particular,
`novel_algorithm_established` and `goal_complete` must remain `false`.
