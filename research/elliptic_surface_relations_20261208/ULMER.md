# Ulmer trace lifts on prime-field Legendre fibers

This follows the marked-pencil study and its
[tangent-cone checker](https://github.com/isogeny-labs/crypto/pull/7319).
The different section family is the explicit Legendre construction in
[Ulmer, Explicit points on the Legendre curve](https://arxiv.org/abs/1002.3313).

## Rank and image

Write the curve as y² = x(x+1)(x+u^d), where d = p²+1 and p is odd.
For a d-th root of unity ζ, the section has x-coordinate uζ and
y-coordinate uζ(1+uζ)^(d/2). Ulmer's Theorem 12.1 gives rank d−2 over
the field containing the markings and rank (p²−1)/4 over the prime
constant field. This corrects the rank discrepancy flagged in the
[earlier extension-field experiment](https://github.com/isogeny-labs/crypto/blob/main/research/exotic_ecdlp_20261021/H5_ulmer_f2/RESULTS.md).
Proposition 8.4 identifies the two parity sums with torsion from d=2.
The nontrivial length-four marking-orbit sums are independent modulo
generic torsion.

On a smooth prime-field fiber t=u², Frobenius π satisfies
π²A = A+T or π²A = −A+T on a marked point A, with T=(0,0).
The sign follows the quadratic character of 1+uζ over F_(p⁴).
The second branch has zero fourfold trace.

The signed first branch is the affine set (π²−1)^−1(T).
It is one coset of E(F_(p²)). On it, fourfold trace equals 2(1+π)A,
so its image is C+2E(F_p), where C is one calibration trace.
The norm (1+π) from E(F_(p²)) surjects onto E(F_p). Also C cannot
belong to 2E(F_p). If C=2R for rational R, then (1+π)A−R would be
rational two-torsion, whereas π((1+π)A)=(1+π)A+T.
Thus the traces generate a subgroup of index two, containing the
full odd-primary group. The coset calculation was checked on 28 toy
fibers at p=7,11,19,31.

## Coordinate lift

For a target Q of odd order dividing n, choose an active calibration A
and let C be its trace. The marked point A+[4^-1 mod n]Q has trace
C+Q, and its x-coordinate divided by u gives the signed section marking.
If the full order is 2^a n, remove the odd-primary component of C
by a rational shift of the calibration. The odd-primary projection
of one marked trace then equals Q directly.

The [native replay](ulmer_trace/README.md) checked all 2,297 odd-primary
test points on 201 smooth square fibers at p=7,11,19,31,43,101,211.
This includes 2,096 nonidentity targets. Calibration took 405 trials
across the 201 fibers, with a maximum of seven trials on any fiber.
The computation produces a coordinate-driven representation of a
target point. The generic section identities supply no scalar readout.

## Two Frobenius components

For an odd prime r dividing both p²+1 and the rational curve order,
π has eigenvalues 1 and p on E[r], and π² has eigenvalues 1 and −1.
After clearing the two-torsion translation in the first branch,
the r-component belongs to the rational line. In the second branch,
it belongs to the complementary line.

On a 72-fiber toy panel with r from 17 to 113, four samples per fiber
gave 284 nonzero rational components and 281 nonzero complementary
components out of 288 samples in each branch. The other projections
were the identity. All component and torsion identities passed.
This is a torsion decomposition on embedding-degree-four subgroups,
with no pairing-based scalar recovery benchmark.

### Direct Frobenius control

Let K = ker(1+π²). The direct map (1−π²) from E(F_(p⁴)) has image K.
Indeed, it lands there and its kernel is E(F_(p²)). The factorization
π⁴−1 = (π²−1)(π²+1) and separability of these isogenies give
the image size |K| = (p−1)² + tr(π)². A uniform extension-field
point therefore gives a uniform point of K.

The signed trace-zero markings form a coset of K. For any point A
in the coset, π²A = −A+T implies x^(p²) = t/x, and the fiber equation
gives y = ±x(1+x)^((p²+1)/2). Hence each marking parameter represents
one sign pair. Multiplying a coset point by two clears the translation
since (1+π²)[2]A=O. Multiplication by 2 is invertible on the r-primary
part, which is cyclic because K[r] is the one-dimensional p-eigenspace.
The common cofactor |K|/r gives an identity probability of 1/r under
either sampler, since choosing a sign preserves this event.

The matched comparison on the same 72 fibers gave 281 nonidentity
points out of 288 samples for each sampler. All outputs satisfied
[r]B=O and πB=[p]B. The replay counted 594 marking draws, 569 direct
point proposals, and 138 quartic nonresidue proposals. These counts
have different arithmetic costs. Both samplers supply the same
complementary line used by the ordinary embedding-degree-four pairing.

## Multiplicative marking test

The normalized raw x-coordinate marking is injective on the rational
points but does not preserve addition as multiplication. For a nonzero
rational generator H, the rational function comparing a translated
normalized x-coordinate with its required multiplicative translate has
two distinct double poles. It has at most four zeros. Even after
projection to the multiplicative group of order r, none of the 288
toy calibrations on the 72-fiber panel preserved all generator steps.
There were 558 passing steps out of 24,688, with a maximum of six in a
single calibration. The projected conclusion applies to the tested panel.

### Weighted orbit products

Let G have prime order r, let H=⟨G⟩, and set d=p²+1. For an active
calibration A, define z_j=(x(A+jG)/x(A))^(d/r) in μ_r, with j read
modulo r. The weighted product W_A(k)=∏_j z_(k+j)^j satisfies
W_A(k+1)/W_A(k)=C(A)=(∏_j z_j)^−1 by cycling the indices. Thus W_A(k)/W_A(0)
is a character of k on H. Its multiplier only uses the norm of x
to E/H. If φ:E→E/H is the normalized Vélu isogeny, then
∏_j x(X+jG)=L·(x(φX)−x(φT)), where L=∏_(j≠0)x(jG).
The two functions have the same divisor, and their leading terms at O
give L.

For an active A, the point A+T is also active. The identity
x(X+T)=t/x(X) gives C(A+T)=C(A)^−1. Any character from the calibration
translations into μ_r kills T, since T has order two and r is odd.
Consequently C cannot be such a character on a calibration set that
contains a nontrivial value. This rules out a bilinear pairing in the
target and calibration translations producing these multipliers, even
though each fixed-calibration character on H is a power of a pairing.
The native replay checked the inversion on 304 calibrations over
76 synthetic fibers. It changed the value in all 294 cases with a
nonidentity multiplier.

There is also an obstruction before finite-field evaluation. As a
rational function of X, let W(X)=∏_(j=0)^(r−1) x(X+jG)^j. Its divisor
has coefficients 2j at T−jG and −2j at −jG. The two orbits are disjoint
because T has order two and G has odd order. For each j from 1 to r−1,
both coefficients are nonzero modulo r. The divisor of a fixed-input
Miller function for r-torsion is divisible by r. This divisibility is
preserved by pullback and multiplication, so such functions cannot
represent W modulo r-th powers. More generally any rational function
representing the same class has pole degree at least
∑_(j=1)^(r−1) min(2j mod r, r−(2j mod r)) = (r²−1)/4. This is a degree
bound on a rational representation. It leaves the evaluation cost of
other representations open.

### When a different marking function has a Miller divisor

Let f be any nonzero rational function on E over F_(p⁴), and let
W_f(X)=∏_(j=0)^(r−1) f(X+jG)^j. On divisor coefficients, write τ for
pullback by X↦X+G and D=∑_j jτ^j. Over F_r,
D=−τ(τ−1)^(r−2) in F_r[τ]/(τ^r−1). Each geometric point orbit has length
r. On one orbit, write its coefficients for div(f) as n_i at P−iG.
Then D kills these coefficients modulo r exactly when
∑_i n_i=∑_i i n_i=0 modulo r. These are the value and derivative of
∑_i n_iτ^i at τ=1. This gives a criterion for div(W_f) to be divisible
by r on every orbit.

Suppose the criterion holds, and write B=div(W_f)/r. Set S_P=∑_i n_i
on each orbit with representative P. The coefficient sum of B on
this orbit is (r−1)S_P/2, so the group sum of B modulo H is the class
of ((r−1)/2)∑_P [S_P]P. Because div(f) is principal, its group sum is
zero. The first-moment condition makes the contribution along G on
every orbit vanish in that sum, hence ∑_P [S_P]P=O. The class of B is
therefore a point R∈H.

It follows that W_f is a constant times a Miller function f_(r,R) times
an r-th power. The fully reduced generator ratio
(W_f(X+G)/W_f(X))^((p⁴−1)/r) is the reduced Tate pairing of R and G.
Its value is 1. Both inputs are rational over F_p, so a degree-zero
divisor representing G can be chosen over F_p disjoint from R and O.
Its Miller evaluation lies in F_p*, which the reduction exponent kills.
Where the unreduced ratio belongs to the norm-one torus, reduction by
(p²+1)/r has the same triviality because p²−1 is coprime to r.

The control uses the tangent-line quotient g_(G,G)(−X) with divisor
−(τ−1)²[O]. Since D(τ−1)=r−∑_j τ^j over the integers, W_f has divisor
r[O]−r[−G]. On each of the 304 calibrations, the orbit product matched
the inverse Miller function, up to a constant verified at X and X+G.
Every fully reduced generator ratio was 1. Thus all functions in this
weighted construction that pass the divisor criterion lose the generator
signal on the stated family. Other constructions and other reductions
are outside this argument.

## Raw product collisions among triples of a fixed sum

Let H=⟨G⟩ have the odd prime order r dividing p²+1, let A be active,
and fix a target Q in H. Put C₀=[3^-1 mod r]Q, B=A+C₀ and X=−B.
Translating the plane intersection divisor of a rational line by C₀
gives a degree-three divisor with group sum Q. Write the line as
f=a+b x+c y on the affine chart. Its plane intersection divisor is
div(f)+3[O], including multiplicities at infinity. The corresponding
normalized marking product is

```text
∏ᵢ (x(B+Pᵢ)/x(B)) = (f(X+T)/f(X))² = f(X)^(2(p²−1)).
```

The first equality is Weil reciprocity with the divisor
2[X+T]−2[X] of x(B+·). The second uses π²X=X+T. The active condition
makes X a degree-four point, so no rational line vanishes at X.

The evaluation space V=⟨1,x(X),y(X)⟩ over F_p has dimension three in
F_(p⁴). Every one-dimensional F_(p²)-subspace meets V in at least one
F_p dimension. There are p²+1 such subspaces and p²+p+1 projective
F_p points of V, so exactly one F_(p²)-subspace is contained in V.
The map v↦v^(p²−1) labels these subspaces. Squaring identifies them
in pairs, giving one product class of size p+2 and all other classes
of size two. For a line in an ordinary class, its companion g is the
unique rational projective solution of
g(X+T) f(X)+g(X) f(X+T)=0. Solving this fixed-size linear system selects
the companion from coordinates. Factoring its plane cubic intersection
is a separate step.

Let M be the chord through X and X+T. It is defined over F_(p²).
It cannot be rational, since it contains a degree-four point of a cubic.
The center C=M∩πM is rational. Restricting the rational lines through C
to M puts their values at X on the unique F_(p²)-line in V. These p+1
lines give the exceptional pencil, and one more line has the opposite
ratio and the same squared value. The center lies off the elliptic
curve. Otherwise it would be the third point −2X−T of the chord and
2X would be rational. Then πX−X would be rational two-torsion, forcing
π²X=X, contrary to π²X=X+T.

In H, two distinct triples of one equal-sum product class have disjoint
point support. If they shared a point, canceling it would give distinct
pairs with equal sums and equal raw products. For pairs centered at a
mark with x-coordinate c, differential addition gives the squared
Möbius value ((c w−t)/(c−w))², where w is the x-coordinate of a rational
offset. The same sign gives the same offset up to sign. Opposite signs
for finite w,w′ would give (c+t/c)(w+w′)=2(ww′+t). The factor c+t/c is
outside F_p, so w′=−w and w²=t. Those offsets have order four and do
not lie in H. An infinite offset under the opposite sign would require
the other x-coordinate to be (c+t/c)/2, which is outside F_p.

Every row with an unanchored log has one unique to that row within its
class. Unless a row is fully anchored, linking rows within one class
leaves the target log free. The result leaves links across classes open.

The [native replay](ulmer_trace/README.md) checked the class sizes and
the coordinate-selected companions on 32 synthetic calibrations across
eight fibers. There were 1,596 split pencil divisors, of which 19 lay
entirely in H, and 13 collision pairs with both triples in H across all
classes. Neither the pencil nor the colliding classes contained a triple
entirely in the fixed anchor set {O,G,…,[floor(√r)]G}. The unrestricted
fixed-sum census had 70 such triples across 21 targets. The census and
the companion selector leave subgroup splitting and anchor coverage
as separate costs. No solver timing was measured.

### Companion selection through two prescribed points

To reuse particular factor-base points, require the first line through
P and its opposite-ratio companion through R. Take rational bases
(f₀,f₁) and (g₀,g₁) for the two pencils. Write f=s f₀+t f₁. The
equation g(X+T) f(X)+g(X) f(X+T)=0 is a four-by-two system over F_p
in the coefficients of g. Its entries are linear in s,t. Thus each
two-by-two minor is a homogeneous quadratic in s,t. If any minor
is nonzero, solve that quadratic on the projective line and check
the other rows. This gives at most two candidate line pairs for
the prescribed P,R. Split and subgroup checks follow selection.

The ratio labeling is injective on each pencil through a rational
curve point. Two distinct lines in that pencil with equal ratios
would span the two-dimensional evaluation space of the exceptional
pencil through C. This would force the curve point to equal C,
which lies off the curve. If every minor vanishes identically,
all p+1 source lines have a unique companion in the other pencil.
This can occur only when P and R are on the one extra line in the
exceptional class. Each pencil contains the exceptional pencil's ratio
from its line through C. Coincidence under ratio negation then forces
both pencils also to contain the extra line with the opposite ratio.

The selector matched direct pencil enumeration for all 38,624
ordered subgroup-point pairs over the 32 calibrations. The counts
were 19,036 with no solution, 110 with one, and 19,478 with two.
No coincident pencils occurred. There were six distinct opposite-ratio
pairs with both triples in H, counting each pair once per calibration.
Only one admitted a prescribed anchor on each line. The replay grades
splits with a complete toy incidence table and supplies no cost advantage.

### Shared rank across sums and product classes

Give each subgroup factor-base point one log column shared across
all target sums. For each sum Q, subtract a reference row from
the other rows for Q. The resulting rows constrain the auxiliary logs
alone. Reduce the reference row against the combined auxiliary row
space. Its target is uniquely determined exactly when the residual
auxiliary coefficients are zero.

On ten synthetic fibers with four active calibrations each, the
census grouped 1,970,928 eligible triples by coordinate sum and raw
product. It retained 7,069 rows in 3,209 nontrivial collision classes.
These rows carried 1,118 target instances. Shared rank determined
1,052 of them. Using only rows at each target's own sum determined
13. Every recovered scalar was verified by multiplication on the
curve. The targets and anchors are selected from an enumerated toy
subgroup. The census does not model the cost of obtaining the factor
base or the targets.

Twenty controls per calibration sampled unrestricted fixed-sum triples,
preserving the observed row count per target, the number of anchored
entries, and the number of distinct unknown entries in each row.
The controls averaged 1,051.9 identified target instances and total
auxiliary rank 1,282.8 across the panel, against rank 1,284 for the
product-selected rows. The collision construction gives links across
classes and sums. The matched census leaves an end-to-end advantage
over ordinary relation selection unestablished.

### Sparse cofactor-projected pencils

Assume #E(F_p)=hr with r prime and gcd(h,r)=1. For a target Q=[k]G,
apply [h] to every rational point of a split divisor whose sum is Q.
Each factor lands in H and the projected sum is [k]([h]G). Distinct
rational points may now share a factor-base column. The target scalar
stays k when the projected generator is [h]G.

For a known anchor D, list its h lifts D+K for K in ker[h]. Translate
each lift by −C₀ and join it to the pencil center. Each line already
contains one known point of the cubic, so dividing the intersection
cubic by that point's factor leaves a quadratic. A rational split
produces a row with at least one anchored log after cofactor projection.
The replay samples the small kernel through [r] applied to random
rational points. The selector receives the generator and curve order
as inputs and does not build a complete subgroup table.

Store the remaining log variables up to sign, with their signs in the
rows. Each row has at most two unknown occurrences. Along a spanning
tree of the resulting graph, each variable is a signed component
root plus an affine expression in k. Closing edges and one-variable
rows then give constraints in that root and k. Eliminating the root
decides whether a connected component determines k. The replay
cross-checks these decisions by a separate modular elimination and
verifies recovered scalars by multiplication on the curve.

For consecutive anchors 0,±1,…,±m, this graph also bounds the scalar
certificates. If a solving component contains at most L variables,
tree expressions have integer target coefficients of magnitude at most
L−1 and constants of magnitude at most m(L−1). A closing or
one-variable row consequently has a root coefficient of magnitude at
most 2, target coefficient at most 2L−1, and constant at most
m(2L+1). Eliminating the root between two such rows gives a certificate
bk+c=0 modulo r with 0<|b|≤8L−4, |c|≤4m(2L+1), and b nonzero modulo r.
A fully anchored row also satisfies the bound with L=1. Thus components
of bounded size L can recover at most O(mL²) scalar values from the
consecutive-anchor interval, independent of how the geometric pencil
chooses its edges. This argument does not apply to the same number of
anchors spread across the scalar group.

The [native replay](ulmer_trace/README.md) uses consecutive anchors on
fourteen toy fibers and additionally uses spread anchors on the four
largest. An ordinary random external center gets the same anchor lifts
and target inputs. The surface and ordinary arms both split the two
residual factors and solve the same signed log system. The baseline
builds a reusable baby-step table and checks the same targets.

Across 704 target and anchor-budget instances, the surface pencil
recovered 217 scalars and the ordinary pencil 225. Each solved 131
instances using multiple rows without a fully anchored row. On the
four largest fibers and 96 common targets, the square-root-sized
anchor collection improved from 3 to 17 recoveries for the surface
pencil when spread across the scalar group. The ordinary control
improved from 7 to 22. Both short anchor collections recovered zero
targets on those fibers. In the larger spread-anchor run the surface
pencil used 228,590 query group additions. Baby-step giant-step used
2,291 and solved all 96. The counters exclude separate field-operation
costs and are independent of the replay's grading work.

### Active pencils have symmetric cubic monodromy

Work over F_p with p>3. For the active point X and rational center C
above, let λ:E→P¹ be projection from C. The chord through X and X+T
is a line in the pencil over F_(p²). Frobenius squared swaps its two
distinct degree-two intersection points and fixes the third. Neither
of the swapped points can be tangent to this chord, since conjugacy
would make both tangent and give intersection degree at least four.
The chord gives an unramified transposition in the cubic incidence
cover over F_(p²).

The geometric monodromy is a transitive subgroup of S₃, hence either
cyclic of order three or S₃. In the cyclic case the splitting field
could enlarge its constants by at most degree two. After extending
constants to F_(p²), only the cyclic group would act on the roots of
an unramified fiber. The chord transposition excludes this case.
The active projection therefore has geometric and arithmetic group S₃.

Let s be the number of geometric simple branch values and v the number
with a triple point. Riemann–Hurwitz on E gives s+2v=6. Since the
geometric group is S₃, the quadratic sign quotient is nontrivial and
must ramify over P¹, so s is 2, 4 or 6. The degree-six Galois closure
Y is geometrically connected. Riemann–Hurwitz gives
2g(Y)−2=−12+3s+4v=s, so g(Y)=1+s/2.

If S counts unramified rational lines with three rational points, each
contributes six rational points to Y. The other unramified lines
contribute zero. The ramified contribution is bounded by 3s+2v.
Hasse–Weil gives

```text
p+1 − (2+s)√p − (3s+2v) ≤ 6S ≤ p+1 + (2+s)√p.
```

In particular 3S of the rational curve points lie on unramified split
lines. Their proportion is 1/2+O(p^(-1/2)), uniformly over active
calibrations. This counts distinct intersections and excludes the
bounded set of rational points on ramified lines.

### Restricting the incidence to a subgroup coset

Let H have order r and index h in E(F_p). The map π−1 factors as
E → E/H → E. Its second map ψ has degree h and is étale. On rational
points ψ has image H with h preimages per point. Indeed, if R maps
to a rational point of E/H, then πR−R lies in H. Conversely for a
point of H one can choose a preimage under π−1 and its image in
E/H is rational.

The projection Y→E is a double cover. It is ramified at the simple
point above each transposition branch value, for s geometric branch
points in total. Pull back along ψ translated by a rational coset
representative D. The result remains geometrically connected because
étale pullback preserves these branch points. Its genus is 1+sh/2.
Comparing its rational point count with #E(F_p) bounds the sum over
D+H of the double cover's rational fiber size minus one by
(s+4/h)√p in absolute value. Deleting the points over branch values of
λ removes at most 2s+v inputs. Thus if U(D+H) counts coset points on
unramified split lines, then

```text
|U(D+H) − r/2| ≤ (s/2+2/h)√p + 2s+v.
```

For bounded h this gives asymptotically half split incidence on every
large-subgroup coset. The small cofactor lift sets used to choose
individual anchored lines are cosets of ker[h], which this uniform
estimate does not cover.

The native replay evaluates the sextic discriminant of the plane cubic
on each line of the pencil. It checks the quadratic-field transposition,
branch multiplicities, the rational root counts and both incidence
bounds. Six j=0 controls project along horizontal lines. Their cubic
in the x-coordinate becomes x'³ plus a constant, so the order-three
automorphism acts within fibers. On these controls the known cyclic
projection has no transpositions. Active centers on the same curves
still satisfy the S₃ test.

Across 80 active calibrations and 80 ordinary matched centers, each
arm had 77 projections with six simple branch values and three with
four simple values and one triple point. The six cyclic controls had
three triple points and zero simple branch values. On the four largest
toy fibers, active centers put 160,596 of 322,432 rational point
instances on unramified split lines, or 49.81%. Ordinary centers put
160,545 on such lines, or 49.79%. The active arm had 140 fully split
cofactor lift sets out of 40,304, compared with 156 in the ordinary
arm. The within-lift split-pair counts were 279,440 and 279,950.
Within-calibration permutations with the same split incidence give
aggregate expectations of 279,973.8 and 279,789.5, respectively.
These counts describe the fixed panel. The uniform subgroup bound
gives no bound on the small lift sets selected by a particular anchor.

### Splitting patterns across the small cofactor kernel

Let K=ker[h] on the rational group of order hr, with gcd(h,r)=1.
Assume the active projection has six simple branch values. Its residual
double cover over E then has a simple branch divisor B of degree six.
Let I(P) indicate that the line through the center and P meets E in
three distinct rational points. Set e(P)=2I(P)−1.

The residual discriminant can be tested directly on the cubic. If
F is its homogeneous equation, write

```text
F(sP+tC) = t (a s² + b st + c t²)
a = ∂_C F(P),  b = ∂_P F(C),  c = F(C).
```

The section b²−4ac is quadratic in P and quartic in C. On the affine
chart it is A(x)+B₁(x)y, with deg A≤3 and deg B₁≤1. Its quadratic norm
A(x)²−(x³+(1+t)x²+tx)B₁(x)² describes its finite roots. When the norm
has six separate roots, the associated ordinate is −A/B₁ in the
degree-six quotient algebra. Addition by a nonidentity U∈K and a gcd
test then count the common points of B and B−U over an algebraic
closure. The replay handles affine denominators at x=x(U) by direct
point addition. It also separates the case of a shared x-coordinate
with two branch points, using their quadratic ordinate algebra.

The replay certified disjointness for all 56 active calibrations
over the fourteen cofactor fibers. It checked 520 nonidentity
translations, including one active calibration with a paired
branch x-coordinate. The matched ordinary arm passed on 54 of 56
calibrations. Its other two had four overlapping translations and
four shared branch points in total. Both arms passed on the sixteen
calibrations from the four largest fibers.

If the translates B−U are pairwise disjoint, the product of residual
discriminants for any nonempty J⊂K defines a geometrically connected
double cover of E with 6|J| simple branch points. Its genus is
1+3|J|. Hasse–Weil bounds the associated rational character sum
by (4+6|J|)√p. Replacing the normalized cover characters by e adds
at most 24|J|, since each sign can change only over the at most
12 rational points on branch lines.

Expand the indicator of a prescribed sign pattern on (P+U)_(U∈K)
as a product of (1±e(P+U))/2. The empty term counts #E(F_p)/2^h.
The character-sum bounds on the other terms give, uniformly for
any pattern, an error at most (3h+4)√p+12h in the count of
rational representatives P. For an all-split pattern this divides
by h, so the number M of fully split lift sets satisfies

```text
|M − r/2^h| ≤ (3+4/h)√p + 12.
```

If k_j is the split count of the j-th lift set, the two-factor
terms also give

```text
|4 Σ_j(k_j−h/2)² − hr| ≤ (h−1)(16√p+48).
```

For fixed h, good centers therefore have the expected binomial
incidence and variance to leading order. The estimates concern
all lift sets or uniform representatives. Finding selected lift
sets that create independent log relations is a separate cost.

### Exceptional active calibrations

For a fixed Legendre fiber and kernel, one certified center suffices
to bound the exceptional active calibration set. The zero divisor of
the discriminant on E×P² has class 6[point]+4H, where H is the
hyperplane class on the center plane. Every center gives a nonzero
section. For an external center this follows from separability of
the degree-three projection, and for a center on E it follows from
smoothness, since the discriminant there is the square of a nonzero
polar line.

For each nonzero U, intersect this divisor with the corresponding
translate and project to the center plane. They have no common
component if one center has disjoint branch sets, since the
intersection would otherwise dominate the plane or contain whole
fibers. The pushforward of the intersection has degree 48. The
repeated-root condition has the same degree bound, using the
derivative along E on the zero divisor and the trivial canonical
bundle of E. The union of bad center loci thus has degree at most 48h.

The chord X,X+T uses sections of degree six on E. Its Frobenius
conjugate has degree at most 6p, so their intersection map to the
center plane has degree at most 6(p+1) after removing base points.
A successful active calibration ensures that the image is outside
the bad locus generically. At most 288h(p+1) active calibration
points can then map into it. The active torsor has #E(F_(p²))
points, at least (p−1)², so the exceptional fraction is O(h/p)
on fibers admitting a witness. This result leaves deliberate
selection of exceptional centers open.

### Selecting an active overlap center from coordinates

Let W be a rational cofactor point of order four and take a rational
R for which neither R nor R+W is a flex. Intersect the tangents at
R and R+W and keep the intersection C if it lies off E. The residual
branch points of these two lines are −2R and −2R−2W. They differ by
the nonzero cofactor point 2W, so this construction forces an overlap.

To test that C admits an active calibration, use coordinates on
E/⟨T⟩, with α=1+t,

```text
u = x+t/x,   v = y(1−t/x²),   v² = (u+α)(u²−4t).
```

The chord through X and X+T has slope u(u+α)/v and intercept
−2t(u+α)/v. Thus a center [C_z:C_x:C_y] on that chord gives

```text
(u+α)(C_x u−2t C_z)² − C_y²(u²−4t) = 0.
```

An active calibration has u in F_(p²) outside F_p, since its lift
discriminant u²−4t is nonsquare in F_(p²). This also forces C_y≠0.
Factor the incidence polynomial of degree at most three and take its
irreducible quadratic factor, if present. Test u²−4t for a nonsquare
in F_(p²). For a passing root, compute v from the chord equation and
lift x as a root of x²−ux+t in F_(p⁴). Set y=v/(1−t/x²).
The quadratic Frobenius acts by (x,y)↦(t/x,−ty/x²), which is
translation by T. The chord is nonrational, so it and its Frobenius
conjugate meet at C. This verifies the inverse selector by coordinates.
The fixed-degree factor, exponentiation, and square-root operations
have polylogarithmic bit cost once the field is represented. The
selector checks a supplied candidate R. No density theorem for
passing candidates is used.

On the fourteen toy fibers, the native census tried 3,344 rational
points and produced 3,310 valid external tangent intersections.
The inverse accepted 802 distinct active centers. This is a census
on the specified panel. The inverse also accepted all 80 previously
constructed active calibration centers on the incidence panel.
The sparse rank mode instead samples R
directly and reuses the first successful center on each fiber. For
any target Q with C₀=[3^-1]Q, the mark A=−X−C₀ gives that same
center and retains the active condition.

### Which overlap shapes change splitting patterns

The disjointness condition can be weakened. If one cofactor orbit of
geometric points meets the six-point residual branch divisor exactly
once, each nonempty translate product still has a simple branch in
that orbit. Its degree-two cover is geometrically connected, with
genus at most 1+3|J|. The previous splitting-pattern bounds hold using
the same character-sum argument, since the signs agree outside the
union of the translated branch-line exceptions.

The certificate counts such singleton points by removing those that
occur in a branch intersection with any nonidentity translate. Of the
802 selected centers, 787 had a complete degree-six branch model.
Every one of those 787 retained a singleton. Even the centers with
six ordered branch overlaps still passed this condition. The other
15 models were outside the certificate's coordinate conditions.

If every cofactor orbit instead has even branch support, the norm to
E/K has even divisor. Its quadratic cover of E/K is unramified and
gives a constant splitting sign on the odd subgroup image of E(F_p).
Indeed a geometrically connected unramified double cover has genus
one and admits a rational point by Hasse. After translating the
origins it is an isogeny, so its rational image is a coset of a
subgroup of index at most two. A geometrically disconnected cover
gives a constant sign as well. Thus this case would force a parity
of the number of split points on each lift set avoiding branch lines.
There was no such certified center on this panel.

### Sparse rank at the selected centers

The cofactor replay reused one selected active overlap center per
fiber and one fixed ordinary external center in the same chart. The
target, anchor and lift budgets matched. Across 704 target-budget
instances the selected and ordinary arms recovered 225 and 226.
On the 96 larger spread-anchor inputs they recovered 23 and 20.
The selected arm used 232,148 query group additions on those inputs.
Baby-step giant-step used 2,291 query additions and solved all 96.
The query comparison excludes the center selector's field operations
and the separate fixture grading work. Deliberate overlap selection
therefore gives a coordinate construction, while the measured sparse
log recovery remains above the square-root baseline.

An end-to-end advantage over the generic square-root baseline remains
open. The current sparse construction needs a higher yield of independent
target constraints at much lower total cost.

### Target coverage of fixed-center sparse selection

Fix an active center with six simple branch values. Let B be the
residual branch divisor on E and suppose B has a singleton in a
cofactor orbit. Fix m distinct rational anchor lifts D and a known
factor base of a projected points up to sign, including the identity
if it is used. Each line for target Q=[3]P goes through S=D−P and
the fixed center. Retain split rows and project by [h], as above.
The target inputs in this bound exclude scalars already anchored.

Write Y_D for the residual double cover over the variable P. The
two residual factors R₁,R₂ and S are the three root maps of the
S₃ closure, so each maps Y_D to E with degree two. In the group law
R₁+R₂+S=O. Before projection the factor maps are F_i=R_i+P=D+R_i−S.
The degree parallelogram identity for maps to an elliptic curve is

```text
deg(f+g)+deg(f−g)=2deg f+2deg g.
```

It gives deg F_i=6. Consequently deg(F₁+F₂)+deg(F₁−F₂)=24.
Neither map is constant. The sum is [3]P−D of degree 18 and the
difference has degree six.

The branch set of Y_D over the variable P is D−B. If two sets
D−B and D′−B coincide, translation by D′−D preserves B. The sum
of the six geometric points of the conic divisor B then gives
[6](D′−D)=O. For
distinct projected anchor values this is impossible because the
projected group has prime order r>3. For equal projected anchors,
D′−D is a nonzero element of K, and preservation of B would
contradict the singleton orbit. The two quadratic extensions are
therefore distinct and their normalized product is connected.

On this product, a factor map from either cover has degree 12.
The sum and difference of one map from each have degrees totaling
48. Neither is constant, since the deck involution of one cover
would then fix its factor map while swapping its two distinct
residual roots. For rational factors, projected equality up to sign
means that the corresponding sum or difference lies in the rational
kernel K of size h. The unramified target counts for a collision
are thus bounded by 24h for a single line and 48h for a pair of lines.
Hitting a known projected anchor costs at most 12h per line and
anchor. These counts use the two residual orders on the double
covers, so they include either choice of an individual factor.

Each line has at most 12 target parameters over branch values.
Outside those parameters and the counted coincidences, each row
has two fresh auxiliary log columns. Keeping the equations fixed
while changing the target log is then possible by changing one
fresh variable per row. Hence the number of target scalars that the
selected rows can determine is bounded by

```text
(24h+12)m + 48h binom(m,2) + 12h a m.
```

For bounded h, constant success on uniform targets requires
Ω(√r) fixed lifts and known anchors combined. This is a coverage
bound on the stated inputs. It does not measure the cost of a
batched evaluator given an implicit list of that size.

The collision-profile mode tested every nonanchored target on the
fourteen toy fibers, with one same-anchor lift pair and one
distinct-anchor pair per fiber. It found 97 and 112 targets in
the candidate union, out of 10,496 in each arm. One target was
determined by the rows, and it lay in the union. The analytical
bound is much looser than these observed small-list counts.

### Conditional extension to moving centers

For a center map C(P) of projective degree d, the line through C(P)
and S=D−P has degree at most d+3 after removing base points. Its
incidence with a fixed factor point generically has that degree.
Subtracting the known root graph leaves the residual point map of
degree at most d+2. If the residual cover is connected, its
projected-factor map before [h] therefore has degree at most d+6
by the same degree identity. The sum of its two conjugate factors
has degree 18. Their difference has degree four times the common
factor degree minus 18, which cannot be zero. A generically
nontangent line map has
at most 6(d+3) parameters with tangent lines, since the tangent
image of a plane cubic has degree at most six.

For pairwise distinct quadratic residual extensions, this gives
the analogous coverage bound with the per-line 24h, per-pair 48h
and per-anchor 12h replaced by 4h(d+6), 8h(d+6), and 2h(d+6),
respectively, and the branch allowance replaced by 6(d+3).
Thus bounded-degree motion with separate covers preserves the
square-root scaling. The argument below handles shared residual
covers with the same connectedness and nontangency assumptions.

### Shared residual covers and systematic duplicates

For two fixed lifts D and D′, possibly with different active
centers, suppose their quadratic residual extensions agree over
the geometric target function field. The normalized product then
has two components, each isomorphic to one double cover over P.
On either component write F and G for one residual-factor map from
each pencil before projection, and σ for the simultaneous deck
involution. Their two row sums are

```text
F+σF=[3]P−D,   G+σG=[3]P−D′.
```

A constant factor collision after projection must come from
F=±G+U, with U in the rational cofactor kernel if it occurs on
rational split fibers. Apply σ and add. The negative sign would
make [6]P constant. With the positive sign, D′−D=2U and both
residual factors differ by U in the same direction. After
multiplication by h, the anchors and the two residual factors
agree, so the two signed equations are identical.

If the sum or difference is nonconstant, its preimages of the
rational kernel are bounded by its degree times h. For fixed
centers, F and G each have degree six on either shared component.
The two degrees for their sum and difference total 24, so the
two components contribute at most 48h exceptional targets per
pair. A constant map outside the kernel gives no projected
collision. This gives the same coverage bound after duplicate
rows are removed. The distinct-cover and shared-cover cases
together treat any fixed collection of active centers, including
those with triple branch values and those without a singleton.
The same reasoning removes the distinct-cover assumption in the
bounded-degree moving-center estimate, since the two components
have the corresponding degree bounds there as well.

For fixed centers the persistent aliases have a geometric
description. Let S₀,S₁,S₂ be the generic intersections of the
first pencil line. Under the constant difference U above, the
second pencil line with S₀ as the known root passes through
S₀+2U,S₁−U,S₂−U. Permute S₀ and S₁ in the S₃ closure. Because
the second center is fixed, the two resulting lines agree at
that center and at S₂−U. Their union contains S₀−U,S₁−U,S₂−U
and S₀+2U. The differences of distinct original root maps are
nonconstant, so these can fit on one cubic section only if
[3]U=O. Thus the centers and lifts differ by the same
three-torsion translation τ_(-U). Conversely a three-torsion
translation preserves the plane embedding from |3O|, so it
gives exactly this shared-cover construction. A rational
translation also preserves the active marking condition.

The native replay tested 56 active calibrations across seven
synthetic fibers with rational three-torsion in K. For all
1,216 nonzero target instances the three-torsion control matched
split status. All 592 split rows matched both the unprojected
translation and the projected signed equation. Adding the
second row gave no new target rank. The matched order-four
control gave 21 projected row coincidences and zero literal
translations of split residual pairs. These finite coincidences
are consistent with the nonconstant collision allowance.

Disconnected individual residual covers, identically tangent
moving lines and unbounded-degree center motion require separate
arguments. The shared-cover classification concerns systematic
projected collisions within the connected-cover model.

### What the embedding degree means for this lane's reference

`r | p²+1` gives `p² ≡ -1 (mod r)`, so `ord_r(p) = 4`, matching the record's
"embedding-degree-four subgroups" and the replay's `πB=[p]B`; the lane's reference is
the MOV / Frey-Rück transfer into `μ_r ⊂ F_{p⁴}*`, not the square-root baseline. [DERIVED-UNCERTIFIED]
### Split and tangent moving lines

Fix the anchor lift D and put S=D−P as before. In the geometrically
split case, the residual roots are two morphisms R₁,R₂ from the
target curve E to E. If Frobenius interchanges the two maps, they
cannot both give rational points on a nontangent rational line.
If both are rational maps, their projected values
[h](R_i(P)+P) belong to H on all rational inputs.

Form the symbolic columns by identifying factor maps that agree
globally up to sign after projection. Substitute globally known
anchor labels. The resulting signed equations have constant
coefficients and constants. For every P in H they are consistent
with the scalar of [3]P, by taking the actual logs of the projected
maps at that P. Thus the permanent row system cannot determine that
scalar. Keeping a coordinate-selected subset of its rows cannot
change this conclusion. A solution needs a target-specific
coincidence between distinct signed columns or with a known anchor.

If every residual map is rational over F_p, a pure split schedule
has a stronger count that is independent of the algebraic degree.
A morphism E→E is a translation plus an endomorphism. After
cofactor projection its restriction to the rational prime-order
subgroup is affine in the subgroup scalar. Two signed columns
either agree for all of H or have at most one equality for each
relative sign. Fold the permanent equalities on H into the same
symbolic system. With 2m factor occurrences and a known anchors,
at most 2 binom(2m,2)+4am targets can then give any new equality.

An identically tangent rational line through the moving S must
be tangent at S. Otherwise its unique repeated residual point R
would be rational over the target function field and satisfy
[2]R=−S, which is impossible because the left-hand map has degree
divisible by four and the right-hand map has degree one. Tangency
at S gives residual maps S and −2S, another split schedule. This
argument concerns rational lines on E. Selecting a half-point on
the finite subgroup alone need not extend to such a rational map.

### Mixed bounded-degree schedules

These cases can be combined with the connected-cover bound. For a
connected residual cover, write d_R for the common degree of its
two conjugate residual maps. The difference R₁−R₂ has degree
4d_R−2, since their sum is −S of degree two. Hence even after
cofactor projection the two factor maps differ nonconstantly.
A connected factor cannot therefore agree globally up to sign
with a map pulled back from the rational target curve. Among
connected rows, permanent matches give duplicates as above.
After deduplication each such row outside the finite coincidence
set has fresh auxiliary columns. It cannot constrain the target
when combined with the permanent split-row system.

Here is a uniform, deliberately loose count. For each rational
line schedule L_i(P), let ℓ_i be its projective degree in the
dual plane and let L=max ℓ_i. Incidence with a generic fixed
factor point has degree ℓ_i. Removing the known root graph leaves
residual maps of degree at most ℓ_i−1 on their normalized
components. The target map on each component has degree at most
two. Thus F=R+P has degree at most 2(L+1). A pair of residual
covers has at most four normalized product components. On each,
the pulled factor maps have degree at most 4(L+1), so the sum
of the degrees of their sum and difference is at most 16(L+1).
The rational cofactor kernel contributes at most h preimages
per degree. The same count applies to pairs within one line.
Globally constant members of these comparisons are already
accounted for in the signed row system.

For a non-tangent schedule, at most 6L parameters give tangent
lines, using the degree-six bound for the tangent image of E.
Known anchor hits cost at most 8h(L+1) per line and anchor.
Thus with m fixed line maps and a known signed anchor columns,
the number of recoverable nonanchored targets is bounded by

```text
6Lm + 64h(L+1) binom(m+1,2) + 8h(L+1)am.
```

For bounded h and L, constant target coverage requires square-root
scaling in the combined input counts. This analysis counts a fixed
list of bounded-degree rational line maps. It leaves high-degree
implicit representations and adaptive construction of new line maps
outside the bound.

### Affine cycle and tangent control

The replay uses four split lines whose unprojected factor sums,
including the anchor term, have the pattern below. It adds a line
tangent at S=−P.

```text
O   + P     + 2P       = 3P
G   + P     + (2P−G)   = 3P
−G  + (P+G) + 2P       = 3P
O   + (P+G) + (2P−G)   = 3P
O   + O     + 3P       = 3P
```

The four split line maps are projections through O or G and
have degree two. The tangent map has degree at most six.
The permanent cycle leaves the target unknown. In the replay,
writing P=[s]G, the nonanchored coincidence candidates were the
nine values −2, −1, −1/2, −1/4, 1/5, 1/4, 1/2, 1, 2 modulo r.
Only s=−1/2 and s=1 gave enough actual column identifications
to recover the target using the full schedule. The coordinate
replay verified this across all 10,496 nonanchored targets on
fourteen toy fibers. It processed 52,480 split rows, with 126
targets showing a finite coincidence and 28 recoveries.

Sampling one external center per line and applying the active
inverse admitted 13,135 rows, including 2,634 tangent rows.
This subset recovered four targets, all within its 49 accidental
collision cases. These are affine-coordinate controls on fixed
schedules. No solver speedup is inferred from their finite recoveries.

### Descent of the active center selected by the target

Fix a smooth square Legendre fiber over F_p with p>3, its
rational two-torsion point T=(0,0), and a fixed active marking A
with π²A=A+T. Write Q=[3]P with P in the rational prime-order
subgroup H of order r>3. The original target-dependent selector
uses the chord through X=−A−P and X+T and intersects it with its
Frobenius conjugate. For rational P, the conjugate is the chord
through Y=−πA−P and Y+T.

For variable P in E, define C_A(P) by intersecting those same
two chord maps with fixed calibration points A and πA. This is
the algebraic extension of the selector on rational inputs.
Coefficient conjugation, with P held as the variable, takes the
first chord map to the second and the second back to the first,
since π²A=A+T exchanges the endpoints of the first chord. Thus
C_A descends to F_p and is invariant under P↦P+T.

The line through Z and Z+T has homogeneous coordinates given by
the cross product of two degree-three plane embeddings of E.
Their images are distinct at every geometric point. The cross
product therefore gives a morphism with hyperplane pullback
degree six. Its fibers consist precisely of T-orbits. Two
distinct T-orbits on one chord would give four distinct points
on a line section of a smooth cubic.

Set δ=A−πA. If 2δ=O, then δ would be in E[2], which is rational
on this fiber. Applying π would give π²A=A, contrary to the
active marking condition. In particular the two chord maps
have distinct values at every geometric P, since Y−X=δ lies
outside {O,T}. Their cross product has no basepoints, so the
hyperplane pullback of C_A has degree 6+6=12.

For every fixed rational anchor lift D, let S=D−P. The selected
line L_D(P) is the line through C_A(P) and S. If C_A(P)=S, then
S lies on both chords. It cannot be any of the four endpoints,
since that would make one of A or πA rational. The third point
of the first chord is 2A+2P−T and that of the second is
2πA+2P−T, with multiplicities allowed. These points differ
because 2δ≠O. Thus the center and anchor maps never meet,
and the line has dual-plane hyperplane pullback degree
12+3=15 over F_p.

The mixed bounded-degree estimate now applies directly to the
original selector with fixed calibrations and lifts. For m such
line maps, a known anchor columns and rational cofactor size h,
it bounds the recoverable nonanchored target count by

```text
90m + 1024h binom(m+1,2) + 128ham.
```

For bounded h, recovering a constant fraction of targets through
this fixed schedule requires m+a=Ω(√r). This is a coverage
bound in the number of fixed input maps and columns. It leaves
adaptive calibration selection and implicit evaluation of
larger schedules open.

The native replay uses 56 calibrations across the fourteen
synthetic cofactor fibers. It checks all 84,304 inputs in H and
H+T against the original rational center formula, including
externality and torsion periodicity, and checks 252,912 lines
for the fixed lifts O, T and G. The 448 nonrational quadratic
inputs check Frobenius equivariance of the descended center and
each line, and torsion periodicity of the center. At each such
input, applying point Frobenius directly to the first chord
gave a different center. This confirms the distinction between
coefficient descent and pointwise Frobenius off the rational
target domain.

### Endomorphism-dependent calibrations and degree

On an ordinary fiber, any algebraic calibration map from E
to E has the form A(P)=A₀+α(P), with α an endomorphism.
Every geometric endomorphism on an ordinary finite-field
elliptic curve commutes with Frobenius and is therefore
defined over the prime field. For a rational target P the
condition π²A(P)=A(P)+T then reduces to the same condition
on A₀. With B=1+α, the active chords give center C_(A₀)(B(P))
and the known root is still S=D−P. The choice B=0 recovers
the fixed-center pencil and B=1 recovers the original
moving pencil.

For nonzero B, replace C_(A₀)∘B by C_(A₀)∘π^j∘B with j>0.
The center and all selected lines
are unchanged at every rational target. The center now
has hyperplane pullback degree 12p^j deg B. Before removing
common zeros with the known root, the line cross product
has degree 12p^j deg B+3. There are at most 36 geometric
basepoints. The original center map meets the cubic in a
divisor of degree 36, since its image contains an external
rational point. Each center value on the cubic equals
S(P) for at most one P. The new center map has zero
differential, while the known-root map is an immersion.
In an affine chart around a common value, at least one
coordinate difference thus vanishes to order one. Each
basepoint costs exactly one degree. Consequently the line
degree is 12p^j deg B+3−b_j with 0≤b_j≤36, even though its
rational row system is independent of j. Multipliers
congruent modulo r also give identical subgroup inputs to
the center. A large geometric degree alone gives no lower
bound on the number of distinct rational relations.

The adaptive replay uses two fixed active calibrations and
four fixed lifts O,T,G,G+T on each cofactor fixture. It
compares B-multiplier pairs (0,0), (1,1), and (1,⌊√r⌋)
on the same 10,496 nonanchored targets. The pairs recover
9, 7, and 10 targets, including 4, 3, and 4 recoveries
that need both pencils. The branch or signed-column
coincidence counts are 553, 568, and 574. Replacing the
larger multiplier by its sum with r or composing it with
π⁵ preserves every checked center and hence the same
projected equations.

The three arms take 783,808, 805,770, and 877,618 query
group additions, respectively. Matched baby-step giant-step
replays all targets in 247,757 query additions with 272
setup additions. The counters omit finite-field arithmetic
and grading. This comparison uses the frozen multiplier
pairs and two calibrations per fiber. It leaves open
selectors that choose among calibrations based on the
target coordinates.

### Forced joins with an available projected factor

Write Q=[3]P and use a known anchor lift D. Suppose a projected
factor V=[h]F is already available and a line is chosen through
the known point D−P and the forced factor lift F−P. When these
points coincide, take the tangent there and count multiplicity.
The third point is 2P−D−F by the plane-cubic sum law. After
translating each point by P and projecting by h, the row is
exactly

```text
[h]D + V + ([h]Q − [h]D − V) = [h]Q.
```

This row is unchanged when either representative is shifted by
a cofactor-kernel point. Direct group arithmetic can construct
the projected row using only Q, the projected anchor, and V.
Testing whether the chosen line can be admitted through an
active center selects a subset of these same direct rows.
The statement applies also when the known anchor and available
factor are chosen adaptively from earlier projected rows. Generation of a first new factor from an unforced line
and equations from extra marking labels remain open.

The replay selects up to 24 targets per fiber. An original
active pencil supplies the first unknown signed factor. For
each of the two signs, the geometric arm forces both lifts
differing by T and uses the fixed anchor lifts O,T,G,G+T.
The direct arm constructs the row by the displayed formula.
The replay verifies the geometric row for each distinct
line by solving for its two residual factors. One sampled
external point per line is tested with the active inverse.

Of 286 target instances, 268 supply a seed factor. Each of
the 4,202 forced lines gives exactly the direct projected
row, and 1,026 lines pass the sampled active-center test.
After deduplication against the seed rows, the full direct
schedule adds 778 rows and the admitted schedule adds 531.
The seed rows solve three targets, the full direct system
24, and the admitted system 14. Every recovery occurs on a
subgroup of order at most 61. The comparison uses the same
seed rows in all arms and accounts for center inversion
only by the number of attempts.

### Where the transfer reference crosses the square-root baseline

`transfer_cost/` prices this reference with the repository's own number
field sieve constant: the transfer overtakes `1.3*sqrt(r)` at `log2 p ≈ 126.4`
(cofactor 1) and `131.8` at this panel's cofactor 8, and at `p = 2^256` it
costs about `2^86.8` against `2^126.9`. This family is therefore in the
standard pairing-transfer easy class from roughly 132-bit `p` upward. [pcc:unverified]

### Block evaluation of the weighted marking

Let V(X)=∏_(j=0)^(r−1) x(X+[j]G)^j. The normalized weighted
character for target Q is (V(A+Q)/V(A))^((p²+1)/r). The two
unnormalized evaluations retain the earlier divisor obstruction.
A blocked computation reduces their evaluation cost.

Choose width b and write j=qb+i with 0≤i<b. Define

```text
U(Z)   = ∏_(0≤i<b) x(Z+[i]G)
U_t(Z) = ∏_(0≤i<b and bit t of i is set) x(Z+[i]G).
```

At Z=X+[qb]G a full block contributes
U(Z)^(qb) ∏_t U_t(Z)^(2^t). Compute the final partial block
directly. All products stored in setup are unweighted and have
degree O(b). This is the baby-step and giant-step polynomial
product approach used for faster Vélu evaluation, with separate
products for the binary digits of the marking exponents.
[Fast Vélu evaluation](https://eprint.iacr.org/2020/341)

For P=(u,v), the addition formula gives the numerator of x(Z+P),
over denominator (x−u)², as

```text
(x+u)(xu+a₄) + 2a₂xu − 2yv.
```

Here x,y are the coordinates of Z on y²=x³+a₂x²+a₄x. The i=0
factor is x. A product tree builds each numerator as a pair
of polynomials in x representing N₀(x)+yN₁(x), using the cubic
equation to reduce y². The denominator stays a square of a
polynomial in x. Active X is of degree four and translations
by rational subgroup points preserve this property. The
denominators are therefore nonzero. So are the marking values,
because the sole zero of x is rational.

At the g=floor(r/b) giant points, the polynomial remainder tree
evaluates all numerator and denominator polynomials. Its leaves
are the degree-four products over Frobenius conjugates of the
giant x-coordinates. These products lie in F_p[x] even when
some conjugates repeat; each corresponding x-coordinate is a
root. Each polynomial evaluation uses fast monic division by
reversal and power-series inversion. The setup requires
O(log b) balanced products of degree O(b) and the query requires
O(log b) multipoint evaluations of degree O(b) at g degree-four
inputs. With fast polynomial multiplication these are
soft-O(b) setup and soft-O(b+g) work per evaluation, including
the direct tail and exponentiations. Taking b=ceil(√r) gives
soft-O(√r) work for the weighted character evaluation. This
bound is for the evaluator, before finite-field scalar recovery.

The generator law follows from cycling the weighted product.
V(X+G)/V(X)=x(X)^r/∏_j x(X+[j]G), and x(X)^(p²+1)=t on the
active orbit. After raising to (p²+1)/r the ratio is independent
of the starting point on that orbit and belongs to μ_r.

The replay compares 42 exact values on fourteen toy fibers,
with shifts 0, 1 and floor(r/2). The generator multiplier is
nonidentity on all fourteen sampled calibrations and satisfies
the shift law. The direct baseline uses a suffix product,
which evaluates all powers with two multiplications per
nonzero index aside from the group walk. Across the 42 queries
it used 31,572 group additions and 2,937,780 extension-field
multiplications. The blocked path used 1,029 group additions
and 284,676 extension multiplications in queries, with 258
and 21,880 in reusable setup. It also used 177,708 packed
integer products in queries and 4,962 in setup. These units
are reported separately. The derivation bounds the evaluator
at soft-O(√r), and the replay checks exactness. The existing
pairing-transfer fixture is the scalar-recovery reference for
this embedding-degree-four family.

### Support of shifted marking characters

Fix one active A and a prime-order subgroup H=⟨G⟩. Choose a
generator ζ of μ_r for describing labels. Write a_j in F_r
for the exponent of the reduced mark
(x(A+[j]G)/x(A))^((p²+1)/r) in this generator. A product of
shifted marks with fixed exponents e_j gives, up to a known
constant, the label b_k=∑_j e_j a_(k+j) at target [k]G.

In the group algebra R=F_r[τ]/(τ−1)^r, put
A(τ)=∑_j a_j τ^j and B(τ)=∑_k b_k τ^k. Then
B=A·∑_j e_j τ^(-j). The constant sequence is represented
by (τ−1)^(r−1), and the index sequence by
−τ(τ−1)^(r−2). A nonconstant affine output therefore has
valuation exactly r−2 at τ=1. If v is the valuation of
A, the exponent polynomial must have valuation r−2−v.
When v≥r−1, a nonconstant affine output is impossible.

A polynomial with m nonzero coefficients at distinct
indices modulo r has valuation at most m−1. Otherwise
its first m Hasse derivatives at 1 would vanish. The
coefficient matrix is invertible by the Vandermonde
determinant, since the polynomials binom(j,i) for
0≤i<m give a basis in j of degrees below m. Hence the
minimum number of nonzero exponents for a nonconstant
target character is exactly r−1−v when v≤r−2. The exponent
polynomial (τ−1)^(r−2−v) attains the bound. In particular,
a nonidentity generator multiplier in the full weighted
construction is equivalent to v=0. In that case every
exponent vector giving a nonconstant character is itself
affine and uses r−1 marks.

There is also a geometric bound on every correlation,
including correlation with the trivial character. Set
d=p²+1 and let u be the normalized rational product in P
before raising to d/r. Coefficient conjugation by π²
inverts u, so it defines a map to the norm-one torus
obtained by restriction of scalars from F_(p²) to F_p.
Write u₀ and u₁ for its first two split coordinates over
the algebraic closure. In these coordinates Frobenius
sends (a,b) to (b^(−p),a^p). The Lang equation with value
(u₀,u₁) has a^d=u₁^p/u₀ after eliminating b. Its order-r
quotient is the Kummer cover z^r=u₁^p/u₀. The character
of order r on the torus gives the trace of the corresponding
rank-one sheaf, up to the choice of generator.

For a shifted mark with exponent nonzero modulo r, the
divisor of u₁^p/u₀ has coefficients ±2e_j and ±2pe_j
in the four translated orbits based at −A, T−A, −πA,
and T−πA. These orbits are disjoint. In fact
δ=A−πA satisfies πδ=−δ−T. If δ were in H+⟨T⟩,
it would be rational and [2]δ=T, which is impossible
in H+⟨T⟩. Together with T outside H this accounts for
all possible intersections. There are exactly 4m
geometric branch points when m exponents are nonzero
modulo r. The listed points are nonrational.

Twisting by a character of E(F_p) uses an unramified
rank-one sheaf from the Lang isogeny of E. The twist
retains its 4m tame branch points and stays geometrically
nontrivial. On the punctured genus-one curve, the
Grothendieck–Ogg–Shafarevich formula gives dimension 4m
for compactly supported first cohomology. Deligne's
weight bound gives a trace-sum bound of 4m√p.
Restricting the sum to H averages the same bound over
the characters of E(F_p)/H after extending the given
character of H to E(F_p). Thus for every character ψ of H,

```text
|∑_(P∈H) χ(u(P)) ψ(P)^−1| ≤ 4m√p.
```

An exact target character up to a constant has correlation
r with one ψ. Thus it needs m≥r/(4√p), which is Ω(√r) at
bounded cofactor. This is a support bound for fixed shifted
products. The block evaluator can still use fewer operations
than evaluating every term individually.
[Deligne, La conjecture de Weil II](https://doi.org/10.1007/BF02684780)

The same geometric estimate applies to several fixed active
calibrations. Absorb every rational shift into its calibration
point. Since π²A=A+T, each such point has a four-point
Frobenius orbit. On rational inputs the marks of conjugate
calibrations are successive p-th powers. Fold the four
exponents into e₀+pe₁−e₂−pe₃ modulo r. A surviving orbit
contributes its four branch points, and distinct orbits give
disjoint point sets. The estimate then uses the number of
surviving orbits in place of m. A product with every orbit
canceled is the constant identity.

The native replay checks 112 sparse products across 28
calibrations on the fourteen cofactor fibers. Exact branch
support is 4m throughout, and the numerical correlations
with every subgroup character are below the bound. For
32 products the bound is strictly below r. None of the
112 gives an exact character. In 27 calibrations v=0,
and the minimum requires r−1 marks. The remaining
calibration at p=157 has v=1. There the usual index
weights give a constant, while the 15-term minimal
product gives a nonconstant character. All 28 minimum
controls match the formula. The replay enumerates the
finite-field log labels for grading and checks the Frobenius
label equality at all 21,076 orbit inputs.

### Low-ramification norm-one readouts

Let u be any fixed rational map from the target curve to
the same norm-one torus. Suppose u is defined throughout
the rational subgroup H. As above, let v=u₁^p/u₀ and let s
count the geometric points at which the Kummer cover z^r=v
ramifies. If s>0, extend the rank-one sheaf across every
unramified point before applying the character-sum argument.
Twists by characters of the rational curve group have the
same ramification. The bound on each correlation on H is
s√p, so an exact target character requires s≥r/√p in this case.

The same argument bounds partial agreement. For any fixed
phase in μ_r and any character of H, expand the agreement
indicator into the r powers of their label ratio. The
zeroth power contributes one point after division by r.
Each nonzero power has the same s branch points, since r
is prime. Hence there are at most 1+(1−1/r)s√p agreements
with a given affine character. At bounded cofactor,
agreement on a constant fraction of H therefore needs
Ω(√r) branch points in the ramified case.

When s=0, write div(v)=rD over K=F_(p⁴). The degree-zero
divisor D is rational over K. Its class Z in E(K) is killed
by r. The difference D−[Z]+[O] is a principal K-rational
divisor, so v is a constant times a Miller function f_(r,Z)
times an r-th power over K. For any rational offset R for
which both evaluations are defined and nonzero, reduction
on the divisor [R+Q]−[R] therefore gives

```text
(v(R+Q)/v(R))^((p⁴−1)/r) = Tate_K(Z,Q).
```

Here Q is rational and the second pairing argument is the
class of that degree-zero divisor. At a rational point,
u₁=u₀^p and u₀^(p²)=u₀^(-1), so v=u₀^(-2). If
χ(u)=u₀^((p²+1)/r), then

```text
(χ(u(R+Q))/χ(u(R)))^4 = Tate_K(Z,Q).
```

The factor four follows from −2(p²−1)≡4 modulo r, since
p²≡−1 modulo r. Four is invertible modulo r. The rational
Frobenius component of Z pairs trivially with rational Q,
by choosing a rational degree-zero evaluation divisor.
Only the complementary component can contribute to the
normalized value. This identifies the value of an unramified
readout. Computing its class from a description of u may
require separate work.

For a control, start with the Miller function f_(r,B) and
form u from its π² coefficient conjugate divided by itself.
Then the class from the Kummer formula is
p(π³B−πB)−(π²B−B). It is O when B is rational and [4]B when
B is on the complementary p-eigenspace. The native companion
to the existing transfer fixture checks both cases on all 72
synthetic fibers. It uses offsets T and T+G, and moves each
by the same nonzero target. All 288 normalized label ratios
match the Tate comparison. The complementary arm has
nonidentity values on every fiber, and the rational arm has
the identity. The replay checks equality of the readouts
without solving for the target scalar.

### Adaptive sheets of an algebraic marking lift

Let ρ:C→E be a finite separable map of degree b between
smooth geometrically connected curves over F_p. Let C have
genus g and let a rational norm-one marking on C have s
geometric branch points in its order-r Lang cover. For
a query P in H, a selector may choose any rational lift
above P where the marking is defined. Write M for the
number of rational source points above H, so M≤br.

Fix a character ψ of H and extend it to an order-dividing-r
character of E(F_p). Let L be the marking's rank-one sheaf
and L_ψ the Lang sheaf of that extension. If
L ⊗ ρ*L_ψ^−1 is geometrically nontrivial, so are its
nonzero powers below r. Pulling back cofactor characters
does not cancel this nontriviality, since their orders
are prime to r. All these twists have the same s tame
branch points. Apply the trace-sum bound on C and average
over the cofactor characters to restrict to ρ^−1(H).
Expanding the agreement indicator in the r powers of the
label ratio then bounds the number of agreeing lifts,
and hence the number of targets with any agreeing lift, by

```text
M/r + (1−1/r)(2g−2+s)√p.
```

The bound holds for every fixed phase multiplying ψ.
It allows any coordinate-based choice of lift. In particular,
a prime-to-r isogeny between curves of rational order hr
has at most h rational kernel points. Its restriction
over H therefore gives M/r≤h, even if the isogeny is
presented as a long tower of larger geometric degree.

In the exceptional case, the marking sheaf is geometrically
the pullback of the target Lang character. Write v_C for the
marking's Kummer function and v_E for a Kummer representative
of that character over K=F_(p⁴). Then v_C differs from
ρ*v_E by a geometric r-th power. Taking the norm shows
that N(v_C) differs from v_E^b by an r-th power over the
algebraic closure. In particular div(N(v_C)) is divisible
by r, since the character on E is unramified. The quotient
ρ*N(v_C)/v_C^b is an r-th power up to a constant over K.
Indeed the divisor of a geometric r-th root is K-rational,
so a principal generator descends by Hilbert 90.
Consequently, normalized labels at rational lifts agree
after b-th powering with the label from the torus norm
on E. The latter has the unramified pairing formula above.
For r coprime to b, this identifies the normalized
readout as a pullback of the base pairing on its domain.

The replay uses two quadratic covers of the square
Legendre fiber. On the genus-one normalization of w²=x,
the equation is v²=(w²+1)(w²+t) and (x,y)=(w²,wv).
Every nonzero point of H has square x because it is
a double and the duplication formula gives x([2]P)
as a rational square. Both points above infinity are
rational as well. The genus-two control is obtained from
w²=x−c with c=x(G). Here the cover branches at ±G.

Let α be the x-coordinate of an active mark with four
distinct conjugates. Use u=(w+α^(p²))/(w+α). Its Kummer
function has eight simple branch points, two above each
of the four conjugate w-values, on either source curve.
Across a pair of sheets the exact torus norm is

```text
N(u) = (α^(2p²)−(x−c))/(α²−(x−c)).
```

The replay checks the norm at 31,624 finite lifted targets
across 56 toy cover instances. The genus-one arm has two
lifts at every one of 21,076 targets. The genus-two arm
has at least one lift at 10,604. The grader tries every
nonzero slope and every phase. It compares the smaller
square root with an oracle that can choose either sheet
for each target. Among the four largest fibers, even
the oracle matches at most 14 targets per genus-one
instance and nine per genus-two instance. These are
agreement counts. The grader obtains subgroup indices
from toy enumeration.

### Rank of bounded-degree branch-conditioned pencils

Let P range over the target curve E and Q=[3]P on the
rational order-r subgroup. Allow each of m row families
to choose a rational point of a finite separable cover
X_i→E of degree at most d<r. Its row has a fixed projected
anchor and two factor points obtained from morphisms
X_i→E followed by [h]. Their point sum, including the
anchor, is [h]Q. Let e bound the degrees of the two
unprojected factor maps in every family. Let B count the
excluded target values, including the cover branch loci.

For a pair of factor slots, compare the two maps on every
normalized component of the fiber product of their covers.
The total degree of each pullback is at most de across the
components. The sum of the degrees of the difference and
sum maps is at most 8de by the degree parallelogram bound
for morphisms to E. Each nonconstant map can hit the
rational cofactor kernel at at most h points per degree.
Constant matches are permanent on their component.
The same count applies to two different lifts of a single
slot by taking the fiber product of a cover with itself.
For a known signed anchor, comparison against its rational
cofactor lifts costs at most 2he per factor slot and anchor.

Choose any collected rows over a target outside these
finite coincidence sets and the excluded values. Their
lifts lie on a common component Y of the fiber product.
All signed column identifications used by the rows are
permanent identities on Y. Each cover has degree below r,
so its Galois closure has degree dividing d_i!, where d_i
is the degree of that cover. The compositum of the normal
closures has degree prime to r. This also holds for the
degree n of Y→E.

For each symbolic factor column, trace its point map from
Y to E by summing over a generic fiber. This gives a
morphism E→E. Subtracting its value at the identity gives
an endomorphism. Do the same in the point-sum identities
for the rows. Constants disappear and the traced target
becomes [3hn]P. Evaluate the identities at G and apply a
linear functional on E[r] that takes [h]G to 1. The resulting
scalar assignment solves the homogeneous signed row system
with target coefficient 3n, which is nonzero modulo r.
Thus the permanent identities leave a direction in target
rank on every common component, even components with very
few rational points.

With a known signed anchor columns, the number of targets
at which the selected rows can determine their target
scalar is at most

```text
B + 8 h d e binom(2m+1,2) + 4 h e m a.
```

For bounded h,d,e and B growing at most linearly with the
number of families, constant coverage requires square-root
scaling in the combined row-family and anchor counts. This
argument treats point-sum rows for a fixed family of covers.
The proof allows selection among rational branches.
For rows of different arity, the same comparison uses
the total number of factor slots in place of 2m. Fixed
integer multiplicities in the rows are preserved by the
trace.

The branch-conditioned replay first selects the active
line through −P. When it splits, write R₁,R₂ for its
rational residual points. The adaptive arm uses active
centers indexed by P+R₁ and P+R₂. The matched arm uses
P+G and P−G. Both arms keep the seed row and try the same
fixed lifts O,T,G,G+T at the secondary centers.

Each secondary family has degree at most four over the
target curve, since it uses two successive quadratic
residual covers. The original line map has degree 15, so
on the first cover an unprojected translated factor has
degree at most 32. Composing it with the degree-12 center
map and taking the line through the known root gives
degree at most 12·32+6=390 in the dual plane. The next
residual factor has degree at most 390. After adding P,
its degree is at most 2(390+4)=788. The branch locus
is bounded by the line degrees and the degree-six tangent
locus. A family consisting entirely of tangent lines has
only degree-one reduced residual components. Thus the
adaptive selector meets fixed degree bounds for the rank
estimate.

On 10,496 nonanchored toy targets, both arms use the same
5,229 split seed rows, with two seed-only recoveries. The
adaptive arm adds 20,866 distinct rows and 41,221 fresh
signed columns. The matched arm adds 20,798 and 41,083.
Their full row systems recover eight and fourteen targets,
respectively. Both leave every target on the four largest
fibers undetermined. Conditioned on the seed, the adaptive
queries use 324,606 group additions and the matched queries
use 324,034. These are bounded two-stage comparisons.
Recursive selectors whose depth grows with the input have
a different cover degree and remain open.

### Recursive and recentered factor selection

A recursive selector can take the translated factor U of
an earlier row as its next center input. Its cover degree
can grow exponentially with the number of root choices.
For these quadratic residual constructions the degree of
a common normal closure remains a power of two. Inductively,
take the normal closure of the earlier steps and adjoin
all the conjugate square roots for the next step. This
enlarges the normal closure by a power of two. Composita
of any finite collection of these normal closures still
have 2-power degree. Thus the common-component trace
argument about permanent column identities still gives a
nonzero target direction for odd r, even when the degree
bound used in the coincidence count grows with depth.

A second arm also moves the target translation from P to
P+U. After projecting and subtracting [3h]U, the new row
has the original target [3h]P. The point [h]U is a prior
factor column, and its coefficient in this row is −3.
This can give a third unknown column in one row. The
trace argument still applies with these coefficients.
The replay uses modular elimination in two pivot orders
for these weighted rows.

The three arms keep the same first split line and try
L=ceil(log2 r) further centers. The fixed schedule uses
P+[j]G. Each recursive arm takes an unused raw factor
from a depth-first frontier, falling back to [j]G if the
frontier is empty. Both use P+U as the next center input.
One keeps P as the line translation, and the other uses
P+U. The six secondary anchor lifts are those of O, G
and [ceil(√r)]G using O and T in the cofactor kernel.
Known shift scalars and the spread anchor are available
in all arms. Every recovered target is checked by group
multiplication.

The native replay covers 10,296 nonanchored targets,
including 5,116 shared split seeds. Both recursive arms
reach dependency depth 12. At the full budget, the fixed,
recursive-center and recentered arms recover 100, 110
and 96 targets. On the four largest fibers the counts are
9, 10 and 1 of 9,968. The arms use 2,601,577, 2,597,893
and 2,828,485 secondary group additions, plus 224,320
common seed-query additions and 464 reusable setup
additions. Baby-step giant-step solves the entire panel
with 245,110 query additions and 272 setup additions.

For each target the replay also checks the latest pencil
prefix that fits its individual cold baby-step giant-step
addition budget. This includes the pencil setup and seed
additions, while root tests and rank updates remain separate
costs. Only 85, 69 and 75 secondary attempts across the
panel fit this addition cap in the three arms. No arm
recovers a target within the cap. These are exact group
operation counts for the frozen schedules, before pricing
field arithmetic and linear algebra.

### Tame degree-r lifts and elliptic factor maps

Consider a smooth curve C with a tame cyclic degree-r
map onto a base curve, for odd prime r, and assume the
cover ramifies. Let F:C→E′ be a separable map of degree e
to an elliptic curve. Work over the algebraic closure,
and form the compositum M of the function subfields from
the deck conjugates of F. Either F descends to the base,
or e satisfies

```text
r ≤ 2e²+3.
```

Here is the genus bound behind this estimate. Start with
one elliptic subfield L and adjoin the other subfields
only when they enlarge the compositum. Write n_i for
the degree of the current compositum over L. If a step
has degree a_i, then n_(i+1)=a_i n_i. Its degree over the
new elliptic subfield is also n_(i+1), since both original
elliptic subfields have index e in the full function field.
The Castelnuovo–Severi bound gives

```text
(g_(i+1)−1)/n_(i+1) ≤ (g_i−1)/n_i + a_i.
```

The starting genus is one. The final n divides e, and
the sum of the step degrees is at most their product n
when there is at least one step. Thus g(M)≤e²+1, including
the case with no steps. The prime-order deck group acts
on M, and a ramification point of C gives a fixed point
of that action. If it acts nontrivially, tame
Riemann–Hurwitz gives g(M)≥(r−1)/2. If it acts trivially,
every conjugate subfield lies in the base field and F
descends. This concerns the geometric degree of the map.

On the Legendre fiber, take w^r=x/u with t=u² and
r | p²+1. Since r is odd, it is coprime to p−1.
For each finite rational target with x nonzero, the root
is computed by the exponent r^(-1) modulo p−1 in F_p.
The cover has genus r and is ramified above O and T.
Its normalized equation is
s²=u w (u w^r+1)(u w^r+t). This is squarefree because
the three factors have distinct roots and p does not
divide r.

Adjoin v²=f(u w), where f(x)=x(x+1)(x+t). The two
quadratic subfields over the w-line are distinct, since
their branch degree differs. The composite has degree
2r over the target and a degree-two map to the elliptic
factor W=(uw,v). The two quadratic subfields share the
branches at zero and infinity. Their other branch points
overlap in two additional points exactly when u^(r−1)
or u^(r+1) is one. Hence the composite genus is 2r+1
or 2r−1, respectively, by the degree-four tame
Riemann–Hurwitz count. The trace of W through the
quadratic step is zero, since its two signs are W
and −W. This explains why this factor map does not
directly give an additive readout of the target.

The permanent row-rank check can also be phrased without
a restriction on the cover degree. For a common cover
Y→E, let ρ_*:J_Y→E be its map on Jacobians. If G has a
lift in J_Y[r], evaluate the homogeneous point identities
on that lift and apply a linear functional taking [h]G to
one. This produces a scalar direction with target
coefficient 3. The trace argument above is one way to
obtain such an r-torsion lift.

For the degree-2r composite, factor ρ_* through the
quotient by the connected component of its kernel. The
quotient is an elliptic curve E₀, followed by a separable
isogeny φ:E₀→E. The map to E₀ has connected kernel on the
Jacobian and surjects on r-torsion. If the degree of φ
were divisible by r, the remaining curve map to E₀ would
have degree at most two. Since φ is étale, this cannot
account for the ramification index at least r over the
original Kummer branch points. Hence φ has degree prime
to r and ρ_* is surjective on r-torsion. Further
quadratic residual covers preserve surjectivity, by
pushforward after pullback on their Jacobians. This gives
the nonzero homogeneous target direction for permanent
signed row identities on either quadratic lift sign.

For a general common component defined over F_p, a
missing target direction has a strong restriction on
its rational image. If G is outside ρ_*J_Y[r], the
r-primary part of E₀(F_p) maps trivially under φ,
because E₀ is isogenous to E and has the same order hr.
Differences of rational points on Y pass through
E₀(F_p). Their projected images therefore have zero
r-component, so that component has at most one target
value in H. This concerns permanent identities within
a component, leaving isolated column coincidences open.

The normalization by u makes the root of the torsion
translate of P equal to 1/w. Thus the two signs of W
and their T-translates give identical sets of active
centers. The replay tests this identity, then takes
lines from both centers through the same four lifts
O,T,G,G+T after translation by −P. A control replaces
the root exponent by a nearby distinct unit modulo
p−1, excluding the reciprocal and identity aliases.
It preserves the torsion reflection and uses the same
quadratic coordinate test.

On 10,496 nonanchored synthetic targets, the r-th-root
arm admits 5,120 targets and recovers three. The matched
control admits 5,238 and recovers three. On the 2,548
shared admissions the recovery counts are two and three.
Neither arm recovers a target on the four largest fibers.
Within the per-target cold baby-step giant-step addition
cap, the two arms try 6,344 and 6,465 centers and give
zero recoveries. The replay counts the field multiplications
of the coordinate lift separately from group additions.
The proof and the comparison leave open the construction
of a lift with nonzero cross-trace and independent rank.

### Matched controls at large embedding degree

The active marking and the point-sum selector have separate
order conditions. A nonidentity T=(0,0) over F_p has an
active lift A with (π²−1)A=T, because π²−1 is a separable
isogeny. Applying π² again gives π⁴A=A. The x-coordinate
then has the form uζ with ζ^(p²+1)=1 on a square Legendre
fiber. This supplies the same active pencil construction
for other rational subgroup orders.

The reproducible panel keeps the four largest existing
fibers as references. For each of the same two field
primes, it counts the first 96 square parameters in a
seeded shuffle. It matches each reference to the closest
prime subgroup order with cofactor eight and embedding
degree at least 64, using distinct j-invariants. The
reference embedding degree is four throughout. The
four matched degrees are 794, 2392, 886 and 886.
In these controls μ_r is absent from F_(p⁴), while the
active mark and rational point-sum rows are still defined.
The bounded-cover rank argument uses the latter point
maps and remains applicable without the degree-four
condition.

The replay retains fixed shifts, recursive centers and
recentered sums with the same logarithmic attempt budget.
Each pair shares the marking seed 20261208 plus the
pair index. The panel builder checks curve and generator
orders, and the replay independently checks embedding
degree and every recovered scalar. The two curves of a
pair use the same field and cofactor with nearby subgroup
orders, so their enumerated target counts can differ.

At the full budget, the fixed-shift, recursive-center and
recentered arms recover 15, 16 and zero of 9,968 targets
on the degree-four references. On the large-degree controls
they recover 13, 11 and two of 9,986. The shared seed admits
4,999 and 4,927 targets, respectively. On the large-degree
controls, the arms use 2,538,102, 2,539,002 and 2,765,526
secondary group additions, plus 237,180 common query
additions and 176 common setup additions. The generic
control recovers all 9,986 targets in 244,750 query and
202 setup additions. Neither embedding-degree group has
a recovery within the corresponding per-target cold
addition cap.

### Matched ordinary point-sum controls for pencil rank

A split transcript can repeat signed columns simply
because every secondary row is anchored and sums to the
same target. To test rank at the observed row yield, keep
the exact seed triple and the first recorded primary
anchor of each distinct secondary triple in the fixed-shift
and recursive-center arms. Match equality of the two
projected residuals and equality of either residual with
the primary anchor. In a second control, also match the
number of residual points already in the known anchor
set. Individual labels and inter-row signed collisions
remain free.

For each row with primary anchor B, draw a subgroup point U
and complete the triple with [h]Q − B − U. Enforce the
row conditions and exclude triples already present,
including the seed. Place rows with small admissible pools
first, then draw uniformly from the remaining choices for
each row in order. The resulting transcript is a
sequential conditional sample. The toy subgroup lookup
serves only to construct and grade the controls. Each
accepted triple is checked for its target sum, and both
signed solving and sparse elimination check recovered
scalars against the target point.

The eight fibers, marking seeds and logarithmic attempt
budget are inherited from the embedding panel. The seed
admits 4,999 degree-four targets and 4,927 large-degree
targets, with zero seed-only solves. The table gives
surface recoveries and the range of 16 control totals.

| Embedding degree | Pencil arm | Surface | Anchor and multiplicity | Also known residual count |
| --- | --- | ---: | ---: | ---: |
| Four | Fixed shifts | 15 | 7–18 | 14–17 |
| Four | Recursive centers | 16 | 5–17 | 16–21 |
| Large | Fixed shifts | 13 | 7–19 | 10–13 |
| Large | Recursive centers | 11 | 7–20 | 11–14 |

All transcripts drew without a restart. The surface
recovery counts lie within all matched ranges, and three
of the four stricter controls have mean recovery counts
at least as high as the surface. The strongest apparent
gain within the stricter comparison is on the large-degree
fixed-shift arm, where 13 surface recoveries compare with
a mean of 11.125 and a maximum of 13. These ranges describe
the sampled controls. Exchangeability between the surface
and control transcripts remains unproved.

This comparison fixes row yield and measures the rank
contribution of the selected rows beyond these local
statistics. The earlier cost control counts group additions
and gives zero surface recoveries within the corresponding
generic addition caps. A
comparison for the recentered arm would also need to
account for any unknown signed columns carried by the
correction points.

### Signed row witnesses with one spread anchor

Let $r>3$ be prime and take signed logs relative to the
projected generator. For the fixed-shift and recursive-center
replays, use the fixed known scalar set
$K=\{-a,\ldots,a\}\cup\{-b,b\}$ with $a=\lceil\log_2 r\rceil$
and $b=\lceil\sqrt r\rceil$. The primary anchors have
scalars in $A=\{0,1,b\}$. Here integers and group
multiples are read modulo $r$.

Each row has target log $k$ on the right and at most two
unknown occurrences on the left. Suppose two rows with two
distinct unknown signed columns determine $k$. Their
unknown coefficient vectors must be proportional, because
two independent vectors allow a solution for every $k$.
The nonzero entries are ±1, so proportional vectors have
ratio ±1. Ratio +1 cancels the target coefficient as well,
so the ratio is −1. Their residual point pairs are negatives
of each other and adding the rows gives $2k=a_1+a_2$
with $a_1,a_2\in A$. Since the target is outside $K$,
the primary anchors must differ. This witness therefore
covers at most three target values per fiber in this
replay. Two rows on one unknown column obey
$(d-c)k=dA_1-cA_2$, where $c,d\in\{\pm1,\pm2\}$ are
their coefficients and $A_i$ are their known scalar sums.

The signed-component argument also extends the earlier
consecutive-anchor bound to one spread anchor. Assume each
component has at most $L$ unknown variables. Every tree
edge has two distinct unknowns with coefficients ±1 and
one known point. Express each tree variable in terms of
a root log $x$ as $\pm x+u k+v+w b$. The path from the
root gives $|u|,|w|\le L-1$ and $|v|\le a(L-1)$.
Every original constraint after substitution has the form
$\rho x+B k+C+D b=0$, with
$$
|\rho|\le2,\qquad |B|\le2L-1,\qquad
|C|\le a(2L+1),\qquad |D|\le2L+1.
$$
A component determines $k$ if some constraint with
zero root coefficient has nonzero target coefficient
modulo $r$, or a pair of constraints eliminates the root
and has nonzero target coefficient. Otherwise its
constraints allow a root for every $k$. Disconnected
components share only $k$, so a solving transcript has
at least one such component or a fully anchored row.

In the pair case the two root coefficients are each
bounded by two. The resulting condition $B' k+C'+D'b=0$
has $0<|B'|\le8L-4$, $|C'|\le4a(2L+1)$,
$|D'|\le4(2L+1)$ with $B'\ne0\pmod r$. The same bounds
cover the single constraint and fully anchored cases.
For fixed anchors, each admissible coefficient triple
allows at most one target log. Hence the union of targets
solved by transcripts with component size at most $L$
has size $O(aL^3)$, regardless of the selector.
There are at most $1+6a$ rows at the full budget in this
replay, so $L\le2(1+6a)$ and the number of candidate
values is $O(\log^4 r)$ for this fixed anchor policy.

The count also gives a condition on pooling rows from
target multiples. If each right-hand side is $m_i k$
with $|m_i|\le M$, the same tree proof multiplies the
bound on $|B'|$ by $M$ and leaves the bounds on $C'$
and $D'$ intact. All such transcripts together can
therefore recover at most $O(aML^3)$ target values.

For a fixed interval and $d$ spread scalars, replace
$D'b$ by $\sum_{i=1}^d D'_i b_i$. Each known point
contributes at most one unit to the vector of spread
coefficients, so $\|D'\|_1\le 4(2L+1)$. For
$R=4(2L+1)$ there are at most
$2^d\binom{R+d}{d}$ possible signed vectors. At
$a,L=O(\log r)$ and $d=o(\log r)$ this factor is
$r^{o(1)}$, using
$\binom{R+d}{d}\le(e(R+d)/d)^d$ for $d\ge1$.
For target multiples with $M$ bounded by a fixed
power of $\log r$, the remaining factors are
polylogarithmic. The number of recoverable targets
therefore remains $r^{o(1)}$ for a growing list of
spread anchors in this range.



### Witness counts on the matched embedding panel

The audit tests all row subsets in increasing size through
size three and checks each chosen witness by signed solving
and sparse elimination. For larger witnesses it checks an
inclusion-minimal subset. Equal-size witnesses are ordered
lexicographically by subgroup residues. The known scalar
lookup is the same toy grading tool as in the matched rank
control. The audit also repeats the full rank test after
removing the seed.

| Embedding degree | Pencil arm | Surface recoveries | One row | Two rows |
| --- | --- | ---: | ---: | ---: |
| Four | Fixed shifts | 15 | 14 | 1 |
| Four | Recursive centers | 16 | 16 | 0 |
| Large | Fixed shifts | 13 | 10 | 3 |
| Large | Recursive centers | 11 | 11 | 0 |

All 51 one-row witnesses consist entirely of known points.
Two of the four remaining surface witnesses use opposite
coefficients on one unknown signed column. The other two
have two unknown columns and meet the midpoint restriction.
Every surface recovery persists when the seed row is removed.

The fully known targets lie in $(A+K+K)\setminus K$.
For the four fibers at the smaller field prime this set
has 125 values per fiber, and for the four at the larger
prime it has 126. The two-column midpoint set has
three values on each fiber. An undoubled one-column pair
has opposite signs, so its target lies in
$\tfrac{1}{2}(A+A+K+K)\setminus K$, with 176 or 179
values on these fibers. These candidate sets come from
the known anchors and ordinary group arithmetic.

Across 16 stricter control runs there are 891 recovery
instances, including 816 one-row witnesses, 17 undoubled
one-column pairs, two doubled pairs, 47 two-column pairs,
eight three-row witnesses and one four-row witness. Three
control instances need the seed row. These totals count a
target again when it recovers in multiple replications.
The full surface and control recovery counts agree with
the earlier matched receipt in every fiber and arm.

### Private columns and rank in recentered rows

A recentered row in the projected subgroup has scalar form
$a_i+x_i+y_i-3u_i=k$. Here $a_i$ is the primary anchor,
$x_i,y_i$ are the two residual logs, and $u_i$ is the
correction log. Substitute known anchors, fold signs,
and collect equal columns. An unknown column with a
nonzero coefficient in exactly one row is private to
that row. Any solution of the other rows extends by
solving that one row for the private column, for every
allowed target log. Repeating this elimination preserves
the set of possible $k$. A fully known row remains in
the core even though it has zero unknown columns.

The weighted core also gives an anchor count bound.
Keep the interval and one spread scalar from the earlier
argument, and let $L$ bound the number of retained rows
in each component connected by unknown columns. A
component that determines $k$ has nuisance-column matrix
of rank $s$ and augmented rank $s+1$ after appending the
target column. Choose $s$ independent nuisance columns
and $s+1$ rows on which the augmented minor is nonsingular
modulo $r$. Its signed nuisance cofactors give an integer
row combination that cancels every unknown column mod
$r$ and leaves a nonzero target coefficient. Every
nuisance row has Euclidean norm at most five, from two
residuals and the correction of weight three. Hadamard's
inequality bounds each cofactor by $5^s$. The sum of
their absolute values is at most
$W=(s+1)5^s\le L5^{L-1}$.

Write the resulting certificate as $Bk+C+Db=0\bmod r$,
where $b$ is the spread scalar and $a$ is the interval
radius. Each row has target coefficient −1, and the
absolute sum of all known coefficients is at most six.
Consequently $|B|\le W$, $|C|\le 6aW$ and $|D|\le 6W$.
A fully known row gives the same bound with $W=1$.
Different components have disjoint nuisance variables.
If each permits every target, their union does too, so
a solving transcript has a certificate in at least one
component. For fixed anchors there are at most $O(aW^3)$
possible target logs from all such transcripts. With
$a=O(\log r)$ and $L=o(\log r)$, this count is
$r^{o(1)}$. Thus constant coverage with this anchor
policy requires some core components with at least
order $\log r$ rows. The bound depends on surviving
components and is independent of the generated row count.

There are two small closure cases that constrain a
constructive search. If two rows with three unknown
columns determine $k$, their nuisance vectors are
proportional. Each has two entries of magnitude one
and one of magnitude three. A common magnitude-one
position makes the ratio ±1, and the nonzero target
coefficient forces it to be −1. The magnitude-three
positions coincide, so separating correction labels
from residual labels preserves the pair's cancellation.
If a recovery needs both a three-column row and
residual-correction reuse, it needs at least three rows.

For a three-row pattern, take sibling correction points
with logs $u+v=k$ from the zero-anchor seed. If their
weighted rows have opposite residual pairs, adding
those two rows gives $2k=a_1+a_2-3(u+v)$, hence
$5k=a_1+a_2$. For $r>5$ and the three fixed primary
anchors this pattern can recover at most six distinct
target values. It gives a concrete rank condition for
a shared core, with a fixed finite target set.

### Correction reuse on the frozen panels

The replay checks rank before and after private-column
removal in both pivot orders. It also checks three
subsystems of the same transcript. One keeps rows with
at most two unknown columns. One keeps rows whose
correction log is known. The third gives every unknown
correction a separate column from the same point used
as a residual, preserving shared signed correction
labels across rows. Full-rank recovery that disappears
in this third system uses residual-correction reuse
somewhere in its transcript.

| Panel | Targets | Full | At most two columns | Known correction | Isolated correction | Within cold cap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original cofactor | 10,296 | 96 | 73 | 49 | 56 | 0 |
| Matched degree four | 9,968 | 0 | 0 | 0 | 0 | 0 |
| Matched large degree | 9,986 | 2 | 2 | 2 | 2 | 0 |

On the original panel private-column removal leaves
1,211 of 185,296 distinct rows and 272 of 172,505
three-column rows. The largest original core component
has 19 rows. Forty of the 96 recoveries depend on
residual-correction reuse. Of those, 23 require at least
one three-column row. All such recoveries occur at subgroup
orders at most 113. Separate residue-based elimination
and integer minor checks verify all 98 successful
transcripts and their three controls. Of the 40 original
correction-dependent recoveries, 27 require at least
four rows. The two matched recoveries each have a
fully known weighted row.

On the eight matched fibers, only 101 of 366,197
distinct rows survive. Every retained row has at most
two columns and the largest component has two rows.
Both matched recoveries survive all three controls.
The recentered arm recovers zero targets within the
cold generic addition cap.

### Direct completion from the recentered point bank

Fix the projected target $[h]Q$, the three primary
anchors, the correction points used by the frozen
recentered transcript, and a signed point bank. The
bank contains the seed and generated factors, all
known anchors, and the correction points, closed
under negation. For a primary anchor $B$, correction
$U$ and bank point $X$, the weighted point sum fixes
the other residual exactly as
$Y=[h]Q+[3]U-B-X$. Look up $Y$ in the same bank and
deduplicate the projected triples. This enumerates
every possible row using these points and corrections,
so it gives a rank upper bound for any selector
restricted to the same bank. The coordinate path uses
only forward group operations and point comparisons.

We complete the bank from the split seed alone, from
two secondary centers, and from the full logarithmic
schedule. The seed-only path takes the seed's factors
and the identity as correction choices. A fourth path
uses the full bank with correction zero and keeps
only the seed as its starting row. For the conditional
control, each random bank has the full bank's size and
retains the known points, seed pair, and actual
corrections with their signs. It samples the remaining
signed labels uniformly without replacement. Only
the controls use the enumerated subgroup lookup.

On each path, charge the setup and the group additions
for the generation prefix and the direct operations
through the first successful rank test. The prefix
includes adding the projected seed factors to obtain
the projected target used for completion. The grading
comparison uses the earlier cold baby-step giant-step
budget for that target. Field operations, membership
tests and elimination are unpriced. Exhaustive
completion work and the first successful prefix
are recorded separately.

| Panel | Nonanchored targets | Split seeds | Original full replay | Seed completion | Two-center completion | Full completion | Zero correction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original cofactor | 840 | 406 | 95 | 180 | 189 | 406 | 176 |
| Matched degree four | 512 | 266 | 0 | 24 | 36 | 266 | 16 |
| Matched large degree | 512 | 255 | 0 | 20 | 23 | 255 | 11 |

The last five columns count recovered targets.
All eight random-bank replications recover every
admitted target on both panels. On the matched
panel, full completion gives 128,873 rows, of which
128,583 survive private-column removal, compared
with 19,110 original rows. The largest completed
component has 418 rows. Across the 521 matched
seeds, full completion reaches the first recovery
after 850,581 group additions in total, including
bank generation. Cold baby-step giant-step uses
39,019 additions over that same cohort.

One of the 44 matched seed completions fits the
target's cold addition cap. On $(p,t,r)=(18979,10609,2381)$
it uses 71 additions to obtain the seed and its
projected sum, and nine to complete the witness,
versus 81 for baby-step giant-step.
In signed scalar notation the two checked rows are
$k=9+x$ and $k=-1+x-3x$. They give $3k=17$.
For this pattern with known residual logs $a,b$ and
primary anchor zero, the identity is $3k=2a+b$,
irrespective of how the seed was generated. With the
fixed known set on this fixture, that gives an
anchor-only candidate set of 136 nonanchored targets.
More generally, if the second row uses $\sigma x$
as its residual and $\tau x$ as correction with
$\sigma,\tau\in\{-1,1\}$, then its coefficient on
$x$ is $m=\sigma-3\tau$. With primary anchor $B$
the witness satisfies $(1-m)k=B+b-ma$.
For $r>5$, the four possible denominators are
nonzero. With an interval and one spread anchor,
each set $B+K-mK$ lies in a fixed number of shifted
intervals of total size $O(\log r)$. This bounds the
coverage of this two-row pattern even if the pencil
can return such a row for every eligible target.

Across the four coordinate paths, this is the only
recovery within the cold group-addition cap.

For this same target the native marking uses two
calibration attempts, at 260 quartic-field
multiplications each. The replay's quartic
multiplication uses 25 base-field multiplications,
so calibration alone uses 13,000 base-field
multiplications. A separate prime-field baby-step
giant-step replay uses the same 81 group additions
and 1,845 base-field multiplications. Using the
binary powering convention in the fixture, an
inversion costs 20 multiplications at this prime.
There are 80 nonidentity additions, each with
one inversion and three multiplications, and the
one doubling adds five more. The one-addition
difference therefore gives no cold arithmetic
advantage over the prime-field replay.


### Cold cost of fixed-bank completion

Consider a different setting in which the bank and
probe order are chosen before the target is known.
Write $N$ for the bank size. Each fixed probe is an
anchor, correction and first residual. Its complement
moves bijectively with the target in the prime-order
subgroup, so it succeeds for exactly $N$ of the $r$
target logs. The first $T$ probes therefore give at
most $TN$ hits summed over the target group, even if
a particular query stops earlier. Each distinct row
needs at least one hit.

With the same known interval and one spread anchor,
the weighted-core bound at component size
$L=\lfloor \log(r)/(6\log(5))\rfloor$ gives at most
$O(\sqrt r\,(\log r)^4)=o(r)$ recoverable targets.
Thus, if a fixed-order completion using only probed
rows solves a constant fraction of the group,
all but $o(r)$ of those targets use more than $L$
rows in a retained component. This requires
$TN=\Omega(r\log r)$.

A cold run that materializes its point bank has
$\Omega(N)$ setup work, and $T$ probes take
$\Omega(T)$ work. Its combined worst-case cap is
therefore $\Omega(\sqrt{r\log r})$ for constant
target coverage. This argument assumes a
target-independent explicit bank and fixed probe
order. The earlier replay builds its bank from the
target and measures the generation costs directly.

### Direct completion on a bounded cover

The same completion rule also has an algebraic
restriction for target-dependent banks on low-degree
covers. Suppose the $b$ signed bank labels and $m$
allowed corrections are fixed point maps on a
connected finite separable cover $\rho:Y\to E$ of
degree $d$ prime to $r$. Let their degrees be at
most $e$, and suppose the signed bank includes the
corrections and known constant labels. The base
parameter is $P$ with
$Q=[3]P$ as before.

For each primary anchor $B$ and each choice of
correction and two bank maps, a completion tests
whether
$$
[3h]\rho+[3]U-X-Y-B=0.
$$
The degree of this map is at most $36h^2d+44e$.
Indeed, the degree bound for a sum or difference
is twice the sum of the two degrees, and
multiplication by three scales degree by nine.
Translation by $B$ preserves degree. A nonconstant
test vanishes on at most its degree in points of
$Y$. Similarly two signed labels can agree at
at most $4e$ points unless their maps coincide.
Include both signs in the bank before counting
these comparisons.

Apart from the images of those exceptional points,
all completed row equations and all signed column
identifications are permanent on $Y$. The trace
argument for a degree prime to $r$ then leaves a
nonzero target direction, including for the weighted
correction. With $s$ primary anchors, at most
$$
smb^2(36h^2d+44e)+4e\binom{b}{2}
$$
base targets can avoid this obstruction, besides
any values excluded by the point-map construction.
In particular, for fixed $h$, a polylogarithmic
bound on these degrees and counts rules out
constant coverage in this cover model. Unbounded recursive covers
remain outside that estimate.

### Incremental completion of growing point banks

At each recentered prefix, retain the available signed
bank points and every correction that has entered the
schedule. Retain both seed factors and zero as
correction choices from the start. This keeps the
correction set increasing and makes the same
candidate set available to each tested schedule.

For each primary anchor and correction, cache the
shifted target sum. A probe of first residual $X$
then determines its complement $Y$. If the bank
contains $Y$, insert the row. Otherwise keep the
probe under the missing point and insert the row
when that point arrives. Probe all current residuals
for a new correction and only new residuals for
earlier corrections. Use the lexicographically first
of the two residuals as the canonical probe for an
unordered pair.

Every combination of correction, anchor and first
residual is probed once, at the later arrival of the
correction and residual. If both residuals are
present, the row enters by the later arrival of the
pair and correction. Thus the cache produces the
same rows as a fresh completion at each prefix.
With $s$ anchors, $u$ final corrections, and bank
size $b$, the complete cache uses $s u b$ probes and
up to $O(s u b)$ pending entries. Restarting at every
prefix costs $s\sum_i u_i b_i$ probes. The replay
checks exact row-set equality and equal cumulative
additions for each cache and a fresh scan at each
of its checkpoints.

We compare two fixed online schedules starting at
the seed and after two secondary centers. Both pay
for all earlier work on their path to first recovery.
The best fresh prefix in hindsight is a comparator
that can choose where to start probing after seeing
the whole replay. We also charge only the generation
work at the earliest prefix with rank after exhaustive
completion. That is a lower bound for every probe
order restricted to this generated bank sequence.

On the eight matched curves these group-addition
counts omit an arithmetic cost that is already
decisive for the native marking kernel. With binary
powering cost $M(n)=\lfloor\log_2 n\rfloor+1+
\operatorname{popcount}(n)$, one marking attempt
uses
$$
M(p^2-1)+M((p^2+1)/2)+4M(p)+M(p^4-2)+5
$$
quartic multiplications. Each costs 25 base-field
multiplications in this implementation. One attempt
therefore costs 6,500 base-field multiplications at
$p=18979$ and 6,825 at $p=21419$. Conversely, a
prime-field baby-step giant-step schedule with
$m=\lceil\sqrt r\rceil$ uses at most
$m+\lfloor(r-1)/m\rfloor$ additions. Charging
$M(p-2)+8$ multiplications per affine addition,
including a doubling when needed, gives upper
bounds of 2,716 and 3,193 on these respective
fibers. The marking alone exceeds those bounds
before any seed or completion work. This compares
the native arithmetic kernels on the frozen toy
curves.

On 406 original and 521 matched seeds, the replay
checks exact row agreement across 11,176 prefixes.
All admitted targets recover by the full completed
prefix. The generated rows alone recover 95
original targets and zero matched targets.

On the matched seeds, repeated completion spends
19,415,284 group additions over all prefixes.
The cache spends 3,629,758 to reach the same final
rows, a 5.35-fold reduction in exhaustive work.
Its peak pending count is 4,363 entries. Those
totals include all probes and cache arrivals even
when a target was already recovered. Through first
recovery, the matched costs are 492,498 additions
for the best restart prefix in hindsight, 605,784
for the cache started at the seed, and 621,791 for
the cache started after two centers. The cold
baby-step giant-step total on that cohort is 39,019.

The median earliest rank-capable stage on the
matched panel is four centers after the seed.
Even crediting rank for free at the first possible
prefix, generation fits its cold group-addition
cap for only 22 of the 521 matched seeds. There
are nine such original seeds out of 406.

The restart and immediate cache each attain a
single matched cold group-addition recovery, the
same anchor witness on $(p,t,r)=(18979,10609,2381)$
with $k=1593$. Each uses 80 additions for the
81-addition baseline. Starting the cache after
two centers uses 316 additions on that target and
gives zero cold recoveries. The native marking
arithmetic accounts for the remaining gap between
this addition count and a cold arithmetic gain.

### Exact-sign subfield calibration and cold seed rank

Write the quartic field as $F_{p^2}(\eta)$ with
$\eta^2=c$ and let $\bar z=z^{p^2}$. The legacy
sampling exponent on a nonzero raw draw $R$ is
$p^2-1$, so its norm-one image is $\bar R/R$.
The same raw draws can therefore be reused with
tower conjugation and inversion.

For $x=u\bar R/R$, put $a=1+x$ and
$N=a\bar a$. The legacy ordinate is $xw$ with
$w=a^{(p^2+1)/2}$, so $w^2=N$. Translation by
$T=(0,0)$ sends $(x,y)$ to
$(u^2/x,-u^2y/x^2)$. The active condition
$\pi^2 A=A+T$ is exactly $\bar w=-w$.
Equivalently $N$ is nonsquare in $F_{p^2}$.
Its quadratic character is the prime-field
quadratic character of its norm to $F_p$. Thus
the branch can be checked before computing an
ordinate. The raw draw has nonzero norm, and
$a$ has nonzero norm since $x=-1$ would force
$u^2=1$.

For the exact legacy sign, compute
$$
w=a(a^p a)^{(p-1)/2}.
$$
For a cheaper choice of either sign, take
$w=\eta\sqrt{N/c}$ in the active branch.
The replay tests both signs of this subfield
root. It compares every norm-one input and
admission with the legacy calculation and
checks the exact-sign marking for equality.

The paired seed replay uses the frozen 128
targets per fiber. All four arms share a faster
tower backend downstream. Quartic inversion
uses one quadratic norm inversion, quadratic
inversion reduces to prime-field inversion,
and the Frobenius action on $\eta$ is
multiplication by $c^{(p-1)/2}\eta$.
The comparison charges this Frobenius setup,
the known anchors, the calibration, and the
seed and completion work through first rank
or exhaustion. It reports extension construction
separately and measures baby-step giant-step
with prime-field arithmetic on the same curves.

The original input convention starts from
$Q=[3]P$ and computes $P=[3^{-1}]Q$. We also
give the pencil $P$ directly. The same rows
give three times the supplied target's log,
so the division moves to the scalar field.
Each baseline receives the actual target of
its convention. The direct comparison omits
the six targets already present in its known
anchor set.

| Calibration arm | Marking multiplications across fibers | Seeds | Recoveries | Direct recoveries | Direct path multiplications |
| --- | ---: | ---: | ---: | ---: | ---: |
| Legacy kernel | 139,425 | 521 | 44 | 39 | 22,618,280 |
| Optimized exact sign | 7,062 | 521 | 44 | 39 | 5,757,612 |
| Subfield root | 3,556 | 484 | 36 | 31 | 5,059,311 |
| Opposite root | 3,556 | 514 | 43 | 39 | 5,268,784 |

The marking column charges one calibration per
fiber. The direct path totals charge the observed
calibration and fixed setup for each cold target.
The direct baseline uses 1,852,533 base-field
multiplications over 1,018 targets. The least
expensive measured direct seed path uses
5,059,311 and recovers 31 targets. Adding
cold fallback on the unresolved targets gives
6,856,960. Even granting that arm free marking,
tower setup, and known anchors leaves 3,935,627
query multiplications.

No recovered target beats its prime-field
multiplication budget in either convention.
The root agrees with the legacy choice on four
fibers and has the opposite sign on the other
four. The two orientations give different
pencils even when the norm-one inputs agree.
The exact-sign arm preserves all the original
seed and recovery counts. The arithmetic
optimization lowers calibration cost while
the measured seed and completion work still
exceeds the generic cost.

The closest direct-input root cases use 1,907
multiplications against 1,661 on the prime-field
baseline. The positive case has internal target
log $k$ with three rows $k=x+y$,
$k=9-3x$, and $k=-6+y-3x$. Thus $4x=-6$
and $2k=27$. The supplied target has log $k/3$,
so the witness reduces to the known-anchor
equation $2(k/3)=9$. The opposite case reduces
to the equation with right-hand side $-9$.
In the same three-row pattern with known
constants $a\in K+K$ and $b\in K$, the supplied
target's log satisfies $12(k/3)=4a-3b$. With an
interval and one spread anchor this gives
$O(\log r)$ candidate targets.

### Fixed tower on the matched prime family

Both matched primes satisfy $p\equiv3\bmod8$.
For every such prime, take $\beta^2=-1$ and
$c=1+\beta$. Its quadratic norm is two, which
is nonsquare in $F_p$, so $\eta^2=c$ defines the
quartic tower without a nonresidue search.
Multiplication by $c$ is
$(a,b)\mapsto(a-b,a+b)$. Since $c^4=-4$, the
quartic Frobenius coefficient is
$$
c^{(p-1)/2}=(1+\beta)(-4)^{(p-3)/8}.
$$

A local equivalence check transports the supplied
tower by mapping its quadratic generator through
a square root of the ratio of the two nonsquares.
It maps the quartic generator using the quadratic
square root of the ratio of their tower constants.
That transports all 21 marking draws and both
active tests exactly, and preserves 64 checked
rational pencil centers on the eight fibers.
The priced replay above runs in the original
basis. The fixed tower supplies a next paired
arithmetic comparison with unchanged geometry.

### Prime-field descent of the active pencil center

Let $P$ be rational and $X=-A-P$ for an active
marking. Then $\bar X=X+T$, with bar the
$p^2$-Frobenius. The point $X$ cannot be the
identity because its Frobenius orbit has length
four. Write its affine coordinates as
$x=x_0+\eta x_1$ and $y=y_0+\eta y_1$, with all
four coefficients quadratic. The chord through
$X$ and $\bar X$ has coefficients
$$
2\eta(x_1y_0-x_0y_1,\ y_1,\ -x_1).
$$
Discard the factor $2\eta$ and write the remaining
quadratic triple as $a+\beta b$, with $a,b$
prime-field triples and $\beta^p=-\beta$.
Its cross product with its Frobenius conjugate
is $2\beta(b\times a)$. The center is therefore
the prime-field projective point $b\times a$.
The cross product is nonzero. A rational chord
would contain the four distinct Frobenius
conjugates of $X$, whereas a line meets the
smooth plane cubic in at most three points.

This uses two quadratic products for the chord
and six prime-field products for the cross
product, followed by prime-field normalization.
It avoids a group addition by $T$ and the
quartic chord and intersection arithmetic.
On every supplied target and marking sign,
the replay checks the new center against the
previous calculation before testing the seed.

The shortcut preserves all seed and recovery
counts across 3,072 center checks and saves
335 to 338 base-field multiplications per
query. The least costly direct path still
uses 4,716,754 multiplications over the
1,018 targets, versus 1,852,533 for cold
prime-field baby-step giant-step. Its
fallback total is 6,514,403.

With the field constants supplied, the two
root signs each recover one target within
its multiplication cap. They are the anchor
pair $\pm9/2$ on $(p,t,r)=(18979,2281,2393)$,
at 1,572 multiplications versus 1,661.
Both cases exceed the cap after charging
the measured field construction. The
rank witness for this pair is unchanged.

### Quotient by the rational two-torsion point

On $y^2=x(x^2+a_2x+t)$ write $V=x+t/x$ and
$W=y(1-t/x^2)$. The quotient by $T=(0,0)$ is
$$
I(x,y)=(V+a_2,W),\qquad
W^2=Z(Z^2-2a_2Z+a_2^2-4t),\quad Z=V+a_2.
$$
Indeed translation by $T$ sends $(x,y)$ to
$(t/x,-ty/x^2)$, preserving both coordinates.
The degree-two map sends the identity to the
identity. As a morphism of smooth elliptic
curves it respects addition. Since the active
mark satisfies $\bar A=A+T$, its image is
quadratic. For rational input $P$, compute
$I(X)=-I(A)+I(-P)$ in this quadratic field.

The line through $X$ and $X+T$ in the coordinate
order $(1,x,y)$ is
$$
(2tW,-WV,V^2-4t).
$$
Substitution gives zero at both points. The last
coefficient cannot vanish on these fibers. That
would give $x^2=t=u^2$, hence $x$ rational and
$y$ at most quadratic, contradicting
$\bar X=X+T$. Splitting the line into its two
prime-field coefficient triples now gives the
same center by the preceding cross product.

#### Paired arithmetic on the eight matched fibers

The fixed tower above uses the prescribed constants
for $p\equiv3\bmod8$. The two changes can be
tested independently. Transporting a uniform draw
through the field isomorphism pairs the two bases
for grading. Each operational arm can draw directly
in its own basis. Across the 21 paired draws the
admission and exact sign agree after transport.
The default root agrees with that sign on six
fixed-basis fibers and four original-basis fibers.
Comparing the same orientation preserves all
seed and recovery counts. Each new mode checks
3,072 centers against the quartic calculation.

| Prime | Basis | Quotient setup | Query savings | Extra cold cost |
| ---: | --- | ---: | ---: | ---: |
| 18,979 | Original | 100 | 60 | 40 |
| 21,419 | Original | 103 | 57 | 46 |
| 18,979 | Fixed | 73 | 27 | 46 |
| 21,419 | Fixed | 76 | 24 | 52 |

Entries are base-field multiplications relative
to the subfield center in the same basis, averaged
over the direct cohort per fiber. Reusing the
same mark pays for the quotient setup after two
queries in the original basis and three or four
in the fixed basis. The cold comparison charges
the setup on every target.

| Fixed tower with subfield center | Marking sum | Direct seeds | Recoveries | Path | With fallback |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exact sign | 4,867 | 516 | 39 | 5,012,489 | 6,796,960 |
| Root | 2,673 | 501 | 32 | 4,654,011 | 6,449,695 |
| Opposite | 2,673 | 488 | 38 | 4,517,744 | 6,305,274 |

The marking sum charges each fiber once. The path
and fallback columns charge all 1,018 direct
targets individually, including the fixed tower's
Frobenius power. The prime-field baby-step
giant-step total is 1,852,533. The two root
orientations each have one cold multiplication-cap
hit, at 1,365 versus 1,661. The quotient costs
1,411 on those cases. The exact-sign subfield
arm also hits one at 1,628. All are the same
known-anchor pair $\pm9/2$ above. These bounded
operation counts exclude scalar elimination,
membership lookups and runtime. They give no
new target-bearing rank or family-wide advantage.

### Exact target support of one split seed

A single seed gives two signed residual logs $x,y$
with $x+y=k$ in the prime-order projected group.
Here $k$ is the internal log, three times the input
scalar under the direct convention. Write
$a=\lceil\log_2 r\rceil$, $b=\lceil\sqrt r\rceil$,
$K=[-a,a]\cup\{\pm b\}$ and $A=\{0,1,b\}$.
We exclude $k\in K$ and assume $r>5$ prime.

Allow any choice of $x$ and set $y=k-x$. For the
one-seed rule, the entire signed bank is
$K\cup\{\pm x,\pm y\}$, the allowed corrections are
$0,x,y$, and an available completion has the form
$$
k+3o=d+s+t,\qquad d\in A,
$$
with $s,t$ in the bank. Substitution converts each
choice into a line in the $(k,x)$ plane, a tautology
or an impossibility. Include also the lines $x=c$,
$y=c$ for $c\in K$, and $x=\pm y$. These are precisely
the signed column identifications, including the
zero residual through the known anchor zero.

At a particular seed, keep every line through its
point. Substituting the identifications is equivalent
to folding signs and merging labels in the point
solver. The seed equation has already eliminated $y$.
A valid row is found by choosing its correction,
primary and first residual, then looking up the
complement. Sorting or dropping repeated rows leaves
its linear constraint in the span. Conversely every
completion used by the solver is among the choices
above. Thus this two-variable system describes
exactly the target rank of full one-seed completion.

A line fixing $k$ alone succeeds for every split.
The set of such non-anchor targets is
$$
D=((A+K+K)\cup(A/2))\setminus K.
$$
Indeed a nonzero formal correction has residual
coefficient of magnitude three, too large for two
bank terms to cancel. At correction zero, two known
terms give the first set, and the negated pair
$-x,-y$ gives the second. Opposite copies of one
label give a primary anchor, and $x+y$ cancels the
target. The remaining identifications give no extra
target outside $K$. This characterizes a single
split-independent constraint. Several lines can
cover all splits at small orders as well.

Outside $D$, write each remaining line as
$x=mk+c$. Coincident lines leave $k$ free. Two lines
through the seed with distinct slopes fix both
coordinates. The replay enumerates the distinct
intersections, retaining the ordered first residual.
This also gives the exact number $N_k$ of working
splits for a fixed target, with $N_k=r$ on $D$.

#### Coverage with an arbitrary marking selector

Each condition before division has integer form
$B k+C x=u+vb$ with
$$
|B|\le6,\quad |C|\le5,\quad |u|\le2a+1,\quad |v|\le3.
$$
There are $O(a)$ distinct lines and $O(a^2)$
intersection pairs outside $D$. Eliminating $x$
between any two gives
$$
Hk=U+Vb,\qquad 0<|H|\le60,\quad
|U|\le20a+10,\quad |V|\le30,
$$
where $H$ is nonzero modulo $r$. The same bounds
cover $D$. Thus only $O(\log r)$ distinct targets
can ever succeed, even if a selector can prescribe
any split for free. Multiplication by three is
bijective, so the same count applies to direct input.
The possible target values can also be enumerated
from the anchors before any pencil is evaluated.

This bound permits arbitrarily many retries with
one seed at a time. Pooling different seeds in a
common linear system changes the bank and falls
outside the calculation.

#### Bounded checks and scale controls

The prediction agrees with point-bank elimination
on all 27,272 ordered pairs across ten small fibers,
including coincident and anchored residuals. The
matched exact-sign sample has 521 split seeds.
All 44 recoveries are predicted. Of these, 23 lie
in $D$ and 21 use a particular split. Giving each
of those 521 targets a uniform first residual gives
expected count $\sum N_k/r=42.3985$ across the
fibers, with 19.3985 outside $D$. This conditional
reference fixes the observed target list and makes
no assumption about the surface splitting rate.

| Prime order | Eligible targets | In $D$ | Additional reachable targets | Ordered pairs outside $D$ |
| ---: | ---: | ---: | ---: | ---: |
| 2,393 | 2,366 | 127 | 2,239 | 233,439 |
| 8,191 | 8,162 | 138 | 7,893 | 302,202 |
| 65,537 | 65,500 | 178 | 25,565 | 528,517 |
| 1,000,003 | 999,960 | 208 | 35,297 | 730,594 |
| 16,777,213 | 16,777,162 | 248 | 43,857 | 1,024,520 |
| 1,000,000,007 | 999,999,944 | 308 | 54,727 | 1,559,056 |

All five distinct matched orders admit some
abstract split for every eligible target. The
last row admits 55,035 targets, about 0.0055%
of those eligible. The larger orders test the
scalar rule alone. Realizing a given split by an
active pencil imposes additional constraints.

### Rank from pooling the two marking signs

The signs of the same fixed-basis marking yield
two candidate seeds at a common direct input.
Take the union of their signed banks and allow
zero and every seed residual as corrections.
Check whether either seed succeeds alone using
the exact support test. Grade the pooled system
by signed point elimination. All marking and
anchor costs are paid once per input and both
centers are evaluated before testing rank.

On 1,018 direct targets at least one pencil
splits on 756 inputs and both split on 233.
The pooled path recovers 74 targets overall.
On the 233 double splits the union of the
individual solutions has size 24. The pooled
system reaches 36. None of the 12 additional
recoveries meets its multiplication cap.

For each double split, independently replace
both first residuals by uniform subgroup points,
retaining the same target sum for each pair.
Eight fixed streams of such pairs give the
following counts across the double splits.

| Sample | Individual union | Pooled | Additional |
| --- | ---: | ---: | ---: |
| Opposite markings | 24 | 36 | 12 |
| Control 1 | 19 | 36 | 17 |
| Control 2 | 24 | 37 | 13 |
| Control 3 | 27 | 42 | 15 |
| Control 4 | 28 | 41 | 13 |
| Control 5 | 19 | 34 | 15 |
| Control 6 | 24 | 41 | 17 |
| Control 7 | 29 | 48 | 19 |
| Control 8 | 24 | 37 | 13 |

The controls condition on the observed double
splits and test only the extra rank. The
arithmetic comparison includes all direct
targets, including failures. Pooling costs
7,980,758 base multiplications through first
rank or exhaustion and 9,703,181 including
fallback. Cold prime-field baby-step giant-step
costs 1,852,533. Two total targets meet their
multiplication cap and both already have
single-seed rank. The controls also gain rank
by pooling, so the extra recoveries give no
evidence of a surface-specific improvement.

### How many prescribed splits can force target rank?

In the pooled bank model, the number of arbitrarily
prescribed splits needed for constant target coverage
has order $\log r$ for the fixed interval and one
spread anchor. This counts seed pairs. A single
pair may participate in many completion rows.

#### Necessary number of splits

Take $m$ seeds $(0,x_i,k-x_i)$ for one target.
Keep the same primary anchors, signed bank and
correction policy as above. Include all correct
signed identifications of labels and known anchors.
After substitution there are at most $m$ unknown
residuals besides $k$. In every row the residual
coefficient vector has Euclidean norm at most five,
since only two bank entries and a correction with
weight three occur. As above the target coefficient
has magnitude at most six and the constant is
$u+vb$ with $|u|\le2a+1$ and $|v|\le3$.
Signed identifications satisfy the same bounds.

If the residual matrix has rank $s$ and appending
the target column raises it, choose $s$ independent
residual columns and an invertible augmented minor
of order $s+1$. The cofactors of the target column
cancel every residual column modulo $r$, since
the chosen residual columns span all of them.
Hadamard bounds their absolute sum by
$W=(m+1)5^m$. The resulting equation
$Hk=U+Vb$ has $H$ nonzero modulo $r$ and
$$
|H|\le6W,\qquad |U|\le(2a+1)W,\qquad |V|\le3W.
$$
At most $O(aW^3)$ target logs can therefore be
determined by any choice of up to $m$ seeds and
any number of their completion rows. With
$a=\lceil\log_2 r\rceil$, constant coverage
requires $m=\Omega(\log r)$.

#### Sufficient number with scalar-informed choices

Take the centered integer representative of $k-1$
and write its balanced ternary digits most significant
first. There are at most $L=\lceil\log_3 r\rceil$
digits, since $L$ digits represent every integer
of absolute value at most $(3^L-1)/2$. The prefixes
satisfy $p_0=0$, $p_{i+1}=3p_i+d_i$ and
$p_n=k-1$ modulo $r$.

Include the splits at $1$ and $-1$ and at every
intermediate prefix $p_1,\ldots,p_{n-1}$. The last
prefix is already the partner of the positive unit.
This uses at most $L+1$ distinct splits. For each
step take $c_i=-1$ for digit $-1$ and $c_i=1$
otherwise. The primary anchor $a_i=c_i-d_i$ is
zero or one. The permitted completion
$$
k+3p_i=a_i+p_{i+1}+(k-c_i)
$$
uses correction $p_i$ and the partner of a unit.
The unit seed rows eliminate the partners, giving
$p_{i+1}=3p_i+d_i$. Starting at zero fixes every
prefix, and $p_n=k-1$ fixes the target. Repeated
labels and folded signs preserve this certificate.

The construction takes the scalar as input.
The digits alone specify $k$. The sequence of
chosen unit and primary pairs also exposes these
digits through $d_i=c_i-a_i$. Constructing the
certificate from graded inputs therefore measures
the capacity of the row system. A selector given
only point coordinates still needs to find the
appropriate sequence.

#### Surface realization and false choices

On all eight matched fibers, signed elimination
recovers all 19,954 non-anchor targets from
134,544 prescribed splits, at most eight distinct
splits on any one target. The two original marking
signs supply only 124 of the requested splits.
Neither sign pair supplies both unit splits on
any of these inputs.

On the frozen 128 inputs per fiber, take a
projected factor $V$ from each requested pair,
lift it to $F=[h^{-1}\bmod r]V$, and force the
line through $-P$ and $F-P$. Use the tangent
for coincident points. The third point is
$2P-F$, so the projected pair after translation
is $V,[3h]P-V$. Try up to 64 external points on
the line with the existing active-center inverse.
For each success recover $A=-X-P$, check the
active Frobenius equation and verify that
$z=x(A)/u$ has norm one and gives $A$ up to
sign by the Ulmer formula. Finally run the
forward pencil and compare the entire seed.

This took 27,258 inverse attempts for 6,901
requested splits. All 1,024 sampled certificates
were realized, with at most 38 attempts per split.
Forcing a split supplies the same projected pair
as direct subtraction from the target.

To test whether this inverse selects a digit, give
the procedure the correct earlier prefixes and
try all three choices at each nonterminal step.
Form the next point by tripling the preceding point
and adding the candidate signed unit. Its partner
is obtained by subtraction from the public projected
target. The final step is excluded because its
endpoint is already specified by the positive unit.
All 5,877 correct choices and all 11,754 alternatives
admit active centers within the cap. Picking the
fewest attempts with uniform tie credit scores
$11812/(6\cdot5877)=33.50\%$. The control uses
69,945 inverse attempts. Availability gives no
pruning here, even with the earlier digits supplied.

These are synthetic rank and incidence checks.
They omit the cost of discovering a correct path
and provide no end-to-end advantage over the
generic square-root baseline.

### Counting active centers on a prescribed line

Consider the smooth family
$E:y^2=x(x+1)(x+t)$ over $\mathbb F_p$
with $p>3$, $t=u^2\ne0,1$, and $a=1+t$.
Take a rational line $L$ cutting out three
points of a rational odd-order subgroup, with
multiplicities allowed. Let $N_L$ count external
rational centers on $L$ accepted by the active
inverse. Write $E'=E/\langle T\rangle$ with
$T=(0,0)$. For $a^2+12t\ne0$ the bound is
$$
|4N_L-\#E'(\mathbb F_p)|\le16\sqrt p.
$$
In particular, once $p\ge331$ every such line
admits an active center. This applies to all
three candidates at each graded prefix on the
matched fibers, including tangent choices.

#### The dual cubic and its projection

Use $Z=V+a$ and $W^2=Z(V^2-4t)$ on $E'$.
Write $B_0=(Z,W)=(0,0)$. The line through a
pair of points above $B$ under the quotient
isogeny $I$ has coefficients
$$
s(B)=[2t:-V:W/Z].
$$
The three functions span the degree-three
linear system of $2O+B_0$. Indeed $V$ has a
double pole at $O$, and $W/Z$ has simple poles
at $O$ and $B_0$. These independent sections
therefore embed $E'$ as a smooth plane cubic
in the dual plane. At the two poles the map
extends by the same chord interpretation.

The dual point representing $L$ lies off this
cubic. Otherwise two points cut out by $L$
would differ by $T$, impossible in the odd-order
subgroup. Thus $\rho(B)=s(B)\cap L$ is a
separable degree-three map to $L$. Every fiber
has group sum $B_0$, by its divisor class.
The point $B_0$ is the image of $(-1,0)$.

A qualifying center has a fiber consisting of
one rational point $B$ and a conjugate quadratic
pair $D,\pi D$. Here $\pi$ is Frobenius. For
$I(X)=D$, the obstruction to lifting
$D+\pi D$ rationally is
$$
(\pi-1)(X+\pi X)=\pi^2X-X\in\{O,T\}.
$$
Since $B+D+\pi D=B_0$, the active condition
$\pi^2X=X+T$ holds exactly when $B$ is outside
$I(E(\mathbb F_p))$. Conversely an active $X$
gives a nonrational $D$. If $D$ were rational,
$\pi X-X$ would be in the rational kernel and
$\pi^2X=X$. Hence the other two points really
form a quadratic pair. The resulting center is
external. A rational point on the chord other
than $X,X+T$ would be $T-2X$, so $2X$ would be
rational. Full rational two-torsion would then
give $\pi^2X=X$ again.

For $Z\ne0$, the rational image test is that $Z$
is a square. This follows from $Z=(y/x)^2$
on $E$ and the inverse quadratic for $x$ with
discriminant $V^2-4t=W^2/Z$. At $W=0$ the two
nonzero roots are $(u\pm1)^2$ and the points
above them are rational, obtained from
$x=\pm u$ and $y^2=x^2 Z$. Both $O$ and $B_0$
also lift. The rational nonimage set consequently
has size $\#E'(\mathbb F_p)/2$.

For each such $B$, intersect its chord with
$L$ to get $C=[z:x:y]$. A qualifying center
has $x\ne0$, since $x=0$ puts the image point
$O$ in the fiber. Also $y\ne0$, since
$y=0$ forces $V$ rational for all points of
this fiber, whereas an active lift has
$V^2-4t$ nonsquare over $\mathbb F_{p^2}$.
For $xy\ne0$ the incidence cubic is
$$
(v+a)(xv-2tz)^2-y^2(v^2-4t).
$$
Divide by $v-V(B)$ and test the remaining
quadratic for a nonsquare discriminant. Each
hit counts one center through its unique
rational quotient point. The replay checks
the actual set of centers against the earlier
inverse, including every external point on 462
small subgroup lines. All 281,530 decisions
agree, including 71,232 admissions.

#### Uniformity over the subgroup lines

Let $\epsilon(B)$ be $+1$ on the rational image
and $-1$ on its complement. This is the splitting
sign of the unramified double cover $I$.
On $E'$ take the normalized double cover $Y$
that orders the two residual points of a fiber
of $\rho$ after removing $B$. Its generic
quadratic extension is given by the discriminant
of the cubic pulled back along $\rho$, since
removing the known root changes the discriminant
by a square.

There is a simple branch value of $\rho$ over
the algebraic closure. Otherwise all inertia
groups are generated by 3-cycles. The geometric
monodromy is generated by inertia because the
projective line has no nontrivial connected
unramified cover. It would then be cyclic of
order three. Its deck transformation would have
a fixed point at a ramified point, giving an
origin-preserving automorphism of order three
after translation. This requires $j(E')=0$,
excluded by $a^2+12t\ne0$.

At a simple branch value the discriminant has
odd valuation. Its pullback has odd valuation
at the unramified fiber point and even valuation
at the double point. A triple ramification gives
even valuation. Thus $Y$ branches in at least
one and at most six geometric points by
Riemann–Hurwitz for $\rho$. Twisting this cover
by the unramified isogeny character gives another
double cover $Y'$ with the same branch divisor.
Both curves are geometrically connected and
have genus at most four by Riemann–Hurwitz.

Write $\sigma(B)$ for the splitting sign of $Y$,
zero at a branch point. At a rational nonimage
point $B$ this sign is never zero. A residual
double point $R$ would be rational and force
$B=B_0-2R$ into the image. If $B$ itself is
a simple ramification point, the two residual
points are distinct and rational, giving sign
$+1$. Therefore the exact count is
$$
4N_L=\sum_{B\in E'(\mathbb F_p)}
 (1-\epsilon(B))(1-\sigma(B))
 =\#E'(\mathbb F_p)-\#Y(\mathbb F_p)+\#Y'(\mathbb F_p).
$$
Here the twist has splitting sign
$\epsilon\sigma$, and $\sum\epsilon=0$.
The Hasse–Weil bounds on the last two curves
give the stated estimate.

#### What independent admission probes can reveal

For a uniformly sampled external point on $L$,
the acceptance probability $q_L$ satisfies
$$
\left|q_L-\tfrac14\right|
\le \frac{18\sqrt p+3}{4(p-2)}.
$$
This uses Hasse for $E'$ and removes at most
three curve points from $p+1$ line points.
Consider an experiment observing only the
acceptance bits from fresh uniform samples.
Its next eligible line can depend on previous
bits. Compare this transcript with one using
independent Bernoulli$(1/4)$ replies under the
same policy. Each conditional relative entropy
in nats is bounded by the chi-squared divergence
$\tfrac{16}{3}(q_L-\tfrac14)^2$. The chain rule
and Pinsker bound total variation after $M$
probes by $O(\sqrt{M/p})$. Early stopping at a
fixed cap is covered by padding the transcript.

Consequently a constant distinguishing advantage
from this bit channel alone requires $\Omega(p)$
probes. The estimate concerns fresh uniform
sampling with only the admission bit observed.
It leaves open tests using the sampled coordinates,
the lifted points, or exact point counts.

#### Exact counts as digit scores

The exploratory sample uses the preceding 128
inputs per fiber. The holdout contains the other
18,930 non-anchor inputs on those same fibers.
For each interior digit, supply the earlier
prefix and rank all three candidate lines by
$N_L$. Interior excludes the leading and final
digits. Ties share credit. The reference rotates
the correct labels by one input within each
fiber and depth, preserving the digit frequencies.

| Cohort | Interior positions | Largest count | Smallest count | Largest, rotated | Smallest, rotated |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exploratory | 4,853 | 35.08% | 33.12% | 31.81% | 34.63% |
| Held out | 89,783 | 33.35% | 33.71% | 33.15% | 33.29% |

The exploratory largest-count result falls to
33.35% on the frozen holdout. With two or more
digits left after the candidate, it scores
33.21% on 70,853 held-out positions. The
penultimate score is 33.88%. The exact holdout
scan uses 3,301,605,684 quotient visits for
326,139 candidate lines, including the leading
positions. The exhaustive implementation takes
order $p$ work per line. These results give no
end-to-end improvement over the square-root
baseline.

### The exceptional projections cut out three-torsion

The preceding count bound and the fresh-bit estimate
extend to $j(E')=0$ whenever the input subgroup
has order coprime to six. The only projections
without simple branching correspond to lines
through flexes of the original cubic. Their rational
centers never pass the active inverse.

Keep $p>3$, $a=1+t$ and $t=u^2\ne0,1$.
Suppose $a^2+12t=0$. Then
$t=-7\pm4\sqrt3=-(2\mp\sqrt3)^2$.
In particular 3 and $-1$ are squares, so
$p\equiv1\bmod12$ and the cube roots of unity
are rational.

#### The three projection vertices

Put $\Delta=a^2-4t=4a^2/3$ and $M=W/Z$.
On the dual cubic with coordinates $[2t:-V:M]$,
translation of the quotient by $B_0$ sends
$(Z,W)$ to $(\Delta/Z,-\Delta W/Z^2)$.
Translating the resulting abscissa by $-2a/3$
gives the linear change of projective coordinates
$$
[D:U:J]=[Z:\Delta-2aZ/3:-\Delta M],
\qquad J^2D=U^3+qD^3,\quad q=8a^3/27.
$$
The expressions are given on the chart with
first chord coefficient $2t$ and extend linearly
since $Z=V+a$. Choose $c^2=-3q$ over the algebraic
closure. The identity
$$
(J+cD)^3-(J-cD)^3=6cU^3
$$
puts the cubic in diagonal coordinates.

In diagonal coordinates over the algebraic closure
rescale to $X^3+Y^3+Z^3=0$. The nine flexes have a
zero coordinate, by the Hessian criterion. A point
with three nonzero coordinates lies on at most one
flex tangent for each choice of zero coordinate.
For example, tangency at a flex with $Z=0$
requires the first two coordinates of the point
to have opposite cubes. All three pairwise
conditions cannot hold in odd characteristic.
A point with just one zero coordinate lies on
at most one flex tangent. Each coordinate vertex
lies on three. Riemann–Hurwitz requires three
totally ramified points for a degree-three
projection with no simple branch. Thus only the
vertices can occur. Projection from each vertex
forgets one cube coordinate and is cyclic.

Inverting the coordinate changes gives the
following original-plane lines in coefficient
order $(1,x,y)$.
$$
[2t:a:0],\qquad [2t:-a:m],\quad m^2=-2a.
$$
Indeed the first vertex has $D=J=0$. The other
two have $U=0$, hence $Z=2a$ and $J=\pm cD$.
The first deck transformation multiplies $U$
by a rational cube root of unity. For either
other vertex to be rational, $m$ and hence $c$
must also be rational. Every rational cyclic
projection here therefore has a rational deck
group. Frobenius on an unramified rational fiber
is either trivial or a three-cycle. A ramified
fiber consists of a triple point. Neither type
contains the quadratic pair required for activity.

#### Intersection with the original curve

Write $z=x/a$. The first line is the vertical
$x=a/6$. Substitution of either other line in
$E$ gives $72z^3+108z^2+6z+1=0$. The
three-division polynomial factors as
$$
\frac{144}{a^4}(3x^4+4ax^3+6tx^2-t^2)
=(6z-1)(72z^3+108z^2+6z+1).
$$
The vertical cuts out the identity and the
two points over $a/6$. The other lines cut
out the six remaining points of exact order
three, one sign on each line. Hence these
three lines partition $E[3]$ over the algebraic
closure. No line cut out by a subgroup of order
coprime to six is exceptional. Its projection
has a simple branch and the earlier two-cover
proof applies without change.

#### Bounded exceptional-family check

The deterministic census over 301 primes from
5 through 2,000 finds 140 such fibers and
276 rational exceptional lines. The quotient
count and the original inverse agree on all
264,960 external centers on those lines, with
zero admissions. Incidence agrees with tripling
on every rational point, including 408 rational
points killed by three across the fibers.

The 114 fibers with a nontrivial group component
of order coprime to six supply 342 regular control
lines. The two procedures agree on all 357,400
external points there and admit 89,879. Every
regular control satisfies the count bound. The
exceptional zero counts therefore distinguish
only the small torsion configuration in this
family.

### Simultaneous admission with opposite marking signs

At the same input $P$, two distinct forced lines
through $-P$ cannot share one external center.
Instead take the signs $A$ and $-A$ of one
active marking. For $X=-A-P$ the other point is
$-X-2P$. Thus the quotient point $D=I(X)$ changes
to $-D-J$ with $J=2I(P)$. We assume that $P$ is
nonzero and all line intersections are in a
rational subgroup of order coprime to six.

For each admitted center on the first line, lift
its residual quadratic to one quotient point $D$.
Switch signs by the formula above. Its center is
independent of the choice between $D$ and $\pi D$.
Test that center against the second line. Each
success represents four active markings, from
the two conjugates and the two points above each
under $I$. There are at most two such successes
for a given ordered pair of lines.

#### Residual intersections and their parity

Translate the dual chord embedding by $B_0$ so
its plane sections belong to $|3O|$ on $E'$.
Let $Q=D-B_0$ and $R=\pi D-B_0$. The sign switch
in these coordinates is still $f(Q)=-Q-J$.
Write $H_1,H_2$ for the two dual projection
points corresponding to the prescribed lines.

On $E'\times E'$ consider the residual curve
$C$ of ordered pairs $Q,R$ in a common fiber of
the first projection, with the diagonal removed
as a divisor. Its class is three times each
coordinate fiber minus the diagonal. The
simple-branch argument above gives geometric
monodromy $S_3$, so this curve is irreducible.
The analogous residual curve $C'$ for the
second projection applied after $f$ has the
same numerical class. These curves differ.
Coincidence would identify the two degree-three
maps up to an automorphism of the projective
line, since the generic fibers would agree.
But the first fibers have sum $O$ and the
second pullbacks have sum $-3J\ne O$.

The two coordinate fibers and the diagonal
each have self-intersection zero and distinct
ones intersect once. Consequently $C\cdot C'=6$.
An admitted conjugate pair gives two distinct
ordered intersections, so at most three pairs
could occur by this count alone.

To exclude three, put $B=-Q-R$. The generic
fiber over $B$ consists of the two orders of
the residual pair. On the normalization of
$C$, write $h$ for this map to $B$. Denote by
$\Gamma_A$ the first projection fiber through
$A$, and by $F_A$ the sum of the two coordinate
divisors at $A$ restricted to the normalization.
Then
$$
F_A+h^*[A]=h^*\Gamma_A.
$$
Indeed the unordered triple $Q,R,B$ is the
whole first fiber. Requiring that it contain
$A$ pulls back the hyperplane of plane sections
through $A$, counting multiplicities.

Use affine Weierstrass coordinates on the
translated model. With projective points written
as rows and affine points normalized to first
coordinate one, the function
$$
F(B)=\frac{\det(H_2,f(Q),f(R))}{x(Q)-x(R)}
$$
is symmetric and descends to $B$. Let $\ell_A$
be the affine linear equation of the section
through $H_1,A$, with divisor $\Gamma_A-3[O]$.
The function
$$
g(B)=F(B)\frac{\ell_{-J}(B)^3}
{\ell_O(B)^2(x(B)-x(J))^3}
$$
satisfies
$$
h^*(\operatorname{div}(g)+3[J])=C'|_C
$$
on the normalization. To see this, the determinant
has divisor $C'|_C+\Delta|_C-3F_{-J}$, where
$\Delta$ is the diagonal. The denominator
$x(Q)-x(R)$ has divisor
$\Delta|_C+h^*[O]-2F_O$ by the two possibilities
$R=\pm Q$. Substitution of the fiber identity
and $\operatorname{div}(x-x(J))=[J]+[-J]-2[O]$
gives the displayed equality.

Thus the intersections descend to an effective
degree-three divisor linearly equivalent to
$3[J]$. Three distinct active pairs would exhaust
it with rational points $B_1,B_2,B_3$ summing to
$3J$. Each $B_i$ is outside the rational isogeny
image by the earlier active criterion, since
translation by $B_0$ preserves that image.
Their sum is outside too, whereas $3J$ belongs
to the image. This proves the two-pair bound.
The divisor formula also makes $g$ a section
in a three-dimensional space, with its only
possible pole at $J$. This suggests interpolating
the joint test instead of enumerating centers.

#### Direct controls and matched prefixes

At $P=G$ the small control enumerates all
norm-one parameters using $(b+\eta)/(b-\eta)$
for quadratic $b$ together with one. It checks
both signs and counts $2,449,568$ active markings
over ten fibers. Comparing every ordered pair
of subgroup lines through $-P$ gives exact
agreement with the quotient scan.

| Ordered tests | Zero pairs | One pair | Two pairs | Three pairs |
| --- | ---: | ---: | ---: | ---: |
| Small lines | 6,970 | 1,534 | 306 | 0 |
| Correct next digit | 3,775 | 939 | 139 | 0 |
| Other next digits | 7,599 | 1,784 | 323 | 0 |

On the matched exploratory cohort, force the
split at the supplied previous prefix on the
first sign. Test each next digit on the second.
Of 4,853 interior positions, only 1,078 admit
the correct digit, compared with 2,107 of 9,706
alternatives. Exactly one candidate is admitted
at 1,958 positions. Its label is correct at 671.
Picking the largest joint count scores 33.64%
with equal tie credit, versus 34.37% for the
by-depth rotation.

The first-line scan costs 48,969,692 quotient
visits and 24,532,005 translated centers. Using
joint admission as a mandatory filter loses
most correct prefixes. This test concerns
simultaneous realization of two prescribed
splits, with the previous digits supplied.

### Constructing joint markings from a plane section

For given subgroup lines and $J=2I(P)$ as above, the joint
test can also return actual centers without enumerating the
rational quotient. Assume the auxiliary generator has order
at least 17 and the quadratic and quartic field bases are given.
The grading of the input plays no role in this local construction.

#### From a pair of lines to a section

Use $\alpha=-2a$, $\beta=a^2-4t$ in the model
$y^2=x^3+\alpha x^2+\beta x$ for $E'$. Translation by
$(0,0)$ sends $(Z,W)$ to $(\beta/Z,-\beta W/Z^2)$.
Consequently the dual point for line $l$ becomes
$$
H=(a l_0-2t l_1,\ \beta l_0,\ -2t\beta l_2).
$$
Put $U=B-J$. The preceding divisor calculation gives
$g(B)=c+l x(U)+v y(U)$. All three coefficients are linear
in $H_2$. Compute the whole matrix once per first line.

At a sample $B=(x,y)$ write the line $H_1 B$ as $y=m x+b$
and deflate by the known point. The remaining abscissae
are roots of $u^2-su+d$ with
$$
s=m^2-\alpha-x,\qquad d=\beta-2mb-sx.
$$
In this quadratic algebra set
$$
\lambda=(mu+b-y_J)/(u-x_J),\quad
X=\lambda^2-\alpha-u-x_J,\quad
Y=y_J+\lambda(X-x_J).
$$
Write $X=X_0+X_1u$ and likewise for $Y$. Then
$(1,X_0,Y_0)\times(0,X_1,Y_1)$ dotted with $H_2$ gives
$-F(B)$ by multilinearity. The same polynomial identity after
division by the root difference extends to a double root.
Use the factors in $g$ above with $\ell_A$ given by
$H_1\times A$. The common minus sign has no effect on zeros.

Take successive multiples of $I(G)$. Exclude the two points
$\pm J$, at most two affine points of the vertical through
$H_1$, and at most two other points on each line $H_1(\pm J)$.
These exclusions cover all poles in the formula, including
a zero norm of $u-x_J$. Among the remaining samples, once
two distinct $U$ are fixed at most one more lies on their
line. Thus 13 trials suffice for three independent samples
and a fourth check. The check uses all three columns of
the matrix, before substituting any second line.

#### Filtering and lifting every root

For $v\ne0$ substitute $y(U)=-(c+l x(U))/v$ into the cubic.
For $v=0$ use the quadratic in $y(U)$ at fixed $x(U)$,
or return no affine roots if the line is at infinity.
The point $U=O$ is always in the rational isogeny image.
For the resulting polynomial $A(z)$ form
$\gcd(A,z^p-z)$ to retain distinct rational parameters.
Intersect these with the zeros of $x(U)^{(p-1)/2}+1$.
This tests the image condition on $B$ because $J$ is in the
image and $\beta$ is square. In particular $U=\pm J$ has
already been removed, so addition of $J$ has no poles.

Compute $B=U+J$ simultaneously at the remaining roots.
Write the slope and intercept of $H_1 B$ as $M/D,K/D$.
With $S=D^2s$ and $N=D^2d$ from the deflation above, the
last gcd keeps precisely the roots where
$S^2-4ND^2$ is nonsquare. When $D=0$ the cleared expression
is $M^4$ and is excluded. Otherwise the residual pair is
conjugate and distinct, so a zero of the section gives
exactly the required second incidence.

The final polynomial has degree at most two by image parity.
Solve it and pull back the line $H_1 B$ by the transpose
of the dual coordinate map to get the original center.
Invert that center, check the norm-one parameter and Ulmer
marking up to sign, and run both forward pencils. The
matched test also requires both prescribed factors to occur
in the two projected seeds.

#### Replays and work boundary

The two replays compare each new result with the unchanged
quotient scan. The small replay also counts every original
active marking. Totals below count one recovered representative
per conjugate pair per ordered test.

| Work | Small | Matched |
| --- | ---: | ---: |
| First-line matrices | 236 | 4,853 |
| Auxiliary trials | 1,185 | 19,420 |
| Maximum per matrix | 6 | 5 |
| Double-root evaluations | 8 | 2 |
| Ordered tests | 8,810 | 14,559 |
| Affine vertical sections | 235 | 0 |
| Sections at infinity | 1 | 0 |
| Polynomial powers | 18,033 | 29,746 |
| Filter gcds | 18,033 | 29,746 |
| Distinct affine rational roots | 10,049 | 14,423 |
| Outside the image | 4,280 | 7,162 |
| Final quadratic radicals | 306 | 462 |
| Recovered marking classes | 2,146 | 3,647 |

The first count-only implementation skipped double roots
and used 1,193 and 19,422 trials respectively. Allowing
the derivative evaluations preserved every count.

After field setup, a first line costs a bounded number of
point additions and quadratic-algebra evaluations. Each
second line needs at most three powers modulo polynomials
of degree at most three and three filter gcds, plus arithmetic
and a ring inverse of bounded degree. With Fermat inversion
inside polynomial reduction, $O(\log^2 p)$ base-field
operations suffice here, including the bounded number of
square roots and inverse lifts with supplied nonresidues.
The table counts the filter operations separately from
the inverse and two forward projections per recovered class.
The reference scan and grading still run in the test harness.

This removes the linear scan from the prescribed-pair
construction. It leaves the earlier admission and digit
statistics unchanged. Both factor choices were provided.
There is no new independent rank certificate, costed search
over useful choices, or end-to-end comparison with a
generic square-root method.

### What the joint counts can tell us about early digits

Consider the same prime-field Legendre fibers, $p>3$ and
$t=u^2\ne0,1$. Let $H=\langle G\rangle$ have prime order
$r>3$ and bounded index $h$ in $E(\mathbb F_p)$, with
$r\nmid h$. Write $P_k=[k/3]G$, using division modulo $r$.
Give the observer the length and a fixed nonempty prefix of
the balanced ternary expansion of the centered residue of $k-1$.
For each possible next digit, return the joint marking count
for the prefix and its proposed extension, as above.
Call this vector $C(k)\in\{0,1,2\}^3$. Extend the count
to all nonzero $k$ using the same fixed prefix points even
where the prefix is wrong. Set $C(0)$ arbitrarily.

Suppose the three next-digit intervals are complete, each
of width $w$. For uniform inputs in their union, any rule
whose only remaining input is $C(k)$ has success probability
$$
\frac13+O\!\left(\frac{\sqrt p\log r}{w}\right).
$$
The constant is uniform in the prefix, fiber and choice of
the decision table, with the number of observables fixed.
In particular the advantage tends to zero when
$w/(\sqrt p\log r)$ tends to infinity. This is an asymptotic
restriction. The implicit constant need not be small on the
finite examples below.

#### Incidence curves for the moments

For a fixed prefix and candidate, the lines as functions of
$P$ join $-P$ to $V-P$ for a constant $V\in H$.
Here $V$ is the factor after undoing the cofactor. Choosing
its partner gives the same line, since the third point is
$2P-V$. Use the tangent when $V=O$. These maps have bounded
degree even when the integer representing the prefix is large.

Count active markings $A$ over $\mathbb F_{p^4}$ satisfying
the two line conditions. Use restriction of scalars to the
prime field. In a field basis the automorphism $\sigma$
of the quartic algebra is a **linear** coordinate map. Impose
$\sigma^2 A=A+T$ and put $X=-A-P$. In the translated quotient
use $Q=I(X)-B_0$ and $R=\sigma Q$. Require $Q\ne R$ and
the two collinearities of the residual intersection argument,
one for $Q,R$ and one for $-Q-J,-R-J$ with $J=2I(P)$.
All equations and open conditions have bounded degree in a
fixed number of coordinates. This construction uses the linear
automorphism of the quartic algebra, so the degree does not
grow like the degree of a Frobenius morphism.

For rational $P\in H$ other than $O$, the number of rational
points of this incidence fiber is four times the joint count.
The two conjugate orders and the two lifts of the first point
account for the factor four. Geometrically the quartic algebra
splits into four slots permuted cyclically by $\sigma$. The
active equation determines the last two slots from the first
two. The first two map to $Q,R$ with at most four choices of
lifts. Away from the diagonal the two residual correspondences
have at most six ordered intersections as above.

This finiteness holds over a nonempty open subset of the
parameter curve $E$. Indeed, away from boundedly many $P$
the forced triples contain no three-torsion point, no two
points differ by $T$, and $3J\ne O$. For the two points
$-P,V-P$ the difference is the constant $V\ne T$, and the
other differences involve $[3]P$. These exclusions ensure
outer projections and the same monodromy argument as for the
subgroup lines. For the exceptional parameters we may simply
remove their contributions using the bounded subgroup counts.

Every bounded function of $C$ is a linear combination of
monomials with each exponent at most two, by interpolation
at $0,1,2$ separately. Coefficients are bounded uniformly for
functions in $[0,1]$. Each nonconstant moment is a rational
point count divided by a power of four, using the fiber
product of at most six copies of these incidence curves over
the same parameter $P$. Repetitions of markings are allowed
in this product. By bounded degree and dimension, Bézout
bounds the number and degrees of components and the degrees
of their maps to $E$. After reducing and normalizing the
curves, the genera and the number of omitted or identified
points are bounded as well, for example by projection to
plane curves of bounded degree. Components permuted
nontrivially by Frobenius contribute rational points only at
their intersections, another bounded error.

#### Character sums and intervals

For any nontrivial character of $H$ and any such normalized
component $\phi:Y\to E$ defined over the prime field, expand
the character extended by zero off $H$ as the average of
its $h$ character extensions to $E(\mathbb F_p)$. Each
extension has order divisible by $r$. The Lang isogeny
$\mathrm{Fr}-1$ gives the associated unramified rank-one
character sheaf on $E$, using the character or its inverse
according to the Frobenius convention. Its geometric order
equals the order of the character because this isogeny has
geometrically connected source and deck group $E(\mathbb F_p)$.

For sufficiently large $r$, the pullback to $Y$ remains
geometrically nontrivial. Otherwise $\phi$ would lift over
the algebraic closure to the cyclic cover obtained by
quotienting the Lang isogeny by the character kernel. Its
degree, at least $r$, would divide the bounded degree of
$\phi$. The Weil bound for an unramified nontrivial finite
character on a smooth projective curve now bounds the
complete sum by $(2g_Y-2)\sqrt p$ in absolute value.
Equivalently, the degree-zero and degree-two cohomology
vanish, the first has dimension $2g_Y-2$ by the unramified
Euler characteristic formula, and its eigenvalues have
weight one by the Riemann hypothesis for curves applied to
the finite étale cover. Restoring the bounded exceptional
sets costs $O(1)$.

Thus for any table $D:\{0,1,2\}^3\to[0,1]$, each nonzero
discrete Fourier coefficient of $D(C(k))$, in unnormalized
sum convention, is $O(\sqrt p)$. Indeed $k\mapsto P_k$
identifies the cyclic parameter group with $H$. The constant
monomial has zero complete nontrivial sum. For a consecutive
interval $I$ modulo $r$, the geometric-series bound on its
Fourier coefficients gives total absolute mass $O(r\log r)$.
Fourier inversion gives
$$
\sum_{k\in I}D(C(k))=
\frac{|I|}{r}\sum_{k\bmod r}D(C(k))+O(\sqrt p\log r).
$$
Apply this to the three probabilities of choosing each digit
on its own interval. Their pointwise sum is one, yielding
the stated success bound. This also bounds an optimally
chosen table on the full intervals. It does not cover
arbitrary coordinates of recovered witnesses, an unbounded
number of queries, or short suffix intervals.

#### Adaptive count-only queries

The constants give a further restriction on a narrow
decision-tree model. At each node choose any two fixed
subgroup factors $V_1,V_2$ as above and receive just their
joint count at the hidden $P_k$. The choices may depend on
previous counts, the public curve, prefix and length. The
tree has no other access to $P_k$. With $q$ queries, the
absolute advantage over one third is bounded by
$
O\!\left(C^q\sqrt p\log r/w\right)
$
for an absolute $C>1$ with the cofactor bound fixed.

To see the dependence on depth, fix a leaf. Its path fixes
the factors in all queries. Use the degree-two indicator
for each specified answer on $\{0,1,2\}$. The product
expansion has total absolute coefficient sum at most a
constant to the power $q$ and uses at most $2q$ incidence
copies per term. Each copy needs a constant number of
affine charts, variables and bounded-degree equations.
One can partition into disjoint charts and encode a
nonvanishing condition by adjoining its inverse. The
number of chart choices and the total degree bound from
Bézout are both at most exponential in $q$. The genus and
singularity bounds from plane projection are quadratic
in degree, hence still at most exponential. The union of
excluded parameter sets has size $O(q)$, and all subgroup
counts on that set are bounded by two per query.
The Lang-cover argument applies when $r$ exceeds the
projection degrees. Otherwise increasing $C$ makes the
claimed bound trivial since $w\le r$. Sum the path bounds
over at most $3^q$ leaves, absorbing this factor into $C$.
Randomized trees follow by conditioning on their coins.

For $w\ge p^{1/2+\epsilon}$ with fixed $\epsilon>0$,
constant advantage in this model therefore requires
$\Omega_\epsilon(\log p)$ queries. This leaves logarithmic
depth possible. The result gives no square-root lower bound
and does not restrict a selector that examines the returned
markings or chooses factors directly from target coordinates.

#### Complete second-digit controls

Use the eight matched fibers, both leading signs and the
two largest lengths $L$ with $3^L\le r$. At each sign and
length take every scalar with that leading digit and length,
including anchors. Each next-digit interval has width
$w=3^{L-2}$. Hold out offsets divisible by three within
each interval. For each of the 27 tuples, learn the most
frequent label on the remaining inputs of that fiber, length
and sign. Ties split credit equally, including unseen tuples.
The optimistic column uses **all** labels for both fitting
and scoring. The other two columns use the held-out inputs.

| Width | All inputs | Held out | Optimistic | Largest count | Trained table |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 81 | 3,888 | 1,296 | 43.13% | 35.78% | 34.39% |
| 243 | 11,664 | 3,888 | 38.97% | 32.63% | 32.94% |

For width 243 the fitted rule beats one third on four of
eight fibers after pooling the signs. The prespecified
consistency test fails. Width 81 favored largest count on
seven fibers with one tie, which did not persist at the
larger width. These are exact descriptive scores on
deterministic blocks. The runs checked 15,552 first lines,
46,656 sections and 11,515 marking representatives with
both forward splits. The construction of all three choices
uses the supplied leading sign, while the synthetic labels
are used to define and score the blocks. No target-rank
gain follows from these results.

### Prescribing the trace and a single split

The section parameter $U$ has a direct interpretation. For
an active marking put $X=-A-P$ as before. Since $B_0$ has
order two,
$$
B=-I(X)-I(\pi X)=I(A+\pi A)+2I(P).
$$
Hence $U=B-J=I(A+\pi A)$ is rational and the dual isogeny
satisfies $\widehat I(U)=2(A+\pi A)=\operatorname{Tr} A$.
Although $A+\pi A$ is generally defined over the quadratic
extension, Frobenius translates it by $T$.

On the matched fibers $\#E(\mathbb F_p)=8r$ with $r$ odd
prime. Take $h=8$. Fix a coefficient $c$ and request
$[h]\operatorname{Tr} A=[ch]P$. Division by two on
$\langle P\rangle$ makes the candidates exactly
$$
U=[c/2]I(P)+U_0,
$$
where $U_0$ runs over the nonimage points of the rational
cofactor subgroup on $E'$. Indeed the dual is injective
on the order-$r$ subgroup, and $[h]$ kills the cofactor.
The order-$r$ component is always in the isogeny image,
and the full rational image has index two. There are
therefore four possible offsets. To get them, find a
rational point of $E'$ with nonsquare abscissa and multiply
by $r$. This preserves nonimage status. Add the four
rational two-torsion points, all in the image since the
nonzero abscissae are $(u\pm1)^2$ and the point $(0,0)$
also lifts.

The first split uses the projected unit $[h]G$ and its
partner in the target $[3h]P$. For each offset compute
$B=U+J$ and undo translation by $B_0$. Intersect the
resulting chord with the prescribed line and try the active
inverse. A successful lift is checked against the trace,
the Ulmer parametrization and the entire first split.
Use the opposite marking sign to generate an unprescribed
second split if possible. No earlier scalar digits are
supplied. The first split can be formed by subtraction and
stays in the bank even when all inversions fail.

#### Rank on the matched inputs

Use the same 1,018 non-anchor inputs as the paired replay.
Compare $c=3$ for the target trace, $c=0$ for zero projected
trace and $c=-4$ to hold $B=U_0$ fixed as $P$ varies.
Pool the unit seed and all successful opposite splits at
each input, with the earlier signed completion policy.
For each of eight controls, retain the unit and replace
each opposite split by a uniform subgroup factor and the
complement in the same target. Grade single seeds by the
exact support test and pools by signed elimination.

| $c$ | Active lifts | Opposite splits | Inputs with a split | Any single | Pool | Pool only |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 2,062 | 1,018 | 698 | 154 | 213 | 59 |
| 0 | 2,055 | 1,010 | 697 | 167 | 216 | 49 |
| −4 | 2,020 | 1,025 | 688 | 162 | 223 | 61 |

The direct unit alone gave target rank on 126 inputs.
The last column above excludes success by *any* individual
seed. Its matched replacement counts were

| $c$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Fibers above control mean |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 56 | 72 | 52 | 57 | 56 | 58 | 75 | 54 | 3 |
| 0 | 69 | 49 | 68 | 66 | 54 | 57 | 56 | 46 | 1 |
| −4 | 50 | 53 | 62 | 58 | 72 | 65 | 60 | 72 | 3 |

The target-trace arm missed both registered criteria.
Pooling can add rank, but the observed gains also occur
with ordinary point splits. Trace conditioning here supplies
a way to choose rows without evidence of a surface-specific
rank advantage.

#### Work boundary

Setup tested 47 abscissae and requested 21 square roots
across the eight fibers, plus one cofactor projection by
$r$ and the torsion shifts per fiber. Each arm used 4,072
inverse attempts. Every lift led to two forward projections.
The three arms and eight replacements per arm made 27,486
pool calls in total. Separately, the test harness enumerated
10,266,472 first-line rational quotient candidates to check
each positive and negative admission. The reference scan,
full subgroup table and scalar labels serve the controls
and grading. The experiment does not time field setup,
rank completion or fallback against a generic method.

### Normalization and Jacobian of a residual cubic projection

Let \(E\) be a smooth plane cubic over an algebraically closed field
of characteristic different from two and three. Choose a flex as
the origin. Let \(H\) be a point off \(E\), and let
\(\pi_H:E\to\mathbb P^1\) be projection from \(H\). The residual
curve \(C_H\) in \(E\times E\) is obtained by subtracting the diagonal
from the pullback of the diagonal under \(\pi_H\times\pi_H\).
Away from the diagonal it records an ordered pair in a common
fiber. Let \(k\) count the flex tangents through \(H\).

#### Local structure and genus

A simple tangent contributes one point of ramification index two.
A flex tangent contributes one of index three. These are the only
possibilities since a line meets \(E\) with total multiplicity three
and a fiber cannot contain two ramified points. Riemann–Hurwitz on
\(E\to\mathbb P^1\) shows that the number of simple branch values is
\(6-2k\). In particular \(0\le k\le 3\).
See the [Stacks Project on the tame Riemann–Hurwitz formula](https://stacks.math.columbia.edu/tag/0C1B).

At a diagonal pair above a ramification point, choose a common
completed local coordinate on \(E\) in which the map is \(z\mapsto z^e\).
Such a coordinate exists by tameness. The residual local equation is
\[
\frac{x^e-y^e}{x-y}=0.
\]
For \(e=2\) this is smooth. For \(e=3\) it gives two distinct tangent
directions and an ordinary node. Off the diagonal at least one
coordinate is unramified, which makes the fiber product smooth there.
Thus the singularities of \(C_H\) are exactly its \(k\) flex nodes.

In \(E\times E\) the numerical class is
\(3F_1+3F_2-\Delta\), with \(F_i\) the coordinate fibers. The three
classes \(F_1,F_2,\Delta\) have self-intersection zero and their
pairwise intersections are one. The resulting self-intersection
is six. The ambient canonical bundle is trivial, so adjunction
gives arithmetic genus four.

If \(k<3\), the geometric monodromy is transitive of degree three
and contains a transposition, hence is \(S_3\). Its action on the six
ordered distinct pairs is transitive and free. Consequently \(C_H\)
is integral and its normalization \(X\) is the \(S_3\) Galois closure
of the projection. The nodes give \(g(X)=4-k\). Independently, the
degree-six map from \(X\) has contributions three per simple branch
value and four per triple branch value. It gives
\[
2g(X)-2=-12+3(6-2k)+4k=6-2k.
\]

If \(k=3\), all inertia lies in \(A_3\). The quotient of the
geometric monodromy group by the subgroup generated by inertia would
give an unramified cover of \(\mathbb P^1\), which is trivial by
Riemann–Hurwitz. Thus the geometric monodromy is cyclic of order
three. The residual curve consists of the graphs of the two
nonidentity deck transformations. They meet transversely at the
three flex nodes. The normalization has two genus-one components,
and the union still has arithmetic genus four.

#### Intermediate curves in the \(S_3\) case

The ordered third point is \(-Q-R\) for an ordered residual pair
\((Q,R)\), by the group law for a plane section. Permuting the three
points extends from the open locus of distinct points to \(X\).
Each coordinate projection \(X\to E\) is the quotient by the
transposition exchanging the other two coordinates. It is a double
cover branched precisely over the unramified third points in the
\(6-2k\) simply ramified fibers. Triple branch values contribute no
branch point to this double cover because their inertia has order
three. In particular the double cover is étale for \(k=2\).

The quotient \(D=X/A_3\) is the discriminant double cover of the
projection line. It is branched at the simple branch values and
unramified at the triple branch values. Its genus is \(2-k\).

There is an isogeny
\[
 E^2\times\operatorname{Jac}(D)\longrightarrow\operatorname{Jac}(X)
\]
given by pullback from any two distinct coordinate quotients and
from \(D\), followed by addition. One way to check this is on a
rational \(\ell\)-adic Tate module with \(\ell\) different from the
field characteristic. For a finite quotient, pullback identifies
the Tate module of the quotient Jacobian with the invariants.
This follows by composing pullback and norm in both orders,
giving the degree and the sum of group elements.

The invariants under all of \(S_3\) vanish because the full quotient
is \(\mathbb P^1\). The \(A_3\)-invariants are therefore exactly
the sign summands, and pullback from \(D\) spans them. In the
remaining summands, every copy of the two-dimensional standard
representation contributes a single fixed line for each
transposition. The fixed lines of distinct transpositions are
different and span that representation. The invariant space for one
coordinate quotient has dimension two, so there are two copies of
the standard representation. The stated pullbacks span the whole
Tate module, which proves the isogeny claim. In particular the
connected kernel of the norm to any coordinate quotient is
isogenous to \(E\times\operatorname{Jac}(D)\).

#### Checks on the branch formulas

For \(E:y^2=x^3+ax+b\), the projection given by \(y\) has
one triple branch value at infinity and affine polynomial
\(x^3+ax+b-y^2\). When \(a\ne0\) and \(E\) is smooth, its
discriminant \(-4a^3-27(b-y^2)^2\) has four distinct roots,
so the normalization has genus three and \(D\) has genus one.
For \(a=0\) and \(b\ne0\) the discriminant is a square over the
algebraic closure and the two zeros become triple branch values.
Together with infinity this gives the split residual case.

A projection with no flex branching is \(m=y/x\) on
\(y^2=x^3+x+1\) over \(\overline{\mathbb F}_7\), from the affine
origin. The discriminant of \(x^3-m^2x^2+x+1\) is
\(4m^6+m^4+3m^2+4\) modulo seven. The Euclidean algorithm against its derivative has successive
nonzero remainders \(5m^4+2m^2+4,\ 5m,\ 4\) modulo seven,
so the discriminant is square-free of degree six. At infinity the projection fiber has the point at
infinity and the two distinct points with \(x=0\). Here \(X\)
has genus four and \(D\) has genus two.

These calculations concern the abstract curves and their maps.
The arguments have been checked by hand and the displayed finite
field discriminant by polynomial arithmetic. A formal proof and
independent review remain open.
