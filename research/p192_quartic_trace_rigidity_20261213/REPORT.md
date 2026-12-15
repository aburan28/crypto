# When does a section cycle lose its fixed trace?

**P-192 quartic audit and a smooth counterexample** · 13 December 2026

All 40 dependencies in the published shared-product construction cancel
at the level of line components. Two smooth cubic sections
of a cyclic quartic can have equal residual divisors with a nonzero
signed image of their fixed difference. Its Jacobian class and elliptic
sum both vanish. The example has the smallest possible positive degree
of a nontrivial fixed difference on a smooth plane quartic. [pcc:unverified]

![The two mechanisms separate before addition on the elliptic curve.](trace.svg)

## What cancellation means

Let $C$ be a smooth plane quartic. Write the complete intersection with
a degree-$d_i$ section as $D_i=A_i+R_i$ by restricting to a fixed set
of places $S$ and its complement. Include infinity, residue degrees and
intersection multiplicities. For integer weights $w_i$ suppose
$\sum w_i d_i=0$. Equivalently one may normalize each section by a
reference hyperplane to the appropriate power, retaining its contribution.

* **Formal divisors.** If $\sum w_i R_i=0$, the remaining divisor
  $D=\sum w_i A_i$ is supported on $S$. It can be nonzero.
* **Jacobian.** $D=\operatorname{div}_C(\prod s_i^{w_i})$, so $[D]=0$.
  This follows by cancellation of the twisting line bundles.
* **Signed columns.** Given $f:C\to E$, send each closed place to the
  label of the sum of the conjugate images. Opposite labels have opposite
  signs and the identity contributes zero. We use this integer convention
  on odd-order images. Keep the labels separate before adding the points.
  A zero group sum need not give zero coefficients. Equality of residual
  labels alone need not imply a formal divisor equality.

The [protocol](PROTOCOL.md) fixes the scope. The arguments are written
derivations with local, unsigned checks. No external replication or
performance claim is made.

\newpage

## A sufficient condition for every product in a family

**Component criterion.** Normalize primitive sections $L_j$ by the same
reference convention. Allow arbitrary products with multiplicities. Use
a common additive residual observable on the components, for example
multiplicities away from $S$ or a subset of signed image coordinates.
Suppose every nonempty subfamily has a component with a nonzero observable
at a coordinate where all other members of that subfamily vanish. Then
any signed product cycle with zero residual observable cancels every
component multiplicity. In particular it kills every additive fixed trace,
even before taking divisor classes. Over a field require each chosen
coefficient to stay nonzero there.

Indeed, restriction of a product adds Cartier divisors, including tangent
multiplicity. Collect its signed exponents into integers $m_j$. A private
coordinate forces its component's $m_j=0$. Delete that component and
repeat. The remaining product ratio is constant on the curve. Geometrically,
a sufficient witness is a place away from the reference and the other
remaining cuts. After projection one must check its signed label survives
merging. This hypothesis is stronger than an observed rank equality and
can be checked without producing the product matrix.

**Sharp low-degree test.** On any smooth plane quartic, cancel the common
part of a principal difference and write it $D_+-D_-$ with disjoint
effective parts of degree $m$. If $m\le 2$ it is zero. A nonconstant
function would otherwise have degree at most two on a nonhyperelliptic
genus-three curve. If $m=3$ and the difference is nonzero, Riemann–Roch
gives $\ell(K-D_+)=\ell(D_+)-1\ge 1$. There is a unique effective point
$P$ in this degree-one class, also for $D_-$. As $K$ is a plane line,
both triples complete to lines through $P$. Conversely, subtracting
the same point from two such lines gives equivalent triples. This uses
the canonical embedding over the algebraic closure and includes tangency.

**One signed column.** If only one nonzero label $T$ survives and has
order $r$, then its coefficient is a multiple of $r$. Below absolute
size $r$ it vanishes. This uses the group sum, a distinct reason for
cancellation. It explains why the small-field example below cannot by
itself predict a short single-column exception in the P-192 subgroup.

**Competing explanation.** A common ambient factor is sufficient in
many examples but unnecessary for matching residual cuts. The next two
pages give an exact obstruction and a pair of smooth witnesses.

\newpage

## The obstruction on cyclic quartics

Work over a field of characteristic different from two and three, with
geometric points understood where necessary. Take
$C:Y^3Z=X^4-Z^4$, $O=[0:1:0]$ and $P_a=(a,0)$ for $a^4=1$.
The partial derivatives have no common zero on $C$. The rational functions
$x,y$ have pole orders $3,4$ at $O$ and $y$ is a parameter at $P_a$.
Use $S=\{O,P_1,P_{-1},P_i,P_{-i}\}$ with $i^2=-1$. The degree-two
quotient $f(x,y)=(y,x^2)$ lands on $v^2=u^3+1$ and maps $O$ to infinity.
The roots $1,-1$ map to $T=(0,1)$ and the other two to $-T$.
The tangent at $T$ is a flex, so $T$ has order three.

**Classification for arbitrary section degrees and cycle lengths.**
A degree-zero divisor supported on $S$, with finite coefficients
$b_1,b_{-1},b_i,b_{-i}$, is principal exactly when the four coefficients
are congruent modulo three. Its signed trace vanishes exactly when
$b_1+b_{-1}=b_i+b_{-i}$. The image of all such principal divisors in
the signed column is precisely $3\mathbb Z$.

**Proof.** Extend scalars to include a primitive cube root $\zeta$.
The deck transformation $y\mapsto\zeta y$ fixes every point of $S$.
If $g$ has divisor there, its transform divided by $g$ is constant,
hence a cube root of unity. The basis $1,y,y^2$ over the rational
function field in $x$ shows $g=y^k h(x)$ for $k=0,1,2$.
Outside the branch points $h$ has neither zeros nor poles. Up to a
constant it is a product of integer powers of $x-a$. Conversely

$$\operatorname{div}(x-a)=3P_a-3O,\qquad
\operatorname{div}(y)=\sum_a P_a-4O.$$

These give all the stated divisors, also over a split ground field.
In the signed image the $y$ contribution vanishes and $x-1$ gives
coefficient three. This proves both directions. More generally on a
Kummer cover $y^n=\prod(x-a_j)$ with distinct roots, tame $n$ and
degree coprime to $n$, the same character argument gives congruence
modulo $n$ at all finite branch points for this support.

**Loss of information.** $P_1-P_{-1}$ is nonprincipal and maps to
zero. Its triple is a nonzero formal principal divisor with zero signed
trace. In contrast, $3(P_1-O)$ is principal and has signed coefficient
three. These distinctions persist in each of the three fields tested.

\newpage

## Two smooth cubics with a common residual

Write affine polynomials and homogenize both to degree three. Set

$$A=(x-1)(x^2+1)+(x+1)y^2,\qquad
D=y^3+(x^2+1)(y+2x+2).$$

On $C$ one has $(x-1)D=yA$. The quotient is $y/(x-1)$.
At $P_1,P_{-1},P_i,P_{-i},O$, the orders of the two **sections** are
respectively $(2,0,2,2,1)$ and $(0,1,3,3,0)$. At finite branch points
substitute $x=a+y^3/(4a^3)+O(y^6)$, and at infinity compare pole
orders with $12$. Away from $S$ the exact common residual is

$$y=-(x+1)^2,\qquad h(x)=(x-1)(x^2+1)+(x+1)^5=0.$$

Indeed divide the curve equation by the value of $y^2$ from $A=0$.
The denominators are units there. Substituting the graph back gives
$A=h$ and annihilates the other equations modulo $h$. Its degree is five
including multiplicities, exhausting both intersections by Bézout.
After cancellation the difference has positive and negative degrees
three, signed coefficient $-3$ and elliptic sum zero. The lines $Y=0$
and $X=Z$ complete the two triples through $P_1$. Reflection $x\mapsto-x$
gives a different fixed divisor with the same signed image.

**Smoothness check.** In $A$, the binary cubic $(X-Z)(X^2+Z^2)$ is
squarefree and disjoint from $X+Z$. The $Y$ derivative forces $Y=0$
or $X+Z=0$ at a singularity. The first case is excluded by squarefreeness,
the second by disjointness and the nonzero gradient at $[0:1:0]$.
In coordinates $U=X+Z,V=X-Z$ one has
$2D=2Y^3+(U^2+V^2)(Y+2U)$. Its $V$ derivative forces $V=0$ or
$Y+2U=0$. The latter gives $Y=U=0$ with nonzero $Y$ derivative.
On $V=0$ the binary cubic has discriminant $-440$, nonzero in all
three fields. Thus this pair has no shared plane component.

The [extra test](evidence/extra.txt) verifies the binary gcds, both
restrictions, local jets, classes, signed images, reflection and a
changed graph at $p=13,37,61$. This follow-up was fixed after the main
identities. It covers one explicit pair on each control curve.

\newpage

## Three families, three fields

The [Rust tests](identities.rs) check all $a^4=1$, $c=1,2$ and
$p=13,37,61$. In the table $g_a=(x^4-1)/(x-a)$ and $\epsilon_a=a^2$
is read as an integer sign. Homogenize both entries to the indicated
degree. The signed integer is for the first cut minus the second.

| Degree | First | Second | Residual degree | Signed |
|---|---|---|---:|---:|
| 2 | $(x-a)(y-c)$ | $y-c$ | 4 | $3\epsilon_a$ |
| 3 | $y+c g_a$ | $x-a+c y^2$ | 6 | $-3\epsilon_a$ |
| 3 | $y^2+c g_a$ | $x-a+c y$ | 3 | $-3\epsilon_a$ |

For the last two rows put $k=1,2$. Multiplying the numerator by
$x-a$ gives $y^k$ times the denominator. Off the fixed support the
common scheme has equation
$h=(x-a)^k+c^3g_a^{3-k}$ with $y=-c g_a$ or $y=-(x-a)/c$ respectively.
The denominator has order $3-k$ at $P_a$ and $4k$ at $O$. The numerator
has order $k$ at the other three roots and three at $O$. Each full cut
has degree twelve. The tests use exact polynomial remainders, a second
elimination in $y$ and gcds. Nonsplit points and multiplicity are retained.

Each field gives 24 paired identities. All agree with the predictions.
Comparing $a=1$ with $-1$ gives signed zero while comparison with $i$
gives absolute coefficient six. Mutating the sign, a branch multiplicity
or a residual polynomial changes the required result. For each field
the 48 **occurrences** of cuts have 18 distinct residuals. Their ranks
by family are $2,8,8$ over $\mathbb Q$, pooled rank 18, left nullity 30.
Repeated denominators count as occurrences. Each residual is certified
by a private point after earlier layers are removed. All copies of a
given residual have the same section degree. On the integer residual
kernel the signed image is exactly $3\mathbb Z$, hence it adds one rank
over $\mathbb Q$ and group addition kills it.

**Failed stronger test.** Over $\mathbb F_{13}$ the residual for
$k=2,c=1,a=-1$ is $x^3+3x=0$, $y=-1-x$. Its three points at
$x=0,7,6$ are covered by supports 2, 8 and 16 respectively (zero-based
test order). Removing those supports first leaves it exposed. This
four-support obstruction is minimal for covering this particular triple
in the frozen set. The [failed assertion](evidence/private-failure.txt)
and [overlap gcds](evidence/extra.txt) distinguish simultaneous
uniqueness from successive elimination.

**Independent class test.** Subtract multiples of the known principal
triples and reduce finite coefficients to $0,1,2$. For their sum $m$,
compute $L(mO)$ using $x^u y^v$ with $0\le v<3$ and $3u+4v\le m$.
These span by regularity off $O$ and distinct pole orders. Impose the
required vanishing jets in parameter $y$. A nonzero kernel is equivalent
to principality by degree. Exactly three of the 81 residue vectors pass
per field. Direct elliptic addition is checked separately.

\newpage

## Integer audit of the published P-192 rows

The two datasets have different parents. Their row counts cannot be
added. Write $r$ for the standard prime order of P-192.

| Panel | Rows | Rank | Left nullity | Domain |
|-----------------------------------|-------:|-------:|------------:|------------------|
| Split vertical fibers | 6 | 6 | 0 | $\mathbb F_r$ |
| #7702 with its 428 retained rows | 3,904 | 3,904 | 0 | $\mathbb F_r$ |
| #8056 primitive component products | 120 | 80 | 40 | $\mathbb Q,\mathbb F_r$ |
| #8056 pooled, two fixed columns removed | 2,596 | 2,556 | 40 | $\mathbb Q,\mathbb F_r$ |

**Baseline.** The [vertical replay](evidence/relations-check.json)
uses the 226 points over 256 fixed abscissas. Seven fibers split simply.
Subtracting the reference produces six principal divisors of ratios
of vertical linear forms. Khuri-Makdisi arithmetic checks their classes,
and the separate OpenSSL path checks all six sums on 225 nonzero columns.
The [#7702 checker](evidence/verified7702.json) replays geometry and sums
for 3,476 new rows. It checks 5,602 rational and 4,151 quadratic images,
one retained local chart, one infinity image and four public composites.
The full pooled rank implies independence of the new rows alone.

**Signed reconstruction.** The [native verifier](signed.cpp) canonically
orients $y$ by the smaller field representative, recomputes anchor and
residual labels, centers the small stored coefficients, and verifies
the sums with OpenSSL. The one identity anchor has index zero, sign zero
and no projected column. An initial verifier rejected this case. The
correction checks all three conditions. Private signed units first certify
428 retained rows and then two layers of 1,024 each. Each of the 80
normalized lines has a private unit outside these earlier columns and
the two omitted columns. Hence even the restricted projected rows can
cancel only when the component multiplicities cancel.

**Certificate.** In each of ten disjoint panels the unsigned edge map
sends a product to $e_i+e_j$ on eight vertices. Walking around an odd
cycle forces any annihilating vertex values to satisfy $2v=0$. With
connectivity this proves rank eight in odd characteristic. The six-cycle
has rank five and the two triangles have rank six in each of the 20
matched designs. Shared edges are counted once. The
[certificate](evidence/signed.txt) records all 120 edges, a pivot
minor of absolute value $2^{10}$ and 40 integral dependencies. Each
has a unique free edge of coefficient one, so the basis is saturated
over the integers. Substitution kills every signed column exactly.
Changing a fixed coefficient breaks all 40 corresponding controls.
Characteristic two gives rank seven per connected panel. The matched
designs share lines and provide no independent sampling evidence.

\newpage

## Why the actual transfer multiplies by six

Use the retained $d=7$ degree-two cover $\pi:H\to E$, its monic
degree-seven hyperelliptic model, and the kernel-3 smooth plane quartic
$C$ over the P-192 prime field. The [input hashes](inputs.sha256)
bind the cubic correspondence, quartic and backmap formulas. Write
$\phi:JH\to JC$ for the map induced by the monic cubic $U(T)=0$,
$W=V(T)$. The adjoint $\phi^\dagger=\lambda_H^{-1}\phi^\vee\lambda_C$
uses the canonical principal polarizations. Set $F=\phi\pi^*$ and
$B=\pi_*\phi^\dagger$. The unpolarized dual alone has different types.

**Degree and polarization.** The [projective checks](evidence/reference.json)
match all three points of the reference at source infinity. The generic
map to the proper symmetric cube extends from the smooth source, and
subtraction of the reference induces the homomorphism. The retained
differential has full rank. The [kernel witnesses](../nist_cover_three_tests_20261116/evidence/actual-kernel-v1/result.json)
check 27 distinct classes, closure and a principal cubic ratio for each
nonzero image. The [two height algorithms](../nist_cover_three_tests_20261116/POLARIZED_QUOTIENT.md)
reproduce elementary pole degree 36 and cubic Plücker height 72. The
first is four times the projection degree $b$, hence $b=9$.
Replacing the degree-twelve cubic bundle by a generic degree-five bundle
subtracts $7b$ from the determinant degree by the norm formula. The
latter evaluation determinant cuts theta. Thus the degree on the Abel
curve is $72-7b=9$.

For $L=\phi^*\Theta_C$ the Abel class gives $L\Theta_H^2/2=9$.
The cubic $\chi(t\Theta_H-L)$ has three positive real roots. Indeed
its square is the degree polynomial of the Rosati-symmetric
$\phi^\dagger\phi$, semisimple with real spectrum by Rosati positivity.
Ampleness gives alternating signs with nonzero constant, excluding
nonpositive roots. Their sum is nine and their product $\deg\phi$.
The arithmetic-geometric mean bounds the latter by 27. Kernel
containment forces equality, hence $\phi^\dagger\phi=[3]$ by
semisimplicity. The projection formula now gives
$$BF=\pi_*[3]\pi^*=[6].$$

**Identification of the explicit map.** For the actual degree-six
$f:C\to E$, the [separate calculation](evidence/composition.json)
checks the graph relation, differentiates it, and computes
$\phi^*f^*\omega_E=3\pi^*\omega_E$ by two trace algorithms.
Consequently $f_*F-[6]$ has zero differential. Put $u=f_*F$.
Since $F^\dagger F=f_*f^*=[6]$, expanding the positive square of
$6F-f^*u$ gives $[216-6\deg u]$. Thus $\deg u\le36$.
The triangle inequality for the square root of elliptic degree gives
$\deg(u-[6])\le144<p$. A nonzero inseparable
endomorphism would have degree at least $p$. The native calculation
also gives the independent looser bound 6,084. Taking adjoints now yields
$$(F-f^*)^\dagger(F-f^*)=[6]-[6]-[6]+[6]=0.$$
Positivity forces $F=f^*$ and $B=f_*$. This last argument identifies
the geometric maps on all classes.

\newpage

## Verification boundary and cost

The [panel](evidence/transfer.json) uses $O,G,-G,2G,Q,-2G$.
The identity uses the zero class. Each nonzero input passes the
degree-three source composition, with closed points and multiplicities
retained. The old shift of $-2G$ would encounter infinity. Independent
[OpenSSL arithmetic](evidence/transfer-check.json) checks the six final
pairs and rejects a changed norm. Five differential controls and three
reference mutations also fail as required. The proof covers the smooth
models, including missing charts by properness. These tests leave
unverified the behavior of arbitrary software encodings at all poles.
Since $\gcd(r,6)=1$, the composite proves injectivity on the stated
subgroup.

### Replay accounting

| Stage | Wall s | CPU s | Peak KiB |
|-----------------------------------|------------:|------------:|-------------:|
| #8056 regeneration and original replay | 1,379.29 | 1,332.74 | 573,208 |
| Clean core including builds | 550.00 | 547.19 | 434,044 |
| Clean cycles with verified inputs | 19.65 | 20.07 | 328,340 |
| Clean setup outside both wrappers | 12.21 | 12.26 | 205,224 |
| Extra cubic test with build | 1.40 | 1.62 | 162,464 |
| Lean gate | 3.67 | 3.88 | 1,218,308 |

The two clean paths plus measured setup total **581.86 wall seconds**
and **579.52 CPU seconds** summed by stage. Adding the uncached producer,
without amortization, gives **1,961.15 wall seconds** and **1,912.26 CPU
seconds**. The extra test and Lean gate are listed separately. These
are same-operator diagnostics, with possible overlap and different host
sessions. They exclude historical construction, dependency installation,
development, report rendering and unrelated library CI. Failed attempts
remain in the [attempt log](evidence/attempts.txt). The
[core](evidence/core-cost.txt) and [cycle](evidence/cycles-cost.txt)
logs give nested timings. Do not add nested rows to wrapper totals.
Memory is the maximum resident size recorded for a process in a stage,
not aggregate concurrent usage. The original regeneration has only a
wrapper peak. The [replay guide](README.md) explains the input hashes,
earlier failure modes and reconstruction commands.

### Scope of proof

[Lean](Trace.lean) proves the private-unit implication, branch arithmetic
given the congruences and the conditional adjoint calculation.
The geometry, divisor arguments, Rosati positivity and evaluation of the
actual correspondences are outside that formalization. See the
[axiom audit](evidence/audit.log), [proof map](README.md) and
[polarization sources](../nist_cover_three_tests_20261116/POLARIZED_QUOTIENT.md).
The [composition proof](../nist_cover_three_tests_20261116/composition_verification_20261126/REPORT.md)
gives an independent bound without assuming polarization.

Whether the specific P-192 quartic admits comparable smooth pairs with
a surviving multi-column fixed trace is open. The synthetic order-three
example does not answer this question. The archived counts describe
relations and linear dimensions only. No change to a canonical curve
graph, benchmark or security assessment follows. [pcc:unverified]
