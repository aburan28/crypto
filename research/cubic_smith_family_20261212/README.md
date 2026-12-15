# Cubic Smith carriers over F₃₁ · 12 December 2026

**One explicit genus 3 witness and an exact finite census.** Of 93 labelled
pairings, 39 give a smooth plane quartic through a regular rational map
with a square norm. A conservative theta test also certifies 30 of those
39. The nine other outcomes are inconclusive for that test. All 39 pass
the geometric nonhyperellipticity check. [pcc:unverified]

[Protocol](PROTOCOL.md) · [All rows and quartics](family.tsv) · [Divisor coordinates](witness.txt) · [PDF report](reports/run-20261212T0615Z/report.pdf) · [PR #7927](https://github.com/isogeny-labs/crypto/pull/7927)

![Finite census and the source of each loss](reports/run-20261212T0615Z/census.svg)

## Replay

Run `sh replay.sh` here with stable Rust, `diff` and standard shell utilities.
The [script](replay.sh) compiles [main.rs](main.rs) directly, runs three
tests, then regenerates both outputs in temporary storage and compares
every byte. The checked build used rustc 1.100.1 with overflow checks on.
No dependencies, random seeds, timing data or network calls enter the replay.
The run is local and awaits independent review. No PCC claim was filed.

## A checkable example

Write $K=\mathbf F_{31}[u]/(u^3-3)$, $a_i=u^{31^i}$ with indices modulo
three. The factor $3^{10}=25$ rules out a cube. Triples in the files
are constant first in the basis $1,u,u^2$. The first eligible success
in protocol order has $b=1$, pairing $k=2$, $c=7$ and additional pole 6.

* The source is $E_0:Y^2=(X-1)(X-a_1)(X-a_2)$, with
  $j=3+29u+27u^2$ and 29,496 points over $K$.
* The carrier is $H_1:w^2=4(s^3-3)(s^4+24s-4(s^3-3))$.
  Pair infinity with 7 and $a_i$ with $\beta_{i+2}$ as defined below.
* The trigonal map is $g=(s^3+20s+6)/(s^2+18s+11)$. Its norm
  has leading coefficient $19=9^2\bmod31$. Using $3F$ flips the sign.
* The target $C$ in canonical coordinates $A,B,C_2$ has the following
  coefficients. The monomial order is descending exponent of $A$, then
  descending exponent of $B$, with total degree four.

```text
4  2  12  22  5  26  4  11  29  29  6  10  15  21  1
```

The [separate point counter](counts.rs) substitutes all projective points
over the base and quadratic fields. For the cubic field it counts distinct
roots on each line $(1:y:T)$ and $(0:1:T)$ by gcd with $T^{31^3}-T$.
The omitted point $(0:0:1)$ has value 1. The resulting counts are
32, 962 and 28,904. Newton identities and the functional equation give
$L(T)=1-296T^3+29791T^6$, hence $L(1)=29496=24\cdot1229$.
This checks the order separately from the kernel identification.

![Maps in the example and what each check establishes](reports/run-20261212T0615Z/maps.svg)

## The carrier and its elliptic quotients

[Field operations](field.rs) and [carrier generation](carrier.rs) use the
duplication map on $v^2=s^3-3$. Define

$$
P=s^4+24s,\quad D=4(s^3-3),\quad L_i=(s-a_i)^2-3a_i^2,\quad
F=D(P-bD),\qquad H_b:w^2=F.
$$

For each $b$ the program finds the unique rational root $c$ of $P-bD$
and computes $\beta_i=a_i+3a_i^2/(c-a_i)$. It checks the seven distinct
finite roots $c,a_i,\beta_i$ of $F$ and the two length-three orbits.
Infinity is the eighth branch point. The duplication identity
$P-a_iD=L_i^2$ is checked at five inputs, sufficient in degree four.

For $\{i,j,k\}=\{0,1,2\}$ the maps to $E_i:Y_i^2=(X-b)(X-a_j)(X-a_k)$ are

$$
\pi_i(s,w)=(P/D,\ w L_j L_k / D^2).
$$

The three radicands are independent modulo squares. Valuations at $a_i$
force all three exponents equal, then the valuation at $b$ forces zero.
Hence the independent sign changes give degree eight over the $X$-line,
which already equals the degree on $H_b$. Each $\pi_i$ has degree four.
On Jacobians $\pi_{i*}\pi_i^*=[4]$ and $\pi_{i*}\pi_j^*=0$ for $i\ne j$.
Indeed flipping only $Y_j$ negates the latter homomorphism and preserves
its projection, so its image is connected and killed by two.

Summing pullbacks over the conjugates gives an isogeny from the Weil
restriction to $J(H_b)$. Its dual composite is $[4]$, so the degree is
$4^3=64$. This also explains the threefold Frobenius trace in the cubic
point count. The common group order follows from isogeny over the base.

## Exhaustion and descent

Every stable pairing matches the two fixed points $\infty,c$. A pairing
inside a length-three orbit is impossible by equivariance, leaving precisely
the shifts $a_i\leftrightarrow\beta_{i+k}$. The four differences of
Weierstrass points generate Smith's order-eight kernel $S_k$.

[smith.rs](smith.rs) enumerates rational pencils directly. Send the image
of the fixed pair to infinity. A monic denominator $B$ is $(s-c)(s-d)$ for
a rational pole $d$ or $s-c$ when the remaining pole is infinity.
Scale the numerator $N$ to be monic cubic and add a multiple of $B$
to kill the coefficient of degree $\deg B$. This normalization is unique
up to target coordinates. Enumerate the remaining two coefficients and
check the pair at $a_0$ by cross multiplication. Frobenius gives the
others. Reject common factors. This implements the rationality question
of [Smith, Prop. 2](https://arxiv.org/abs/0806.2995) without a generic-rank assumption.

For $G=N-tB$, the norm is $\prod_{G(s)=0}F(s)$. Interchanging the two
resultant arguments gives $-4^3\prod_{F(r)=0}G(r)$. Consequently

$$
\operatorname{Norm}(F)=\alpha\prod_{i=0}^2(t-g(a_i))^2,\qquad
\alpha=-64N(c)\prod_{i=0}^2 B(a_i)B(\beta_i).
$$

This is the square test of Smith, Lemma 4 and Prop. 4. It decides descent
of the **correspondence**. The twist $3F$ multiplies $\alpha$ by $3^3$,
a nonsquare. The code checks the flip on all 144 maps. For regularity we
also require distinct poles, a squarefree degree-four discriminant of $G$
in $t$ and no ramification over the pair images. Exceptional maps are
recorded, without inferring that their kernels fail.

## Why the interpolation identifies this quotient

Use [Smith §4, Thm. 1 and §6](https://arxiv.org/abs/0806.2995) for the
trigonal construction and kernel. Over a good fibre with cubic roots $s_i$,
select the signs of $w_i^2=F(s_i)$ so that the product equals the chosen
square root of the norm. There are four triples. The trace along the
incidence correspondence sends $s^j ds/w$ to the following regular
differential on the genus 3 quotient for $j=0,1,2$.

$$
\omega_j=\left(\sum_i s_i^j z_i\right)dt,\qquad
z_i=\frac{B(s_i)}{G'(s_i) w_i}.
$$

This follows by implicit differentiation. Regularity follows by pullback
and trace on smooth curves. The product condition is defined over the
base. The four sign vectors span three dimensions in odd characteristic,
and the Vandermonde matrix of the three distinct roots is invertible.
Thus the three forms are independent and give canonical coordinates.

[canonical.rs](canonical.rs) reduces monomials modulo the three relations
$z_i^2=B(s_i)^2/(G'(s_i)^2F(s_i))$. Even degree leaves only the constant
and three pair products. Checking their coefficients covers all four
projective signs since negating a triple preserves every even form.
The base-field systems have ranks 6 for conics and 14 for quartics.
The witness uses $t=6,8,15,17,19,22,23,26,28,30$. Every reconstructed
map has at least five complete fibres. A section of $4K_C$ has degree
16, so vanishing at 20 distinct points forces global vanishing. Full
conic rank excludes a hyperelliptic canonical image. Hence the canonical
quartic represents the specified quotient.

As another check, degree-four multiples of the three partial derivatives
span the 36 degree-seven monomials. A geometric common zero is impossible.
The program rejects a modified leading coefficient on every model and
tests a singular form separately.

## A one-sided theta test

[theta.rs](theta.rs) orders the branches by the three pairs
$(a_i,\beta_{i+k})$, then $c,\infty$. In the usual hyperelliptic
characteristics the first three adjacent pairs give the three bottom
unit vectors, the coordinate kernel. For each three-bit mask $j$, choose
one member of each pair according to $j$ and include $c$. Form $r_j$
by multiplying the ordered differences within that set and within its
complement, omitting infinity. These are the first eight Thomae products.
The test includes the sign $(-1)^{\mathrm{wt}(j)}$ of
[Shaska and Wijesiri, Lemma 6](https://arxiv.org/abs/1210.1684)
and also requires the unsigned convention to pass.

By [Ohashi et al., Alg. 3.4 and §3.2](https://doi.org/10.1007/s40993-025-00657-3),
an even target squared theta constant is proportional to
$\sum_j (-1)^{a\cdot j}\theta_j\theta_{j\oplus d}$ for $a\cdot d=0$.
Here $\oplus$ is bitwise addition in $\mathbf F_2^3$. For $d=0$, test
all sign choices of the eight square roots of the signed products,
modulo common sign. For each nonzero $d$, paired terms have the same
sign and give four fourth roots of $r_j r_{j\oplus d}$ up to common
scale. The analytic signs contribute one common factor. Test all fourth
roots independently modulo a common fourth root of unity in $K[i]$,
$i^2=-1$. The unit test checks the fourth-root routine on every input
in $K$.

This enlarges the allowed choices, so absence of a zero certifies all
36 even constants at once. A possible cancellation means **inconclusive**.
No assignment of compatible theta constants is claimed. The geometric
check above resolves all nine such rows independently. For a smooth
genus 3 Jacobian the equivalence with no vanishing even theta constant
is [Ohashi et al., Prop. 2.13](https://doi.org/10.1007/s40993-025-00657-3).

## Odd subgroup and actual divisor

[transport.rs](transport.rs) finds
$R=(20+9u+6u^2,5+10u+6u^2)$ on $E_0$. It checks the equation, clears
the cofactor 24 in the search, checks primality by trial division and
evaluates $[1229]R=O$. The input divisor $[R]-[-R]$ represents $2R$.
For each sign the code takes all four preimages under $\pi_0$, then the
two triples containing each preimage with the chosen norm product.
It evaluates the canonical forms above and checks all eight resulting
points and both Frobenius conjugates of each on the quartic. The two
lists in [witness.txt](witness.txt) encode the difference of these
degree-24 divisors, retaining multiplicities.

Write $\phi$ for the Smith map. Its maximal isotropic kernel gives
$\phi^\vee\phi=[2]$. Applying $\pi_{0*}\phi^\vee$ to the trace image
thus gives $[8]$ of the input class by the projection identities above.
Thus odd order is preserved, in particular 1,229 for the printed
divisor. The code constructs the divisor. Its order follows by the
retraction argument, without implementing general plane-quartic group law.

## Exact population and limits

| Counted unit | Total | Rational map | Square norm | Regular square and smooth quartic | Also conservative theta pass |
|---|---:|---:|---:|---:|---:|
| Labelled $(b,k)$ | 93 | 72 | 39 | 39 | 30 |
| Eligible $(b,k)$ | 18 | 15 | 9 | 9 | 6 |
| Parameters with at least one such pairing | 31 | 31 | 27 | 27 | 24 |

The denominator is uniform on the indicated finite set. There is no
sampling error. The 21 missing pencils and 33 rational but nonsquare
pairings are retained. Of 144 maps, 120 are regular and 78 have square
norm, with 75 in the intersection. Each of the three exceptional
square maps has a regular sibling. The row counts by shift are 6, 21 and
12 smooth successes for $k=0,1,2$. In [family.tsv](family.tsv) the map
list gives pole, $\alpha$, regularity bit. Pole 31 means infinity.
The last field stores `pole=coefficients` for each regular square map.
A zero in the theta column outside this subset means unevaluated.

Exactly 30 parameters have $j\notin\mathbf F_{31}$, with 39/90 smooth
successes on those pairings. Eligibility also requires a prime factor
above $31^2$. The six eligible parameters are 1, 5, 25 with factor
1,229 and 17, 22, 23 with factor 3,727. Each has a conservative theta
success. Parameters related by multiplication by a cube root of unity
are correlated. Indeed scaling $s$ and $b$ by the same such element
preserves $D$, scales $P$ equally and rescales $w$ by a base-field square
root. These counts include repetitions up to isomorphism.

The witness also base changes to every $\mathbf F_{31^n}$ with
$\gcd(n,3)=1$ while retaining a cubic source and its old odd subgroup.
This observation supplies no growing prime factor or density over new
fields. The study makes no claim about general cubic extensions, genus 4,
unrelated elliptic curves, asymptotics or computational speed.

## Relation to earlier work

* [Gaudry, Hess and Smart](https://doi.org/10.1007/s00145-001-0011-x),
  [Hess](https://doi.org/10.1007/3-540-39200-9_23) and
  [Hashizume, Momose and Chao](https://doi.org/10.1090/conm/701/14144)
  supply the descent context and prior cubic algorithms. This small
  chart specializes existing constructions.
* [Smith](https://arxiv.org/abs/0806.2995) supplies the trigonal quotient
  and square tests. The [split-octic control](../g3_affine_isogeny_points_20261202/native/smith-control/REPORT.md)
  treats split branch sets. Here two branch orbits have length three
  and all regular square maps have explicit equations.
* The [F61 study](../hec_residual_span_20261116/native-smith-canonical/RESULTS.md)
  already obtains Smith quartics by adjoints. The present computation uses
  the differential trace and complete fibres. The [affine study](../g3_affine_isogeny_20261123/RESULTS.md)
  concerns a different kernel type. The [cubic transfer study](../cubic_extension_transfer_20261025/README.md)
  tracks rational three-torsion and projective divisors.
* [PR #7914](https://github.com/isogeny-labs/crypto/pull/7914) checks the
  final F19 quartic. Here the branch pairing, norm, canonical equation,
  point counts and image of an odd-order class are linked in one replay.
  No priority claim is made.

Local run `rh1-bb1cde3ab7a93208` used [this protocol commit](https://github.com/isogeny-labs/crypto/commit/42d9d60c053d9ee7799aaaffba7c4a567e19afe8)
and [these exact Rust sources and records](https://github.com/isogeny-labs/crypto/commit/013b4ac71abfd910f579cac31700e1a136fa0298).
The shared Linux executor had no performance isolation qualification.
One deterministic census completed. The research KB executable was
unavailable, so comparisons use the linked papers and repository sources.
No benchmark series changed.
