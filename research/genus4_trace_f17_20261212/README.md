# A genus four trace divisor over F₁₇

**12 December 2026**  ·  [Protocol](PROTOCOL.md) · [Replay](replay.sh) · [Full coordinates](witness.txt) · [PDF](reports/run-20261212T0647Z/report.pdf) · [PR #7932](https://github.com/isogeny-labs/crypto/pull/7932)

The recorded point of order **20,897** gives an explicit class of that
order on a genus four curve over the base field. Two computations in
the Jacobian give the same small representative. Direct projection of
that representative recovers four times the input. These are local
finite calculations awaiting independent review. [pcc:unverified]

## The result in base-field coordinates

On $C:Y^2=R(v)$ use

$$
R(v)=v^{10}+v^9+10v^8+10v^7+7v^6+8v^5+4v^4+5v^3+15v^2+13v+5.
$$

Write $\infty_\pm$ for the points at which $Y/v^5$ tends to $\pm1$,
and $H=\infty_++\infty_-$. The answer is the degree-zero class

$$
\boxed{\left[\sum_{A_3(z)=0}(z,B_3(z))+\infty_+-2H\right]},\qquad
A_3=v^3+3v^2+6v+16,\quad B_3=2v^2+10v+1.
$$

The sum is over the **three geometric roots**. The cubic has no root
in the base field and $A_3$ divides $R-B_3^2$. These checks place the
three points on the curve. The argument below identifies their class
with the prescribed trace.

![Two routes from the recorded elliptic point to the reduced divisor](reports/run-20261212T0647Z/trace.svg)

## How to replay

Run `sh replay.sh` in this directory with stable Rust, `diff` and standard
shell utilities. The checked compiler was rustc 1.100.1. The script
runs five tests with overflow checks, regenerates the [witness](witness.txt)
from [main.rs](main.rs) and compares every byte. No packages, external
input files, timing measurement or randomness enter the calculation.
One predetermined case completed on a shared Linux host.

The convention for $K=\mathbf F_{17}[z]/(z^4+3z^3+1)$ packs
$\sum c_i z^i$ as the integer $\sum c_i17^i$, $0\le c_i<17$.
Polynomial lists start at the constant coefficient. [field.rs](field.rs)
checks a unit of order $17^d-1$ in each ring of size $17^d$, by testing
all prime divisors. Its powers cover every nonzero element. Degrees two
and three use $z^2-3$ and $z^3+z+3$.

## Reconstructing the four maps

Here $\sigma$ raises coefficients to the 17th power. Use the packed
values $\alpha=(44000,14809,21071,14062)$ and the conjugate curves

$$
E_i:y^2=e_i(X)=\prod_{j\ne i}(X-\alpha_j),\qquad O_i=\infty.
$$

[carrier.rs](carrier.rs) regenerates these values. With the first
primitive element $g=21$ in packing order, set $s=g^{(17^4-1)/3}$,
$c=1+s$, $\eta=g^{290}$, $D=\eta-\eta^\sigma$, $h=-D/2$,
$A=D^2(s-1)/(3c)$ and $B=A^\sigma$. For the square root $a^2=A$
choose the first power of $g$ giving a root. Then $\alpha_i$ is
$\sigma^i(h+a)$. The code checks the four distinct branches and the
four distinct elliptic $j$ values.

The two genus two equations have common quartic $F$ and conjugate
linear factors. The following formulas specify the first one.

$$
t=D+cu,\quad r=-D/c,\quad \lambda=Ac^5/2,\qquad
F(u)=\frac{(t^2-2Dt+A)^2-4Bt^2}{c^4}=u^4+6u^2+9u+14,
$$

$$
Y_a^2=\lambda(u-r)F(u),\qquad
Y_b^2=\lambda^\sigma(u-r^\sigma)F(u).
$$

The common branch set is the four roots of $F$ and infinity. The two
extra roots differ and avoid $F$. With $Z=Y_aY_b/F(u)$, the third
quadratic quotient is a conic $Z^2=14(u-r)(u-r^\sigma)$. The two
independent double covers yield a Klein four cover with seven branch
points of index two. Riemann–Hurwitz gives $2g-2=-8+14=6$.
The simultaneous sign change has the conic as its quotient.

Parametrize the conic by $d=14-v^2$, $U=d+9v$, $Z_0=13(14+v^2)$,
$u=U/d$ and $Z=Z_0/d$. Write $M=\lambda(U-rd)$ and $L=v+5$.
The code checks $MM^\sigma=Z_0^2$ and
$M+M^\sigma+2Z_0=13L^2$. Thus $Y=(Y_a+Y_b)d^3/L$ satisfies
$R=13d\cdot d^4 F(U/d)$. The polynomial is squarefree.
Conversely $Y_a/Y=(M+Z_0)/(13d^3L)$ and conjugation recovers $Y_b$.
This fixes the descent and the signs.

With $T=Dd+cU$, the first elliptic map is

$$
X=h+\frac{T^2+Ad^2}{2Td},\qquad
y=Y\,\frac{(M+Z_0)(d+T/a)}{26d^2LT^2}.
$$

Apply $\sigma$ to the coefficients three times to obtain the other maps.
For each reduced $X=N/J$ and $y=Y m/l$, [poly.rs](poly.rs) provides
exact arithmetic for the identity

$$
R m^2 J^3=l^2\prod_{j\ne i}(N-\alpha_j J).
$$

The numerator and denominator in each fraction are coprime. The rational
function $N/J$ has degree four. Since both vertical hyperelliptic coordinate
maps have degree two, each morphism $f_i:C_K\to E_i$ has degree four.
Rational maps extend on smooth complete curves. The poles matter for
pullbacks, as the next calculation shows.

## The origin correction and Frobenius trace

The recorded input is $P=(82412,10457)$ on $E_0(K)$.
[elliptic.rs](elliptic.rs) and [main.rs](main.rs) check the equation,
the point order by scalar multiplication and primality by trial division.
For $P_i=\sigma^i(P)$ form

$$
\Phi(P)=\sum_{i=0}^3 f_i^*([P_i-O_i]).
$$

[trace.rs](trace.rs) scans $K$ for roots of $N-X(P_i)J=0$ and obtains
four distinct roots for each $i$. The ordinate is fixed by the map.
Every point is checked against both equations and the entire first
fibre against the [recorded inputs](PROTOCOL.md). Consecutive fibres
are Frobenius conjugates. Interpolation gives monic $A_{16}$ and
$B_{16}$ for the 16 positive terms. Both are fixed by Frobenius, and
$A_{16}\mid R-B_{16}^2$. Their coefficients appear in [witness.txt](witness.txt).

Let $W,W'$ be the two branch points over $d=0$. Their packed
abscissas are 8722 and 80018. Each $J$ factors, up to scale, as
$d$ times the square of a linear polynomial whose root avoids $R$.
The function $X$ has double poles at $W,W'$ and at the two points
over that linear root. As $X$ has a double pole on $E_i$ at $O_i$,
the origin fibre is $W+W'$ plus a hyperelliptic pair, hence equivalent
to $W+W'+H$.

**The correction is detectable.** Relative to $4W$ the origin fibre
represents $[W'-W]$, a nonzero class killed by two because
$2W\sim 2W'\sim H$. In both charts, multiplying the uncorrected
single-fibre class by 20,897 leaves exactly that class. Each corrected
fibre is killed by 20,897. The four corrections cancel in the trace,
whose negative part is equivalent to $8H$.

## Two ways to verify the answer

1. [jacobian.rs](jacobian.rs) moves either branch point $W=(w,0)$ to
   infinity using $x=1/(v-w)$ and $y'=Yx^5$. The transformed equation
   has degree nine. [Cantor composition](https://doi.org/10.1090/S0025-5718-1987-0866101-0)
   with checked exact divisions adds the four corrected classes. Reduction
   of the interpolated divisor yields the same result. In both charts the
   sum is nonzero and killed by 20,897. The reduced pair contains
   $(x,y')=(0,1)$, which is $\infty_+$ on the original model. Transforming
   its three remaining points back yields $A_3,B_3$ above. A final addition
   checks this representative in each chart.
2. [compact.rs](compact.rs) projects the small representative directly
   from $K[v]/(A_3)$. The cubic stays irreducible over $K$ since 3 and 4
   are coprime. Solve for $y$ in the basis $1,X,X^2$ and intersect the
   resulting parabola with $E_i$. Its fourth intersection, negated,
   gives the sum of the three finite images by the divisor of
   $y-\mathrm{parabola}(X)$. The image of $\infty_+$ comes from leading
   coefficients and $H$ contributes zero. The four results agree with
   direct projection of the 16 terms.

The full four-by-four pushforward table in [witness.txt](witness.txt)
has twelve zero cross terms. Its first diagonal entry is
$[4]P=(77125,47202)$. Multiplying this point by **15,673** recovers
$P$ because $4\cdot15673=1+3\cdot20897$.

## Why the retraction holds beyond this point

On each genus two half the two elliptic ordinates give independent
double covers of the same $X$-line. For the first half they are
$Y_a(1\pm t/a)/(2t^2)$. Their radicands have distinct branch sets
and the two ordinates recover $t,Y_a$. A sign change fixes one elliptic
factor and negates the other. Between the halves the same argument
uses the independent signs of $Y_a,Y_b$. In either case an off-diagonal
homomorphism equals its negative, hence is zero because its image is
connected and killed by two. For factors in the same half first
compose push-pull for the common degree-two upper map.

Thus $f_{i*}f_j^*=[4]$ for $i=j$ and zero otherwise. This gives
$f_{0*}\Phi(P)=[4]P$ and injectivity on odd-order subgroups. The sum of
pullbacks from the product of the four elliptic curves has dual composite
$[4]$ in dimension four, so it is an isogeny of degree $4^4=256$.
Cyclic conjugation descends it from the Weil restriction over the base.

![Point counts with residuals over the first four extensions](reports/run-20261212T0647Z/counts.svg)

The independent root counts include both infinities on $C$ and one on
$E_0$. They give $\#E_0(K)=83588=4\cdot20897$ and
$t=17^4+1-83588=-66$. The curve counts 18, 290, 4914 and 83786 give
power sums $0,0,0,-264$. Newton identities and the functional equation
give $L_C(T)=1+66T^4+83521T^8$, as predicted by restriction of scalars.
In particular $\#J(C)(\mathbf F_{17})=L_C(1)=83588$.

## What the photographed Proposition 4 permits

[Faugère, Huot, Joux, Renault and Vitse](https://doi.org/10.1007/978-3-642-55220-5_3),
Proposition 4 in the supplied page, concerns a **faithful** action of
a finite translation subgroup on one projective coordinate. In odd
characteristic the listed possibilities are the full two-torsion,
a cyclic subgroup of order prime to the characteristic, or the
characteristic torsion when available. The classification supplies
necessary restrictions. For this field the group order gives more.

* For $Q=17^4$, the prime 20,897 divides none of $Q-1,Q,Q+1$.
  It cannot act faithfully through $\mathrm{PGL}_2(K)$ of order
  $Q(Q-1)(Q+1)$, even though the subgroup is cyclic.
* The ordinary elliptic $X$ coordinate identifies opposite points.
  Translation by $T$ respects this identification precisely when
  $2T=0$, as seen by comparing $X(P+T)$ with $X(-P+T)$ for generic
  $P$. For a cubic root $r$ the action is
  $X\mapsto r+e_0'(r)/(X-r)$. The code checks the three nonidentity
  translations at the recorded point.
* The trace uses pullback of divisor classes and the five-point overlap
  of two genus two bases. It requires no such projective action by the
  large subgroup. The order-three parameter $s$ lies in the multiplicative
  group of the quadratic field. It is independent of translation by $P$.

## Sources, scope and controls

* [Seigo Arita, 2006](https://doi.org/10.1093/ietfec/e89-a.5.1246)
  already describes descent over a quartic extension through a genus two
  curve over the quadratic subfield to a base-field Cab model.
  [Bibliographic metadata and abstract](https://api.openalex.org/works/https://doi.org/10.1093/ietfec/e89-a.5.1246)
  identify Arita as sole author, correcting the attribution in the earlier
  notes. The full paper was unavailable for a formula-level comparison.
* [Bruin and Kulkarni, Theorem 1.1 and Remark 3.3](https://arxiv.org/abs/2309.01959)
  describe the shared five-point locus and the conic. This example
  specializes their geometry with explicit descent and a traced divisor.
* The [Humbert study](../humbert_genus5_cover_20261021/REPORT.typ) uses one
  common elliptic coordinate and a genus five Jacobian with an extra
  elliptic factor. Here the two genus two halves meet on the $u$-line.
  The [genus four census](../genus4_n4_census_20261024/REPORT.md)
  studies prime-order sources and nonhyperelliptic targets. This source
  has cofactor four and the target is hyperelliptic. The cubic-extension
  work in [#7914](https://github.com/isogeny-labs/crypto/pull/7914) and
  [#7927](https://github.com/isogeny-labs/crypto/pull/7927) uses genus three.
* Negative controls cover a changed model, a changed map, a repeated
  factor, a wrong ordinate, a missing conjugate and the origin correction.
  The sign-reversed morphism is valid and sends the class to its negative.
  No claim about priority, general density, running time or larger fields
  follows from this witness. No benchmark series changed.

The [protocol commit](https://github.com/isogeny-labs/crypto/commit/78dc63241c92166e03d691efe46af80637448a80)
and [Rust sources and output](https://github.com/isogeny-labs/crypto/commit/a860816fdac5d136332242064f53b83cc7d896f2)
identify run `rh1-bb1cde3ab7a93208`. The research KB executable was
unavailable. Comparisons use the linked sources directly. The prior
working files were consulted as provenance only and are unnecessary
for replay. Their SHA-256 digests are given below.

```text
ab552f1d4caf8315e53e5e565103167c4af32554dea2557ef6d4fc8df466c659  odd-quartic-carrier.md
0e0554dec454728d823c0076ad97d0367978779ce3f4b4db407628288950a199  odd-quartic-carrier-models.txt
99056e1bfd59a1af9de70e711953100d6bff4f2631dc91e4ed6aff2fc74b9e7e  check_odd_quartic_carrier.py
c3d02423956c16bbf68cb8104d45e7b1f300f285d38dd5745ed035da676fff22  odd-quartic-carrier-counts.txt
```
