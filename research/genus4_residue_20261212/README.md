# Genus four pullbacks with non-rational support

12 December 2026 · [Protocol](PROTOCOL.md) · [F11 coordinates](witness-11.txt) · [F41 coordinates](witness-41.txt) · [Two-page report](reports/run-20261212T0715Z/report.pdf) · [PR #7936](https://github.com/isogeny-labs/crypto/pull/7936)

**Both traces work without splitting the initial fibre.** For $q=11$
none of the four geometric points of the selected pullback is rational
over $K=\mathbf F_{q^4}$. For $q=41$ two are rational over $K$.
The resulting classes over $\mathbf F_q$ have exact orders 71 and
707,249. Both project back to four times the input. These are fixed
finite calculations awaiting independent review. [pcc:unverified]

![Frobenius orbit sizes for both examples](reports/run-20261212T0715Z/orbits.svg)

## Read the answer directly

Let $C:Y^2=R(v)$ and let $H$ be the degree-two fibre over infinity.
Write $D(A,B)$ for the effective divisor whose points have $A(v)=0$
and $Y=B(v)$. In both examples the small representative is
**$[D(A_4,B_4)-2H]$**. All lists are constant coefficient first.

| Input or output | $q=11$ | $q=41$ |
|---|---|---|
| Order of the auxiliary parameter | 4 | 3 |
| $R$ | 5,4,0,1,10,10,3,9,0,5,6 | 29,8,22,24,32,31,29,29,40,2,37 |
| $A_4$ | 0,4,1,6,1 | 38,36,1,39,1 |
| $B_4$ | 4,9,10,9 | 23,13,4,33 |
| Source $P\in E_0(K)$ | (12413,9848) | (839412,2312754) |
| First projection $[4]P$ | (2099,2901) | (2612249,428024) |
| Class order $\ell$ | 71 | 707249 |
| Inverse of 4 modulo $\ell$ | 18 | 530437 |
| Degree pattern of initial fibre over $K$ | 2,2 | 1,1,2 |
| Positive trace over the base | 8,8 | 4,4,8 |
| Compact support over the base | 1,1,2 | 4 |

The degree pattern lists the sizes of Frobenius orbits, including
repetitions. The last row means that one degree-four closed point
represents the entire positive part of the F41 answer. In contrast,
[PR #7932](https://github.com/isogeny-labs/crypto/pull/7932) used four
$K$-rational points per initial fibre and a representative containing
a point at infinity over F17.

## Reproduce or audit

Run `sh replay.sh` here with stable Rust, a shell and `diff`. The
[script](replay.sh) compiles [main.rs](main.rs) for each field, runs
six tests per field, checks both printed witnesses byte for byte and
runs the standalone reduction check. No external packages, random
choices, previous checkout or network access are needed.

For just the last equivalence, compile [verify.rs](verify.rs) beside
the two text files. It reads only the base-field coefficients and
imports none of the generator, elliptic or Jacobian code.

```sh
rustc --edition=2021 -C overflow-checks=yes verify.rs -o /tmp/genus4-reduction
/tmp/genus4-reduction
```

This smaller check establishes the equivalence of two supplied divisors
on the printed curve. Use the full replay to check the origin of the
first divisor, the elliptic maps, the subgroup and the order.

## Conventions and curve reconstruction

In $K=\mathbf F_q[z]/(z^4+kz^3+1)$ use $k=4$ at 11 and $k=1$ at 41.
An integer encodes $\sum_i c_i z^i$ by $\sum_i c_i q^i$ with digits
in $[0,q-1]$. [field.rs](field.rs) checks the absence of linear and
quadratic factors and checks the order of a multiplicative generator.
Write $\sigma$ for raising coefficients to $q$. The four elliptic
curves have equations

$$
E_i:y^2=e_i(X)=\prod_{j\ne i}(X-\alpha_j).
$$

The packed branch tuples are (11894,11930,5394,2990) and
(1173476,1143006,2461470,1014856) respectively. The $j$-invariants
form an orbit of size four in each case.

[carrier.rs](carrier.rs) specializes the construction in the
[earlier trace study](https://github.com/isogeny-labs/crypto/blob/0d24cbeb3bab2c9d7b34325eff606a813cb07bc7/research/genus4_trace_f17_20261212/README.md).
For the first primitive element $g$ in packing order, set
$s=g^{(q^4-1)/m}$ with $m=4,3$ respectively, $c=1+s$,
$\eta=g^{q^2+1}$ and $\Delta=\eta-\eta^\sigma$. Use
$\xi=1/(s-1)$ at 11 and $\xi=3c/(s-1)$ at 41. Write
$A=\Delta^2/\xi$, $a^2=A$, $h=-\Delta/2$ and
$\alpha_i=\sigma^i(h+a)$. Square root signs for the chart follow
the first power of $g$ yielding a root.

The two genus two equations have the form
$Y_a^2=\lambda(u-r)F(u)$ and its conjugate, with
$r=-\Delta/c$, $\lambda=Ac^5/2$ and

$$
t=\Delta+cu,\qquad
F(u)=((t^2-2\Delta t+A)^2-4A^\sigma t^2)/c^4.
$$

The four roots of $F$ and infinity are common branch points. The two
remaining branch points are distinct and avoid $F$. The resulting
Klein four cover of the line has seven branch points. Its genus is
four by Riemann–Hurwitz. The third quotient is a conic.

For $n=\lambda\lambda^\sigma$ and
$\rho^2=-n(r-r^\sigma)^2/4$ set
$d=n-v^2$, $U=(r+r^\sigma)d/2+2\rho v$, $Z_0=\rho(n+v^2)$
and $M=\lambda(U-rd)$. The code checks $M M^\sigma=Z_0^2$ and
$M+M^\sigma+2Z_0=\kappa L^2$. Thus $u=U/d$ and
$Y=(Y_a+Y_b)d^3/L$ give the smooth degree-ten model
$R=\kappa d^5 F(U/d)$. The first map uses

$$
T=\Delta d+cU,\quad X=h+(T^2+Ad^2)/(2Td),\quad
y=Y(M+Z_0)(d+T/a)/(2\kappa d^2 L T^2).
$$

The others are its conjugates. In reduced fractions write
$f_i=(N/J,Y m/l)$. For each map [poly.rs](poly.rs) supplies
the exact arithmetic for $R m^2J^3=l^2\prod_{j\ne i}(N-\alpha_j J)$.
Coprimality and $\deg(N/J)=4$ give degree four on curves, since both
ordinate-forgetting maps have degree two.

## Pull back before factoring

For a regular point $P=(x,y)$ compute

$$
A_P=\operatorname{monic}(N-xJ),\qquad B_P=y\,l\,m^{-1}\bmod A_P.
$$

[residue.rs](residue.rs) requires a squarefree quartic and invertible
denominators and checks $B_P^2=R\bmod A_P$. The ring $K[v]/A_P$
may be a product of fields. Inversion by the extended Euclidean
algorithm works whenever the denominator is a unit. No enumeration
of the individual points of this fibre is involved.

The four conjugate answers are independently recomputed at
$\sigma^i(P)$ and checked against coefficient Frobenius.
Chinese remaindering their disjoint supports gives $D=D(A_{16},B_{16})$.
Both polynomials are fixed by $\sigma$. A missing conjugate fails
this test in both examples. In [push.rs](push.rs), factorization is
reserved for the separate projection check. For the polynomial degree
tables the code counts factors via successive gcds with $v^{q^d}-v$
or $v^{|K|^d}-v$ after removing smaller degrees.

## Correcting the origin

Write $W,W'$ for the two branch points over $d=0$. They are individually
rational over F11 and exchanged by Frobenius over F41. The elliptic
coordinate $X$ has a double pole at the origin. Each denominator $J$
is a scalar times $d$ and a squared linear factor away from $R=0$.
Consequently each origin fibre is $W+W'$ plus a hyperelliptic pair,
equivalent to $W+W'+H$. The four negative fibres sum to $8H$ up to
linear equivalence, because $2W\sim 2W'\sim H$.

[trace.rs](trace.rs) checks the individual correction in both
ramification charts. Substitute $x'=1/(v-w)$ and $y'=Y(x')^5$ at
either branch abscissa $w$. The transformed equation has degree nine.
Subtracting $4W$ alone from a positive fibre leaves a discrepancy
$[W'-W]$. The code checks that multiplication by $\ell$ of that
uncorrected class leaves exactly this nonzero two-torsion element.
The corrected class is killed by $\ell$.

[Cantor composition](jacobian.rs) of the four corrected pullbacks,
direct reduction of $D-8H$ and the class of $E-2H$ for
$E=D(A_4,B_4)$ all agree. The class is nonzero and killed by the
independently trial-divided prime $\ell$ in both charts. Hence its
order is exactly $\ell$.

## A short certificate over the base field

[The generator](equivalence.rs) finds polynomials $a,b$ of degrees
at most 10 and 5. The [standalone checker](verify.rs) checks the
two curve equations on the supports, squarefreeness of $R$ and
$A_{16}A_4$, and

$$
a+bB_{16}\equiv0\bmod A_{16},\qquad
a-bB_4\equiv0\bmod A_4,\qquad
a^2-Rb^2=c A_{16}A_4.
$$

The nonzero scalar $c$ is 3 at 11 and 9 at 41. The two congruences
select the desired sheets. The norm has 20 simple zeros and degree
20, so $a+bY$ vanishes on $D+\iota E$ and has poles of order ten
at both infinities. Here $\iota$ is the hyperelliptic involution.
Since $\operatorname{div}(A_4)=E+\iota E-4H$, one obtains

$$
\operatorname{div}((a+bY)/A_4)=D-E-6H.
$$

Thus the 16-term and compact answers agree independently of the group
arithmetic. Coefficients are printed on the `function` line of each
witness. A changed coefficient or the opposite sheet for $E$ fails
the certificate.

![Projection and equivalence checks](reports/run-20261212T0715Z/maps.svg)

## Projection and retraction

For each irreducible factor over $K$, [push.rs](push.rs) evaluates
the map in the residue field and adds the whole $|K|$-Frobenius orbit
on the elliptic curve. For equal-degree factors, traces to the prime
field of a basis of the product algebra separate components. This
follows from surjectivity of finite field trace and the Chinese
remainder theorem. The replay checks factor products, orbit lengths,
residue equations and descent of each orbit sum.

The common branch points map to infinity. The remaining hyperelliptic
pairs cancel in every projection, as does $H$. In each four-by-four
projection table all twelve off-diagonal entries vanish and the
diagonal entries are $[4]\sigma^i(P)$. The compact representative
projects to the same four values. Inverting 4 modulo $\ell$ recovers
the corresponding input point.

The general identity underlying this check uses the two levels of
double covers. Between the halves a sign involution fixes one
projection and negates the other. Within a half the same argument
applies after degree-two push-pull through the upper map. An
off-diagonal homomorphism has connected image killed by two and is
zero. Diagonal push-pull gives $[4]$. The sum of pullbacks from the
Weil restriction thus has dual composite $[4]$ and degree $4^4=256$
in dimension four. This implies odd-order injectivity. The explicit
finite checks exercise two selected points.

## Counts, selection and limits

| Quantity | F11 case | F41 case |
|---|---:|---:|
| Elliptic order over $K$ | 14,768 | 2,828,996 |
| Cofactor | 208 | 4 |
| Elliptic trace $t$ | −126 | −3,234 |
| $C$ point counts in degrees 1 through 4 | 12, 122, 1332, 15146 | 42, 1682, 68922, 2838698 |
| Base-field points at infinity | 0 | 2 |
| Selected seed before cofactor | (3,5045) | (4,244490) |

[elliptic.rs](elliptic.rs) counts the elliptic points by quadratic
characters. The separate curve count enumerates root multiplicities
over each extension and uses the leading coefficient for the infinity
fibre. These counts give $L_C(T)=1-tT^4+q^4T^8$ by Newton identities
and the functional equation. They agree with both source orders.

The protocol uses increasing packed seed abscissas, the lesser encoded
square root and cofactor multiplication. At 11 seeds 0 through 2
had no ordinate. At 41 seed 0 gave a split fibre and seeds 1 through 3
had no ordinate. No other candidates preceded the selected examples.
The 256-seed fallback was unused. This determines two examples, with
no estimate of the frequency of splitting or success.

The pullback routine has removed the split-fibre requirement within
its stated chart. It still requires squarefree, disjoint supports and
unit denominators. The compact chart in this study requires four finite
points with distinct abscissas. In particular it does not include the
earlier F17 representative containing infinity. No speed, general
density, priority or discrete-log result is claimed.

## Context and provenance

* [PR #7932](https://github.com/isogeny-labs/crypto/pull/7932) supplies
  the arithmetic conventions, origin correction and Cantor code adapted
  here. This study is self-contained. The new checks work on closed
  points before splitting and provide a separate rational-function
  certificate. [Cantor](https://doi.org/10.1090/S0025-5718-1987-0866101-0)
  describes the underlying Jacobian arithmetic.
* [Arita's abstract](https://api.openalex.org/works/https://doi.org/10.1093/ietfec/e89-a.5.1246)
  describes quartic descent via genus two. [Bruin and Kulkarni, Remark 3.3](https://arxiv.org/abs/2309.01959)
  gives the shared branch locus and conic. The
  [Humbert study](../humbert_genus5_cover_20261021/REPORT.typ) has an
  additional elliptic factor. The [genus four census](../genus4_n4_census_20261024/REPORT.md)
  considers prime-order sources. Neither of these two sources has
  prime order.
* The photographed [Proposition 4](https://doi.org/10.1007/978-3-642-55220-5_3)
  concerns a faithful translation action on one projective coordinate.
  Here the small roots of unity parametrize the gluing. The point
  transport uses divisor pullback and needs no such action.
* The recorded inputs came from `odd-quartic-carrier.md`,
  `odd-quartic-carrier-models.txt` and `odd-quartic-order-scan.txt`.
  [Protocol](https://github.com/isogeny-labs/crypto/commit/23e8a96493e41c960b16b12ab755cd13972ad492)
  and [sources with output](https://github.com/isogeny-labs/crypto/commit/e1456477c21273f9e6d87255ee1624be1b4c2dd6)
  identify the run `rh1-bb1cde3ab7a93208`. The research KB executable
  was unavailable. Comparisons use linked sources. Both deterministic
  cases completed locally with rustc 1.100.1 on shared Linux. No timing,
  sampling, external data service or benchmark series is involved.
