# The full genus four trace over F11

12 December 2026 · [PR #7941](https://github.com/isogeny-labs/crypto/pull/7941) · [Protocol](PROTOCOL.md) · [Two-page report](reports/run-20261212T0741Z/report.pdf) · [Recorded output](results.txt) · [Replay](replay.sh)

**Every point has a trace.** On this fixed curve, the trace sends
14,768 elliptic points to 3,692 rational divisor classes. Each class
in the image has exactly four preimages. The image consists of all
doubles in the Jacobian. Only the origin and the three nonzero points
of order two map to zero. The reverse map has the same counts.
The calculations await independent review. [pcc:unverified]

![Maps between the two rational groups with their kernels, images and composites](reports/run-20261212T0741Z/trace.svg)

## The groups and the two maps

Use the [F11 witness from #7936](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt).
Set $K=\mathbf F_{11}[z]/(z^4+4z^3+1)$ and $\sigma(c)=c^{11}$.
An integer with base-11 digits $c_i$ represents $\sum_i c_i z^i$,
least significant digit first. Coefficient lists also start at degree zero.
[The field code](field.rs) checks a unit of full multiplicative order
in each of the four extension rings and uses direct polynomial arithmetic.

* $A=E_0(K)$, where $y^2=e(X)$ with coefficients
  $[4394,5976,11894,1]$.
* $B=\operatorname{Jac}(C)(\mathbf F_{11})$, where $C:Y^2=R(v)$
  with coefficients $[5,4,0,1,10,10,3,9,0,5,6]$.
  The squarefree degree-ten equation has genus four.
* The [fixed projection](model.rs) is $f=(N/J,Ym/l)$. Its reduced
  fractions satisfy $Rm^2J^3=l^2 J^3 e(N/J)$ as a polynomial identity.
  The abscissa has degree four. Both vertical maps to the coordinate
  lines have degree two, so $f$ has degree four and is separable.

For $P\in A$ and $D\in B$, define

$$
T(P)=\sum_{i=0}^3 \sigma^i\left(f^*[P-O]\right),
\qquad U(D)=f_*D.
$$

The conjugates act on both the map and the input. Over $K$ the
Weil restriction splits into four factors. On rational points its
tuples are determined by their first coordinate, which explains why
one pushforward suffices for the dual. The [cover argument in #7936](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/README.md)
uses a sign involution to kill cross projections between the two
genus-two quotients and a second involution within each quotient.
Each diagonal push-pull is multiplication by four. This gives geometric
degree $4^4=256$ for the sum of pullbacks. The tables here measure
rational fibres only. The rational kernel has size four.

## Why enumeration is complete

[The elliptic scan](elliptic.rs) includes the origin and every square
root at all 14,641 abscissas. Separately, the [curve counts](model.rs)
in degrees 1 through 4, including the infinity fibre, are 12, 122,
1,332 and 15,146. The first four Frobenius power sums are
$0,0,0,-504$. Newton identities and the functional equation give
$L_C(t)=1+126t^4+14641t^8$, hence $L_C(1)=14768$.

Write $W=(2,0)$ and $W'=(9,0)$. Move $W$ to infinity by
$s=1/(v-2)$, $t=Ys^5$, giving the odd model of degree nine.
A pair $u/b$ denotes the reduced Mumford class $u(s)=0,t=b(s)$
relative to $W$. The zero polynomial has the empty list.
[The reverse calculation](dual.rs) starts with the following classes
and projects the two curve points directly, using $f(W)=O$.

| Generator relative to $W$ | Image in $A$ | Cumulative span |
|---|---|---:|
| $(0,4)$ | $(5021,12185)$ | 3,692 |
| $(3,1)$ | $(3836,10926)$ | 14,768 |

Closure by [Cantor addition](jacobian.rs) reaches the expected group
order. Every edge returning to a known class must return the same
elliptic label. This computation takes no values from the forward table.
[The audit](audit.rs) checks all 29,536 reverse and 59,072 forward
generator edges. It also compares $UT(P)$ with $4P$ on 14,768/14,768
inputs and $TU(D)$ with $4D$ on 14,768/14,768 classes. Both comparisons
agree throughout, including all eight points killed by four on each side.

### Kernels and images

The following are the complete kernels in the stated coordinates.

~~~text
ker T    O    (2990,0)    (5394,0)    (11930,0)
ker U    [1]/[]    [2,9,10,2,1]/[]    [3,1]/[]    [6,8,7,9,1]/[]
~~~

Pointwise testing gives $\ker T=A[2]$ and $\ker U=B[2]$.
Set comparisons give $T(A)=2B$ and $U(B)=2A$. The code counts
four preimages for each of the 3,692 values in each image.
For either group the order is $2^4\cdot13\cdot71$, with four
elements killed by two and eight by four. The abelian group
classification thus gives $\mathbf Z/2\times\mathbf Z/7384$.
Both images are cyclic of order 3,692.

| Degree of reduced $u$ | 0 | 1 | 2 | 3 | 4 | Total |
|---|---:|---:|---:|---:|---:|---:|
| Distinct classes in $T(A)$ | 1 | 1 | 26 | 314 | 3,350 | 3,692 |
| All of $B$ | 1 | 11 | 110 | 1,210 | 13,436 | 14,768 |

## Where the ordinary formula stops

![Of 14,768 elliptic points, 134 have overlap, five require a special affine calculation, and one is the origin](reports/run-20261212T0741Z/counts.svg)

[The forward calculation](pullback.rs) first works with one projection.
For $P=(x,y)$ use $a=\operatorname{monic}(N-xJ)$ and $b=yl/m\bmod a$.
The congruences $bm=yl$ and $b^2=R$ hold modulo $a$. For an ordinary
quartic fibre this gives the positive divisor cut out by $a=0,Y=b$.

The pole divisor of $N/J$ determines the origin fibre.
The denominator factors as a constant times $(4-v^2)$ times
the square of a linear factor coprime to $R$. Since $X$ has a double
pole at $O$, one gets $f^*O=W+W'+H$ with $H$ a hyperelliptic pair.
As $H\sim2W$, the correction to a class based at $4W$ is
$-[W'-W]=[W'-W]$. It is nonzero two-torsion. The four corrections
sum to zero. The computation applies the correction to each pullback.

* **14,628/14,768 disjoint.** The sum of the four corrected classes
  agrees with reducing the degree-16 Chinese remainder representative
  in every case. There are 1,808 split and 12,820 non-split first
  fibres over $K$. No cross projection has a pole on the initial
  supports of the 14,762 ordinary individual pullbacks.
* **134/14,768 overlapping.** All 134 split over $K$. In each row
  gcd tests detect shared abscissas with equal ordinates and with
  opposite ordinates. At a branch point both tests hold. Cantor
  composition keeps multiplicity and cancels opposite points. This
  group includes $(2990,0)$ and $(11930,0)$.
* **5/14,768 exceptional affine and 1/14,768 origin.**
  The direct calculations are below. None of the affine equations
  meets a finite pole of $N/J$ or $m/l$ on its own fibre.

For all 140 inputs outside the disjoint calculation, use two auxiliary
points $S$ with distinct abscissas such that both $S$ and $P+S$ are
disjoint cases. In $\operatorname{Pic}^0(E_0)$ the group law gives
$[P-O]=[P+S-O]-[S-O]$, where $P+S$ denotes elliptic addition.
Pullback and conjugation preserve addition. Thus $T(P+S)-T(S)$
evaluates $T(P)$ using only previously computed regular values.
Both choices agree with the direct calculation on every row.
The complete table records the 280 choices.

### Direct checks at the six remaining inputs

| Input | Fibre in the original chart | Treatment |
|---|---|---|
| $(7,6443),(7,9661)$ | Quartic with a double root | Invert $m$ modulo the **full** quartic. |
| $(5021,3919),(5021,12185)$ | Cubic plus one point at infinity | Add the point with $s=0$ and $t=y\operatorname{lc}(l)/\operatorname{lc}(m)$. |
| $(5394,0)$ | Two hyperelliptic pairs | Cancel the pairs before adding the correction. |
| $O$ | The origin fibre itself | Its difference from itself is zero. |

For $y\ne0$, $X-x$ is a local parameter on the elliptic curve.
In the finite part of these fibres $a$ is coprime to $R,J,l,m$.
Thus the repeated root records the ramification multiplicity on
the selected sheet. In the cubic cases the missing root is simple
at infinity. The formula for $t$ follows from $\deg l-\deg m=5$.
Its square is the leading coefficient of $R$. The two possible
points at infinity are conjugate and their classes sum to zero.

At $(5394,0)$ the function $X-x$ vanishes to order two.
Here $a=[7,12899,1]^2$ in coefficient notation. Its square root
divides $m$ and is coprime to $R$. Each double root therefore
contributes two opposite points, each with multiplicity one
in the pullback of $P$. Both pairs disappear relative to $4W$.
The remaining correction has trace zero. Dividing by $m$ would fail.

### Comparison with the compact chart of #7936

This is a second restriction on the **output**. After reduction,
test for degree four, finite abscissas in the original chart,
squarefreeness and absence of projection poles, in that order.
Every accepted compact divisor maps back to the same reduced class.

| Disjoint inputs | Denominator | Lower degree | Infinity | Repeated | Pole | Accepted |
|---|---:|---:|---:|---:|---:|---:|
| All | 14,628 | 1,352 | 0 | 952 | 1,268 | 11,056 |
| With the earlier non-split filter | 12,820 | 1,180 | 0 | 860 | 1,136 | 9,644 |

The counts describe the [earlier chart](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/trace.rs) on all
eligible inputs, before the earlier seed and order selection.
A pole here prevents that compact projection formula. The class
already exists in the $W$ chart and the independent group calculation
of $U$ remains defined. The fixed [order-71 witness](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt)
matches the initial residue pair, both degree-16 polynomials, the
compact pair $[0,4,1,6,1]/[4,9,10,9]$ in the original chart and the
following answer in the $W$ chart.

~~~text
P = (12413,9848)    T(P) = [10,8,5,9,1]/[7,1,2,2]    U(T(P)) = (2099,2901)
~~~

## Reproduce the tables

Run from this directory with current stable Rust, a POSIX shell,
diff, mktemp, cut and sha256sum. No network, external crates, random
choices or previous checkout are needed.

~~~sh
sh replay.sh
# To retain the same two maps, supply a new filename instead.
sh replay.sh /tmp/genus4-full.tsv
~~~

[The script](replay.sh) checks [seven controls](controls.rs), compiles
[main.rs](main.rs) with overflow checks, compares [results.txt](results.txt)
byte for byte and checks the [SHA-256 digest](tables.sha256). The TSV
has one header and 29,536 data rows sorted by input within each map.
Each row includes the output and the opposite composite. Forward
rows include the route and the two translations where applicable.
Outputs are created exclusively. Use a fresh path on each run.

The controls perturb the rational function, flip the ordinate sheet,
omit the origin correction, remove a repeated factor, inspect the lost
infinity term, reject division by a nonunit and introduce a conflicting
pushforward label. The sign flip preserves the curve identity and negates
the witness. Omitting the origin correction leaves nonzero two-torsion
after multiplying the individual positive class by 71. Losing infinity
also changes the individual class while leaving its trace unchanged.
The repeated-factor mutation changes the trace itself.

## Sources and scope

* [#7932](https://github.com/isogeny-labs/crypto/pull/7932) and
  [#7936](https://github.com/isogeny-labs/crypto/tree/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212) supply the carrier construction, coordinate
  conventions and arithmetic adapted here. [Cantor](https://doi.org/10.1090/S0025-5718-1987-0866101-0)
  describes hyperelliptic Jacobian arithmetic. [Bruin and Kulkarni,
  Remark 3.3](https://arxiv.org/abs/2309.01959) discusses the common
  branch locus and conic. [Arita's abstract](https://doi.org/10.1093/ietfec/e89-a.5.1246)
  concerns genus-two descent.
* The [Humbert study](../humbert_genus5_cover_20261021/REPORT.typ)
  includes a fifth elliptic factor. The [genus four census](../genus4_n4_census_20261024/REPORT.md)
  considers prime-order sources. The photographed [Proposition 4](https://doi.org/10.1007/978-3-642-55220-5_3)
  concerns faithful actions on a projective line. The kernel here is
  computed from a divisor homomorphism.
* [Protocol commit](https://github.com/isogeny-labs/crypto/commit/16e3a7a6880405850575c6f785a045e022e57a6f) ·
  [Sources and output](https://github.com/isogeny-labs/crypto/tree/0b9db9d239620863dc792631308b466284a0637e/research/genus4_full_trace_20261212) ·
  [Editable report](reports/run-20261212T0741Z/report.typ).
  Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 on shared Linux.
  The research KB executable was unavailable. The comparison uses
  linked sources. This is a deterministic check on one fixed finite
  example. It supplies no timing, density, novelty or discrete-log
  claim and does not enumerate the full geometric kernel.
