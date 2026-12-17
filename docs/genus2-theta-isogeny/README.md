# One isogeny class, two rational theta counts

16 December 2026 · T-891 · [One-page report](report.pdf) · [Exact counts](counts.txt) · [Reproduction](#reproduce)

**The two surfaces have 291 rational points each. Their chosen theta divisors have 1 and 18. The least degree of an isogeny over the base field between the underlying abelian varieties is 36 in either direction.** A degree-five and a degree-seven elliptic map together give the construction. The minimum concerns this particular pair over 17.

![The two theta counts and the map through the elliptic product](isogeny.svg)

## The witness

Let $k=\mathbb F_{17}$, $K=k[u]/(u^2-3)$, $\sigma(u)=-u$, and let $R$ denote restriction of scalars from $K$ to $k$. Compare

* $A=R(E)$ for $E:y^2=x^3+x+5+u$ with the [descended product polarization of #8471](../genus2-theta-descent/README.md).
* $J=\operatorname{Jac}(X)$ with its canonical polarization, for the smooth completion of $X:y^2=(x^3+x+3)(x^3+8x+14)$.

The distinct cubics have no root in $k$, so are separable, irreducible and coprime. The six branch points give genus two by Riemann–Hurwitz. In the chart $z=1/x$, $w=y/x^3$ the two smooth points above $z=0$ have $w=\pm1$. Direct substitution gives 16 affine points over $k$ and 290 over $K$.

| Surface | Polarized theta representative | Surface over $k$ | Theta over $k$ | Theta over $K$ |
| --- | --- | ---: | ---: | ---: |
| $A$ | Descended axes | 291 | 1 | 581 |
| $J$ | Abel image | 291 | 18 | 292 |

Indeed, $A(k)=E(K)$. In geometric coordinates a rational point is $(P,\sigma P)$ and belongs to the axes exactly when $P=0$. Over $K$ the axes have $2\cdot291-1$ points. On $J$, subtract either rational point at infinity in the [Abel embedding](https://www.jmilne.org/math/xnotes/JVs.pdf#page=7). Its image is a smooth theta divisor isomorphic to $X$ (see also [Milne, §6](https://www.jmilne.org/math/xnotes/JVs.pdf#page=21)). Both representatives contain the identity. The example addresses invariance under isogeny. The two underlying abelian varieties are distinct over $k$.

Over $k$ and $K$ the curve counts 18 and 292 give Frobenius power sums 0 and $-2$. Newton's identity gives the middle coefficient 1. The common Weil polynomial is
$$
P(T)=T^4+T^2+289 .
$$
For $A$ this follows since Frobenius exchanges the axes and its square on the first has trace $289+1-291=-1$. In particular $P(1)=291$. The polynomial has no real root. Monic integral quadratic factors would have opposite linear coefficients. If these vanish the discriminant in $T^2$ is negative. Otherwise their constant terms coincide and are $\pm17$, making a square equal to 33 or $-35$. Thus $P$ is irreducible. This gives a simple ordinary class, geometrically split up to isogeny. As a check, none of the Jacobian exclusions in [Howe, Nart and Ritzenthaler, Theorem 1.2 and Table 1.2](https://www.numdam.org/item/10.5802/aif.2430.pdf#page=3) applies at $a=0,b=1$ and $p$-rank two.

## Elliptic quotients and the source isomorphism

Use $\dagger$ for adjunction under the stated principal polarizations. We allow arbitrary base-field isogenies between the underlying surfaces. Write
$$
C:y^2=x^3+(5+3u)x+14+13u,\qquad B:y^2=x^3+13ux+4+u .
$$
The curves $E,C,B$ and their conjugates each have 291 points over $K$. Their $K$-Frobenius $F$ satisfies [the elliptic characteristic equation](https://math.mit.edu/classes/18.783/2025/LectureNotes6.pdf#page=6) $F^2+F+289=0$.

### The degree-four quotient

Set $w=(x-7-3u)/(x-7+3u)$ and $Y=y(1-w)^3$ on $X$. Substitution gives
$$
Y^2=(10+u)w^6+13w^4+13w^2+(10-u).
$$
The map $(w^2,Y)$ has degree two to the displayed cubic in $T=w^2$. With $a=10+u$, its short coordinates $(aT+13/3,aY)$ give $B$. Conjugation sends $(w,Y)$ to $(1/w,-Y/w^3)$, giving the other degree-two cover to $B^\sigma$.

The two pushforwards on $J_K$ are exchanged by conjugation. Together they descend to $r:J\to R(B)$. To check the polarization directly, each cover's pushforward after pullback is multiplication by two. The involution $(w,Y)\mapsto(-w,Y)$ preserves the first cover and negates the second, so the mixed compositions equal their negatives and vanish. Here pullback is adjoint to pushforward and a homomorphism with finite image is zero. Hence $rr^\dagger=[2]$, so $r$ is an isogeny of degree four and $r^\dagger r=[2]$. This also agrees with the split Richelot construction in [Florit–Smith, §2.1](https://arxiv.org/pdf/2101.00917#page=2).

### A second product description of the source

On $A$ and $A'=R(C)$ put $S=\pi+\pi^\dagger$ for $k$-Frobenius $\pi$. Then $\pi^\dagger=17/\pi$ and $S^2=33$. The symmetric integral $k$-endomorphisms form $\mathbb Z[S]$. Indeed, the rational algebra contains $\mathbb Q[\pi]$ and has dimension at most four since the Tate-module centralizer has dimension four. Use [Milne, Theorem 12.5, Proposition 12.9](https://www.jmilne.org/math/xnotes/AVs.pdf#page=21) and [Lemma 19.2](https://www.jmilne.org/math/xnotes/AVs.pdf#page=41). The involution on the quartic field has fixed field $\mathbb Q(S)$. Its largest possible order is $\mathbb Z[(1+S)/2]$, of index two over $\mathbb Z[S]$. The larger order would force $S=1$ on two-torsion, thus $\pi^3=1$ there. This contradicts exchange of the axes by an odd Frobenius power. On each product $S$ is off-diagonal with dual entries of degree 33.

Put $\varepsilon=23+4S$, a unit with inverse $23-4S$. We need an isomorphism $i:A'\to A$ satisfying $ii^\dagger=\varepsilon$. Set $g=6+S$ on $A$. Then $g^2=3\varepsilon$ and $(6-S)g=3$. Its kernel has order nine, lies in three-torsion, and equals there the kernel of $S$. Thus on the product it is the order-three subgroup on each elliptic axis. Each is defined over $K$. The unique stable order-three subgroup on $E$ has nonzero abscissa $7+4u$. The tangent formula checks the flex condition, and [Vélu's formulas](https://math.mit.edu/classes/18.783/2025/LectureNotes5.pdf#page=7) give the quotient $C$. Uniqueness follows since $F$ has only eigenvalue 1 modulo three and 291 is divisible by three exactly once.

Let $h:A\to A'$ be restriction of this degree-three elliptic map. Equality of kernels gives $g=ih$ for a $k$-isomorphism $i$. Now $hh^\dagger=3$ by the elliptic dual formula, so $ii^\dagger=\varepsilon$. This changes the polarization on the same underlying surface.

## Lower bound for arbitrary isogenies

Suppose $f:A\to J$ has degree $d\le36$. Duality covers the opposite direction. Over the cubic extension $k_3$ all six branch points of $X$ are rational, so $J[2](k_3)$ has order 16 by the [description by pairs of branch points, Lemma 4](https://afolsom.people.amherst.edu/CastryckFolsomHubrechtsSutherland-PLMS12.pdf#page=21). In contrast $A[2](k_3)=E[2](\mathbb F_{17^6})$ has at most four elements. Restricting $f^\dagger$ to these points gives a kernel containing a subgroup of order divisible by four. Hence $4\mid d$.

We have
$$
f^\dagger f=x+yS,\qquad d=x^2-33y^2,\qquad x>0 .
$$
Indeed the two eigenvalues of $S$ each occur twice, so the determinant gives the absolute norm. Restriction of the pullback to one elliptic axis gives positive degree $x$. Precomposition by the isogeny $x-yS$ gives positive restriction degree $x(x^2-33y^2)$, fixing the sign.

### Bound the search by minimizing the diagonal coefficient

Among maps of degree $d$ with either source $A,A'$ and target $J$, choose one with least positive $x$. We can multiply the pullback by either $\varepsilon$ or $\varepsilon^{-1}$ while switching sources. From $A$ precompose by $i$ or $i\varepsilon^{-1}$, and from $A'$ use $i^{-1}$ or $i^{-1}\varepsilon$. These maps intertwine $S$, since they commute with Frobenius. Thus both new diagonal coefficients $23x\pm132y$ are at least $x$. It follows that $6|y|\le x$, hence $x^2\le12d$.

Write the normalized source as $R(L)$ with $L=E$ or $C$. Over $K$ the map $M=rf$ has matrix
$$
M=\begin{pmatrix}p&q^\sigma\\ q&p^\sigma\end{pmatrix},\qquad
p:L\to B,\quad q:L\to B^\sigma .
$$
Put $m=\deg p$, $n=\deg q$, allowing zero. From $M^\dagger M=2(x+yS)$ one obtains
$$
m+n=2x,\qquad mn\ge33y^2 .
$$
Indeed the lower left entry is a sum of two elliptic maps of degree $mn$ and has degree $132y^2$. The degree of their sum plus that of their difference is $4mn$ by [additivity of elliptic duality](https://math.mit.edu/classes/18.783/2025/LectureNotes6.pdf#page=5).

After sorting the two degrees so that $m\le n$, the product inequality gives $(x-m)^2\le d$. For $d\le36$, $x\le20$ and $|y|\le3$. The two coefficients have the same parity. For $|y|=0$ the positive even choices are $2,4,6$. For $|y|=1,2,3$, the respective intervals $33y^2<x^2\le33y^2+36$ allow only $7$, $12$, and no value of the required parity. This gives the full table.

| $d$ | $x$ | $\lvert y\rvert$ | Possible smaller component degree before elliptic tests | Surviving unordered pair |
| ---: | ---: | ---: | --- | --- |
| 4 | 2 | 0 | 0 through 2 | none |
| 12 | 12 | 2 | 9 through 12 | none |
| 16 | 4 | 0 | 0 through 4 | none |
| 16 | 7 | 1 | 3 through 7 | none |
| 36 | 6 | 0 | 0 through 6 | 5 and 7 |

### Elliptic exclusions

These are the elliptic tests, valid for both sources. All nonzero component degrees are at most 15, so all kernels are étale.

* The $j$-values of $E,C$ are $4+12u,13+2u$. Those of $B,B^\sigma$ are $6+5u,6+12u$. This excludes degree one. Each source has a unique stable subgroup of order three, since $F$ acts by 1 on a stable line and $3$ divides 291 exactly once. Their degree-three quotients are each other by duality. Thus degree three is impossible too.
* Any even kernel here must contain full two-torsion. Otherwise its two-primary part would be cyclic with a stable point of order two, contrary to odd point count. Factoring through multiplication by two divides the degree by four. This excludes all positive even degrees up to 15 using the preceding exclusions and the absence of degree two.
* A stable cyclic subgroup of order nine or thirteen would require a root of $X^2+X+289$ modulo that order. A root modulo nine must be 1 modulo three and gives residue 3 modulo nine. The discriminant modulo thirteen is the nonsquare 2. A noncyclic kernel of order nine is full three-torsion, giving back the source.
* Two degree-seven maps to the two distinct targets would need different stable lines. The only eigenvalue modulo seven is 3. Two such lines force $F-3$ to kill all seven-torsion, though its degree $301$ is not divisible by 49. Thus the pair $(7,7)$ is excluded.

These tests leave only degrees $0,5,7,11,15$ for each component and exclude the repeated seven. Intersecting with the table rules out every $d<36$. A surviving numerical pair alone does not give a map.

## Construct a map of degree 36

### The degree-five component

Use $A'=R(C)$. For $C$ put $a=5+3u$, $b=14+13u$, $s=7+3u$, $t=9+4u$ and $H=X^2-sX+t$. The discriminant $6+9u$ has norm 14, a nonsquare in $k$. For either root $z$,
$$
(3z^2+a)^2=4(z^3+az+b)(s+z),\qquad z^3+az+b\ne0 .
$$
Thus doubling interchanges the two abscissas. Fourfold multiplication returns to the initial abscissa, and three-torsion would have fixed the abscissa under doubling. Hence these four points together with zero form a stable order-five subgroup. [Vélu's formulas, Theorem 5.15](https://math.mit.edu/classes/18.783/2025/LectureNotes5.pdf#page=7) give the quotient coefficients $(1+11u,7)$. Scaling the coordinates by $\lambda^2,\lambda^3$ for $\lambda=11+4u$ gives $B$ over $K$. Denote this map by $p:C\to B$.

A separate rational-function certificate for the map before scaling is $(N/H^2,y(N/H^2)')$, with the coefficients of $N$ in increasing order
$$
(1+15u,\ 5+7u,\ 11+10u,\ 3+11u,\ 3+11u,\ 1).
$$
The Rust replay tests coprimality and evaluates the cleared equation at all 289 inputs. Its degree is at most 15, so the identity holds as a polynomial.

### The degree-seven component and cancellation

On $A'$ the map $\pi-\pi^\dagger$ is skew-adjoint and off-diagonal. Call its lower left entry $W:C\to C^\sigma$. Then $(W^\sigma)^\dagger=-W$ and $\deg W=35$, since $(\pi-\pi^\dagger)^2=S^2-68=-35$. On $\ker p$, $F=\pi^2$ acts by the only root modulo five of $X^2+X+289$, namely $2\equiv17\bmod5$. Thus $\pi(\pi-\pi^\dagger)=\pi^2-17$ kills that subgroup. Frobenius is injective on geometric points and the subgroup is étale. It follows that $W=\ell p$ for a degree-seven map $\ell:B\to C^\sigma$ over $K$ by the quotient property.

Set $q=(\ell^\dagger)^\sigma$ and form $M$ as in the displayed matrix. Its conjugate columns ensure descent to $k$. The lower left entry of $M^\dagger M$ is
$$
(q^\sigma)^\dagger p+(p^\sigma)^\dagger q=W+(W^\sigma)^\dagger=0 .
$$
Thus $M^\dagger M=[12]$, so $M$ is an isogeny of degree $144$.

### Lift through the correct Richelot kernel

On $R(B)[2]$ there is exactly one Frobenius-stable plane of dimension two over $\mathbb F_2$. Indeed $R(B)(k)$ has odd order, so $\pi$ has no nonzero fixed point. Its action on any stable plane must cycle the three nonzero elements, making $\pi^3$ the identity there. On the whole four-dimensional space $\pi^3$ exchanges the two axes and squares to one since $F^3=1$ on elliptic two-torsion. Its fixed space is the graph of an isomorphism of the two axes and has dimension two.

The image $M(A'[2])$ is a plane. Its dimension is at least two since $p$ has odd degree, and at most two since $M^\dagger M$ kills two-torsion and $M^\dagger$ also has rank at least two there. Both this plane and $\ker r^\dagger$ are stable, so they coincide. Therefore $r^\dagger M$ kills $A'[2]$ and factors uniquely over $k$ through $[2]_{A'}$. Write $f'[2]=r^\dagger M$. Then $rf'=M$ by cancellation, and
$$
\deg f'=\frac{\deg r^\dagger\deg M}{\deg[2]_{A'}}=\frac{4\cdot144}{16}=36 .
$$
Finally $f'i^{-1}:A\to J$ realizes the claimed minimum. Its adjoint gives the reverse direction. This constructs the map by quotient properties, without requiring expanded genus-two coordinate formulas.

## Evidence and scope

The [Rust checker](check.rs) uses direct affine point enumeration with the infinity terms, checks the model changes and both elliptic quotient identities, and enumerates the integer cases and all 35 two-dimensional subspaces of the four-dimensional two-torsion space. For the plane check identify the two axes by Frobenius. In these bases its action is $(x,y)\mapsto(Fy,x)$, where $F$ cycles the three nonzero vectors. The [transcript](counts.txt) gives the exact results. The 16 December 2026 ecdb lookup returned three genus-two rows at 17 with orders 324, 285 and 324 and no elliptic row at 289. The witness is constructed here and replay needs no database.

### Proof map

[Minimum.lean](Minimum.lean) uses the standard library in Lean 4.35.0. Its three theorems concern the integer lower bound.

| Statement | Coverage |
| --- | --- |
| Adjacent unit moves bound the trace | `ThetaMinimum.reduceTrace` derives the square bound from minimality and the norm equation. |
| All normalized triples | `ThetaMinimum.smallNorm` checks the finite rectangle independently of Rust. |
| Only degree 36 remains | `ThetaMinimum.minimum` takes the geometric constraints, with the absolute second coefficient and ordered component degrees, and derives the degree and the pair 5, 7. |
| Geometry, realizability and descent | Written arguments above. No Lean model of the polarized surfaces or their isogenies is supplied. |

## Reproduce

From the repository root, with Rust 1.100.1 and the pinned Lean toolchain, run

```sh
set -eu
d=docs/genus2-theta-isogeny
w=$(mktemp -d)
rustfmt --edition 2021 --check "$d/check.rs"
for opt in 0 3; do
    exp build -- rustc --edition 2021 -Dwarnings -C overflow-checks=yes \
        -C opt-level=$opt "$d/check.rs" -o "$w/check$opt"
    exp compute -- "$w/check$opt" > "$w/out$opt"
    diff -u "$d/counts.txt" "$w/out$opt"
done
exp build -- bash tools/lean/proof-gate.sh --out "$w/lean" "$d/Minimum.lean"
```

[Editable diagram](isogeny.svg) · [Typst source](report.typ). In this directory with the Typst 0.15.2 Python wheel installed, run

```sh
python3 -c "import typst; typst.compile('report.typ', output='report.pdf', timestamp=1797408000)"
```
