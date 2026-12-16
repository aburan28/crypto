# Equal cosets on a smooth genus-two theta

16 December 2026 · T-900 · [Fixed-surface theorem](../genus2-theta-fixed/README.md) · [Illustrated summary](report.pdf) · [Rust replay](check.rs) · [Lean proof map](#proof-map)

**Each coset of the subgroup of triples contains exactly $(q+1)/3$ rational points of the smooth theta.** This holds for every base-field translate in the family below. At $q=17$ the group has order 321 and the three counts are $6,6,6$. The descended product theta on the same surface contributes just one point in total.

![Rational points in the three cosets at q=17, with six points in each for the smooth theta and one point in the first for the product.](cosets.svg)

## Statement and hypotheses

Let $q\ge17$ be an odd prime power congruent to $2$ modulo three. Set $k=\mathbb F_q$, $K=\mathbb F_{q^2}$, and write $\sigma$ for conjugation over $k$. Let $E/K$ have trace $3-2q$. On $A=\operatorname{Res}_{K/k}E$ use $q$-Frobenius $F$, the descended product polarization for adjoints, and $S=F+F^\dagger=F+q/F$. Put $G=A(k)$ and $H=3G$.

Here is how the [polarization calculation in #8478](../genus2-theta-fixed/README.md#a-polarization-directly-on-the-weil-restriction) applies. The Frobenius trace on $E$ gives $S^2=3$. Thus $L=2+S$ is a totally positive symmetric unit with inverse $2-S$, defining a principal polarization. The elliptic curve is ordinary since its trace is prime to the characteristic. Its Frobenius discriminant is $-3(4q-3)$. A geometric splitting of $L$ would force a degree-three elliptic endomorphism. By the [norm-three calculation](../genus2-theta-fixed/README.md#a-norm-of-three-forces-the-maximal-eisenstein-order), that would force the endomorphism field to be $\mathbb Q(\sqrt{-3})$ and $4q-3$ to be a square. But $4q-3\equiv2\bmod3$. This also rules out $j(E)=0$.

Consequently the polarized surface is a [genus-two Jacobian over $k$](https://www.numdam.org/item/10.5802/aif.2430.pdf#page=3). Its Frobenius exchanges the two factors, so its trace is zero. The [Jacobian point-count formula](https://www.jmilne.org/math/xnotes/JVs.pdf#page=35) gives $q+1$ points on the curve. Subtracting any one of them in the Abel embedding gives a theta over $k$. By the real unit calculation of #8478 every smooth principal polarization over $k$ is equivalent to this one by a $k$-automorphism. Such automorphisms preserve $H$.

We claim that for each smooth principal theta divisor $C'$ over $k$ and every $a\in G$,

```math
\#\big(C'(k)\cap(a+H)\big)=(q+1)/3.
```

In particular the intersection with $H$ cannot be a singleton. The condition that the divisor be defined over $k$ is part of the claim.

## Reduce the count to an elliptic trace

The group $G\simeq E(K)$ has order $N=(q+1)^2-3\equiv6\bmod9$, which is odd. Its three-primary subgroup has order three. Hence $[G:H]=3$. For a given principal polarization any two effective theta representatives differ by a unique translation, by the isomorphism with the dual variety and the one-dimensional space of sections ([Milne, AV §13](https://www.jmilne.org/math/xnotes/AVs.pdf#page=25)). The translation is rational when both divisors are. If inversion sends one representative to its translate by $b$, translating it by $b/2$ gives a symmetric representative $C$. It is unique even over $K$ since $\#A(K)=N^2$ is odd.

On $C$, inversion $\iota$ is hyperelliptic. In an Abel embedding the two points of a hyperelliptic pair sum to a constant because the pair is a canonical divisor. The translation stabilizer is trivial and $-C=C$, so that constant is zero. Also $0\notin C$ since $C(k)$ has even size and the origin would be its only possible rational fixed point. Write $n_0,n_+,n_-$ for the three counts, starting with $H$. Inversion gives $n_+=n_-$.

### An étale triple cover

Use geometric three-torsion $V=A[3](\bar k)$ and $W=(F-1)V$. The space $V$ has dimension four and $V^F=G[3]$ has order three, so $W$ is a hyperplane. Since $W$ is Galois stable, the [finite subgroup quotient and factorization](https://www.jmilne.org/math/CourseNotes/AVc.pdf#page=45) descend to $k$ by uniqueness. Write

```math
u:A\to B=A/W,\qquad f:B\to A,\qquad fu=[3].
```

The kernel of $f$ is $V/W$ of order three with trivial Frobenius action. For $P\in G$ choose $3z=P$. The lift $u(z)$ is rational precisely when $(F-1)z\in W$, equivalently when $z$ can be adjusted by a member of $V$ to be rational. Thus $X=f^{-1}C$ has three rational points above each point counted by $n_0$ and none above the others.

The cover is geometrically connected. Otherwise its group of prime order would permute its components transitively, giving three degree-one components over $\bar k$. A section would lift the inclusion of $C$ to $B$. Subtracting base points and using the [Jacobian universal property](https://www.jmilne.org/math/xnotes/JVs.pdf#page=19) would then factor the isomorphism $J(C)\to A$ through $f$. This is impossible by multiplicativity of degrees.

By [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B), $X$ has genus four. Inversion fixes six points on $X$, one over each Weierstrass point since inversion on each such fibre has the form $i\mapsto b-i$ on $\mathbb F_3$. Thus $D=X/\iota$ has genus one.

### Count rational orbits

For a rational orbit under inversion, the numbers of points fixed by $F$ and by $-F$ add to two. A singleton contributes once to each. A pair is fixed pointwise by exactly one of those maps. Since $C/\iota$ is the canonical projective line, $C$ has $2(q+1)-(q+1)=q+1$ geometric points fixed by $-F$. Each has exactly one lift fixed by $-F$ because $F$ acts trivially on the kernel of $f$. Applying the same count on $X$ gives

```math
2\#D(k)=3n_0+q+1.
```

In particular $D$ has a rational point. For $e=q+1-\#D(k)$ we obtain

```math
(n_0,n_+,n_-)=\big((q+1-2e)/3,(q+1+e)/3,(q+1+e)/3\big).
```


## Why the trace vanishes

Over $K$ write $A_K=E\times E^\sigma$ and $S=\left(\begin{smallmatrix}0&s^\dagger\\s&0\end{smallmatrix}\right)$. Both compositions of the off-diagonal maps are multiplication by three. Define

```math
R=\begin{pmatrix}1&s^\dagger\\-s&-2\end{pmatrix},\qquad
U=\begin{pmatrix}-1&-s^\dagger\\0&1\end{pmatrix}.
```

Multiplication gives $R^2+R+1=0$, $U^2=1$, $URU=R^{-1}$ and $R^\dagger L R=U^\dagger L U=L$. Thus both preserve the unique symmetric $C$ over $K$.

The fixed subgroup of $R$ is $M=\ker s\times\ker s^\dagger$ of order nine. Indeed the first equation forces $s^\dagger Q=0$ and hence $3Q=0$, leaving $sP=0$ in the second. On $C$, Riemann–Hurwitz for this order-three action gives $2=3(2g'-2)+2r$ for quotient genus $g'$ and $r$ fixed points. The options are four or one. The fixed points occur in opposite pairs since $M$ has odd order and $0\notin C$. Thus there are four.

None lies on an axis. On the first axis in $M$, $-U$ fixes every point, and on the second $U$ does. Both conjugate $R$ to its inverse. At a common fixed point the order-three tangent multiplier would therefore equal its inverse and be one. A nonidentity automorphism of order three cannot be tangent to the identity in characteristic prime to three. In a local parameter, iteration three times would triple its first nonzero higher coefficient. Thus **all four points of $M$ with both entries nonzero lie on $C$**.

### The action survives the cover

On $V$, $FS=F^2-1$ and $S^2=0$, so $SV=M\subset W$ by dimensions. Also $(R-1)V\subset M$ by the matrix. Thus $R$ preserves $W$ and lifts through $u$ to an automorphism $\widetilde R$ of $B$ with $f\widetilde R=Rf$. Its fixed subgroup maps onto

```math
f\big(\ker(\widetilde R-1)\big)=(1-R^{-1})W.
```

Indeed $u(z)$ is fixed exactly when $(1-R)z\in W$, and $(1-R^{-1})(1-R)=[3]$. Surjectivity of $1-R$ gives the reverse inclusion.

To compute this image, choose a basis of $E[3]$ and transport it by $F$ to the second factor. On the first factor $F^2$ has polynomial $(z-1)^2$ modulo three by the elliptic [Frobenius characteristic equation](https://math.mit.edu/classes/18.783/2025/LectureNotes6.pdf#page=6). It cannot be the identity since nine does not divide $N$. In a Jordan basis

```math
F(a,b,c,d)=(c+d,d,a,b),\qquad
(R-1)(a,b,c,d)=(d,0,-b,0),
```

using $S=F-F^{-1}$ on $V$. The latter map squares to zero, so $1-R^{-1}=R-1$ there. Applying it to $(F-1)(a,b,c,d)$ gives $(b-d,0,b-d,0)$. Both nonzero points of this image line are mixed, hence lie on $C$. The lift therefore has a fixed point on $X$.

Since $\widetilde R$ commutes with inversion, it acts on $D$. The action has order three. Indeed $\widetilde R-1$ has finite kernel by the isogeny $u$ and finiteness of $M$, and the deck group of $X\to D$ has order two. Moving a geometric fixed point to the origin gives a geometric elliptic automorphism of order three. [Sutherland, Theorem 26.11](https://math.mit.edu/classes/18.782/2023sp/LectureNotes26.pdf#page=4) yields **$j(D)=0$**. This step only requires the automorphism over an algebraic closure.

With a rational origin the auxiliary curve $D$ has a short model $y^2=x^3+B_0$ over $k$. Cubing permutes $k$, so each $y$ gives one $x$. There is also one point at infinity. Hence $e=0$. The orbit formula gives the claimed equality. Translating over $k$ permutes the counts. On the product axes the only rational pair $(P,P^\sigma)$ is obtained from $P=0$, so a translate contributes one point to a single coset.

## The example at 17

Use the [explicit divisor and descent in #8478](../genus2-theta-fixed/witness.md). Here $u^2=3$ and $E:y^2=x^3+ux+2+3u$. Encode $(P,Q^\sigma)$ by $(P,Q)$. Upstairs the equation is

```math
x(Y)^\sigma=M(x(X)),\qquad M(z)=(z+5u)/(13uz+1).
```

In these coordinates the map to the theta is $(X,Y)\mapsto(X-18Y,2Y)$ on the finite group. The inverse of a diagonal pair $(P,P)$ is $(10P,161P)$ since $322P=P$. The [Rust checker](check.rs) checks the equation projectively on these 321 lifts. Separately it starts from all 103,041 pairs upstairs, treats the pole and infinity explicitly, and tests whether $X=20Y$. It compares the resulting sets of diagonal points.

With $T=(13+5u,7+5u)$ of order three the program builds $3G+iT$ directly and checks the label by $[107]P=[2i]T$. It tests every rational shift. The [output](counts.txt) lists abscissas with multiplicity in the basis $(1,u)$. Their union agrees with the [earlier point table](../genus2-theta-fixed/counts.txt). The two enumerations share field and group operations.

## Proof map

[Cosets.lean](Cosets.lean) uses Lean 4.35.0 and Std only. The [axiom audit](lean-check.txt) lists the standard foundations for each checked implication. The names below are in the namespace `ThetaCosets`.

| Declarations | Scope |
| --- | --- |
| `image`, `preimage` | In the displayed basis the image of $F-1$ is the hyperplane with second and fourth entries summing to zero. |
| `stable` | The image of $R-1$ lies in that hyperplane, by an explicit preimage. |
| `line`, `onto` | The composite has exactly the stated diagonal image on the four coordinates over $\mathbb F_3$. |
| `orbits` | Count identity given the numbers of singleton, split and exchanged orbits. |
| `equal` | Equal counts from inversion symmetry, the total and both orbit equations after substituting $\#D(k)=q+1$. |

The curve geometry, choice of basis, existence of the lifts, and trace argument are written proofs. Lean checks neither a model of the varieties nor the full theorem. The replay concerns finite incidence only.

From the repository root with Rust 1.100.1, the pinned Lean toolchain and the lab wrapper, run

~~~sh
set -eu
d=docs/genus2-theta-cosets
w=$(mktemp -d)
rustfmt --edition 2021 --check "$d/check.rs"
for opt in 0 3; do
  exp build -- rustc --edition 2021 -D warnings -C opt-level=$opt -C overflow-checks=yes "$d/check.rs" -o "$w/check"
  exp compute -- "$w/check" > "$w/output"
  diff -u "$d/counts.txt" "$w/output"
  exp build -- rustc --edition 2021 -D warnings -C opt-level=$opt -C overflow-checks=yes --test "$d/check.rs" -o "$w/test"
  exp compute -- "$w/test"
done
exp build -- bash tools/lean/proof-gate.sh --out "$w/lean" "$d/Cosets.lean"
~~~

On 16 December 2026 ecdb returned genus-two rows of orders 324, 285 and 324 at 17 and no entries at 289 in either the curve summary or the isogeny class lookup. The explicit construction above replays offline. The earlier surface totals are unchanged. The new [diagram](cosets.svg) refines those totals into cosets.

The [one-page summary](report.pdf) uses [Typst source](report.typ). From this directory rebuild it with

~~~sh
uv run --no-project --with typst==0.15.2 python -c "import typst; typst.compile('report.typ', output='report.pdf', timestamp=1797408000)"
~~~
