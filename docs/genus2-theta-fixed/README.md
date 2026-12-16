# When one surface has theta counts 1 and q+1

16 December 2026 · T-894 · [Explicit divisor over 17](witness.md) · [Arithmetic](check.rs) · [Transcript](counts.txt) · [Proof map and replay](#proof-map-and-replay) · [One-page report](report.pdf)

**Every odd prime power $q\ge17$ of characteristic other than three works.** Let $k=\mathbb F_q$ and $K=\mathbb F_{q^2}$. There is an ordinary elliptic curve $E/K$ of trace $t=3-2q$ for which the single underlying $k$-simple abelian surface $A=\operatorname{Res}_{K/k}E$ carries the following two principal polarizations over $k$.

| Theta representative | Points over $k$ | Points over $K$ |
| --- | ---: | ---: |
| Descended product axes | $1$ | $2(q^2+2q-2)-1$ |
| Smooth genus-two curve | $q+1$ | $q^2+4q-5$ |

In fact, **within this trace family the switch is possible exactly when $j(E)\ne0$**. If $4q-3$ is a square, the class contains both kinds of elliptic curves. The endomorphism order distinguishes them. The 256-bit certificate below deliberately tests this case.

[The earlier comparison](../genus2-theta-isogeny/README.md) changed surfaces by an isogeny over $\mathbb F_{17}$. Here the group law and Frobenius stay fixed. The [worked example](witness.md) gives an equation on a cover, establishes descent to the specified surface and checks all 103,041 pairs over the quadratic extension.

## Choose the order first

Write $q=p^e$ and $F$ for the $K$-Frobenius on $E$. We seek the following characteristic polynomial and discriminant

$$
X^2-tX+q^2,\qquad \Delta=t^2-4q^2=-3(4q-3).
$$

We have $|t|<2q$ and $t\equiv3\bmod p$. Apply [Waterhouse, Theorems 4.1(1) and 4.2(2)](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) with field size **$q^2$**. The ordinary isogeny class exists and every order containing $F$ in its imaginary quadratic field occurs. In particular we may choose
$\operatorname{End}_K E=\mathbb Z[F]$. All geometric endomorphisms of an ordinary elliptic curve over a finite field are already defined over its field of definition. Indeed the geometric algebra is commutative, so each endomorphism commutes with $F$. The identity $Ff=f^{(q^2)}F$ and surjectivity of $F$ give descent. Elliptic degree on this order is the field norm, since the dual sends $F$ to $q^2/F=t-F$.

For this choice of order there is **no endomorphism of degree three**. For integers $a,b$ we have

$$
4N(a+bF)=(2a+tb)^2+3(4q-3)b^2.
$$

When $b\ne0$ the second term alone exceeds 12. When $b=0$ the norm is a square. This argument is uniform even if $4q-3=m^2$. In that case the order has discriminant $-3m^2$, hence conductor $m>1$ in the Eisenstein integers. Since $m^2\equiv -3\bmod p$, the conductor is prime to $p$.

## A polarization directly on the Weil restriction

For now let $E$ be **any** member of the trace class. Over $K$ write $A_K=E\times E^\sigma$, with $\sigma$ the nontrivial automorphism of $K/k$. The product principal polarization $\lambda_0$ descends, with theta the union of axes. The points of $A(k)$ are $(P,P^\sigma)$ with $P\in E(K)$, giving only the origin on the axes. The surface point count is $q^2+1-t=q^2+2q-2$. Over $K$ the axes meet in just the origin, giving the first row of the table.

The surface is ordinary by the product description. Its $k$-Frobenius $\pi$ exchanges the axes and its square acts by the Frobenius maps of the two elliptic factors. Thus $P_\pi(T)=T^4-tT^2+q^2$. This polynomial has no real root. A factorization into monic integral quadratics must have opposite linear coefficients. If they vanish, the discriminant in $T^2$ must be nonnegative, contrary to $\Delta<0$. Otherwise the constant terms coincide and equal $\pm q$. The square of a linear coefficient must then equal $t+2q=3$ or $t-2q=3-4q<0$. Both are impossible. This gives irreducibility, hence simplicity over $k$.

Write $\dagger$ for adjunction under $\lambda_0$. Using [Milne, Abelian Varieties, Lemma 19.2](https://www.jmilne.org/math/xnotes/AVs.pdf#page=41), set

$$
S=\pi+\pi^\dagger=\pi+q/\pi,\qquad
S^2=t+2q=3,\qquad H=2+S.
$$

Both $\pi$ and $\pi^\dagger$ are off-diagonal. Write $S=\left(\begin{smallmatrix}0&s^\dagger\\s&0\end{smallmatrix}\right)$ over $K$, so $s:E\to E^\sigma$ has degree three. We claim $\lambda_1=\lambda_0H$ is a principal polarization over $k$. Its inverse relative to $\lambda_0$ is $2-S$. To check ampleness and integrality, put $r(P,Q)=sP+Q$ and let $L_i$ denote the origin bundle on factor $i$. On the product use

$$
L=r^*L_2\otimes\operatorname{pr}_2^*L_2\otimes(\operatorname{pr}_1^*L_1)^{-1}.
$$

The relative matrix of this bundle is $r^\dagger r+\operatorname{diag}(-1,1)=H$. Furthermore $(1+S)^\dagger(1+S)=2H$, and $1+S$ is an isogeny since $(1-S)(1+S)=-2$. Thus $L^{\otimes 2}$ is algebraically equivalent to the pullback of the product bundle by an isogeny. It is ample, hence so is $L$. Here the map from the Néron–Severi group to homomorphisms into the dual is injective, and algebraic equivalence preserves ampleness. See [Milne, §§12–13](https://www.jmilne.org/math/xnotes/AVs.pdf#page=22). The homomorphism $\lambda_1$ itself is defined over $k$ by its Frobenius formula. The curve descends as explained below.

### The degree-three obstruction

If $(A,\lambda_1)$ split as a polarized product geometrically, there would be an elliptic inclusion $(a,b):B\to E\times E^\sigma$ with restricted line bundle of degree one. Expanding the adjoint products using $s^\dagger s=ss^\dagger=3$ gives

$$
2=\deg(2a+s^\dagger b)+\deg b=\deg a+\deg(sa+2b).
$$

For a zero component the other contributes twice its degree. Otherwise both degrees are positive and at most two. Either component of degree two is also impossible. For instance $\deg a=2$ would give $sa=-2b$ and hence $6=4\deg b$. Both maps must therefore be isomorphisms. In particular $E\simeq E^\sigma$ geometrically and composing $s$ with an inverse isomorphism would give an endomorphism of degree three. The choice $\mathbb Z[F]$ excludes this. For a second check, the triangular isogeny $g=\left(\begin{smallmatrix}1&-s^\dagger\\0&2\end{smallmatrix}\right)$ satisfies $g^\dagger H g=2$ and has kernel the graph of $s$ on $E[2]$. Since no geometric isomorphism $E\to E^\sigma$ exists for this order, the same conclusion follows from [Howe, Leprévost and Poonen, Proposition 3](https://math.mit.edu/~poonen/papers/large.pdf#page=7) applied to the graph of $s$ on two-torsion, as in the [explicit quotient over 17](witness.md#a-curve-upstairs-and-its-quotient).

By [Weil's classification, Howe–Nart–Ritzenthaler, Theorem 1.3](https://www.numdam.org/item/10.5802/aif.2430.pdf#page=3), a geometrically indecomposable principally polarized surface over $k$ is a polarized genus-two Jacobian **over $k$**. Thus $(A,\lambda_1)$ is the Jacobian of a smooth curve $C/k$. Its point counts are $q+1$ and $q^2+1-2t$ by the traces of $\pi$ and $\pi^2$ and [Milne, Jacobian Varieties, Theorem 11.1](https://www.jmilne.org/math/xnotes/JVs.pdf#page=35). Subtracting any of the $q+1$ rational points in the [Abel embedding](https://www.jmilne.org/math/xnotes/JVs.pdf#page=7) gives a smooth theta through the origin defined over $k$. The underlying surface has remained $A$ throughout.

## Exactly which members work?

### A norm of three forces the maximal Eisenstein order

Let $D$ be the discriminant of the actual endomorphism order. The relation $\Delta=D[\operatorname{End}E:\mathbb Z[F]]^2$ shows that $D$ is odd and divisible by three exactly once, since $p\ne3$. If the order contains an element $\alpha$ of norm three, this element is nonscalar with integer trace $c$ satisfying $|c|\le3$. The order it generates has discriminant $c^2-12$, one of $-12,-11,-8,-3$. If $g$ is the index of $\mathbb Z[\alpha]$ in the endomorphism ring, this discriminant is $Dg^2$. In particular $|D|\le12$ and $9\nmid D$. The only possible odd $D$ divisible by three is $-3$.

The order of discriminant $-3$ is precisely the maximal Eisenstein order, equivalently $j(E)=0$. Indeed its units include a primitive cube root of unity. Conversely an elliptic curve with $j=0$ has such an automorphism in characteristic at least five, which already generates the maximal order. See [Sutherland, Theorem 26.11](https://math.mit.edu/classes/18.782/2023sp/LectureNotes26.pdf#page=4). This order can occur here exactly when $4q-3$ is a square, by the discriminant relation and Waterhouse. Thus all members with $j\ne0$ satisfy the obstruction to splitting.

### At j = 0 every principal polarization splits geometrically

Suppose $j(E)=0$. Choose a geometric isomorphism $\phi:E\to E^\sigma$ and put $\alpha=\phi^{-1}s$. In the Eisenstein order there is a unit $u$ with $\operatorname{Tr}(\bar u\alpha)=-3$. Indeed the six norm-three elements are the six unit multiples of $(-3+\sqrt{-3})/2$. One checks this by solving $a^2+3b^2=12$ for the element $(a+b\sqrt{-3})/2$. On the graph $v=(1,\phi u)$ the two diagonal entries each contribute two. Since $\phi^\dagger=\phi^{-1}$, the two remaining terms are conjugate. Thus the line bundle inducing $\lambda_1$ restricts with degree
$4+\bar u\alpha+\bar\alpha u=1$.
This gives a product decomposition geometrically. The adjoint of $v$ for $\lambda_1$ is a retraction since its composite with $v$ is one. Writing $w$ for this retraction, the inverse to addition from $E\times\ker w$ is $z\mapsto(wz,z-vwz)$. Hence the kernel is connected and the two factors are orthogonal. Their principal polarizations give the original one.

To see why no third choice can help, the symmetric integral $k$-endomorphisms relative to $\lambda_0$ are precisely $\mathbb Z[S]$. Irreducibility gives a quartic field $\mathbb Q[\pi]$. Its dimension exhausts the Tate-module centralizer because $\pi$ has four distinct eigenvalues, using [Milne, Theorem 12.5](https://www.jmilne.org/math/xnotes/AVs.pdf#page=21). Adjunction is a nonidentity involution with fixed field $\mathbb Q(S)$, whose full ring of integers is already $\mathbb Z[\sqrt 3]$.

Any other principal polarization relative to $\lambda_0$ is a symmetric unit $x+yS$ with $x>0$ by restriction to an axis. Its norm is one since $-1$ is impossible modulo three. The smallest totally positive unit above one is $2+\sqrt3$, by the Pell equation $x^2-3y^2=1$. Dividing by its powers reduces to the interval $[1,2+\sqrt3)$, containing only the identity. Pullback by $H^n$ multiplies the relative unit by $H^{2n}$. Consequently every principal polarization over $k$ is equivalent to $\lambda_0$ or $\lambda_1$. At $j=0$ both are geometrically split. A product principal polarization has only translates of its two axes as theta divisors, by the one-dimensional space of sections and the isomorphism with the dual. None is smooth.

### Small check of the two outcomes

At $q=31$ one has $4q-3=11^2$. Take $K=\mathbb F_{31}[i]/(i^2+1)$. A norm character sum in [check.rs](check.rs) gives the following two examples. In each row the elliptic equation is $y^2=x^3+ax+b$.

| $a$ | $b$ | $j$ | $\#E(K)$ | Endomorphism discriminant | Smooth theta on $A$ |
| --- | --- | --- | ---: | ---: | --- |
| $0$ | $1+5i$ | $0$ | 1021 | $-3$ | impossible |
| $1$ | $5+14i$ | $20+17i$ | 1021 | $-363$ | 32 rational points |

The discriminants follow because 11 is prime and the only possible conductors divide 11. The two rows yield different surfaces by the classification above. In the second row both polarizations live on the same surface. The two character sums check the input to the theorem, while the polarization and descent conclusions use the proof above.

## A 256-bit prime in the square case

Set $h=2^{31}3^{61}$ and $q=h^2+h+1$. Then $4q-3=(2h+1)^2$. The exact decimal prime is

~~~text
74585225475768505275289058013357671337943615604052222282057042084890966753281
~~~

Here is the whole primality argument. Put $B=5h$. The [integer replay](check.rs) checks $2^{255}\le q<2^{256}$, $B\mid q-1$, $B^2>q$ and

$$
13^{q-1}\equiv1\pmod q,\qquad
\gcd(13^{(q-1)/\ell}-1,q)=1\quad(\ell=2,3,5).
$$

For each prime divisor $r$ of $q$, the multiplicative order of 13 modulo $r$ divides $q-1$ and does not divide any of $(q-1)/\ell$ for the three stated primes. Hence every prime power in $B$ divides this order. This forces $r\ge B+1>\sqrt q$, impossible for the least prime divisor of a composite integer. This is a Pocklington certificate. It needs no primality oracle or factorization of the residual cofactor.

With $m=2h+1$ choose $\operatorname{End}E=\mathbb Z[F]$ of discriminant $-3m^2$ using Waterhouse as above. This **certifies existence** at the stated prime, including a nonmaximal order away from $j=0$. It gives neither elliptic coefficients nor a genus-two equation at that size. It requires no enumeration of the large fields. The [transcript](counts.txt) prints the exact trace and counts.

A 256-bit **base field** here gives a surface of order $(q+1)^2-3$, with elliptic input over the quadratic extension. The two polarizations leave the group and Frobenius unchanged. The counts concern a divisor on that surface. They supply no method or cost bound for recovering a discrete logarithm, no benchmark of an elliptic-net algorithm and no change to the security estimate of a deployed elliptic curve. The $j=0$ conclusion concerns only this trace and this polarization question.

## Proof map and replay

[Fixed.lean](Fixed.lean) uses the Lean 4.35.0 standard library. Each declaration below is in the FixedTheta namespace.

| Declaration | Inputs and conclusion |
| --- | --- |
| nonscalar | For q ≥ 17 and absolute second coefficient ≥ 1 the completed norm expression exceeds 12. |
| projections | Given positive projection degrees, the two degree identities and the consequences of a vanishing component square, both projection degrees equal one. |
| eisenstein | Given q ≥ 17 prime to three and the two discriminant-index identities with positive second index, the absolute order discriminant is three. |
| rotate | For every integer solution of the doubled norm-three equation there are doubled unit coordinates giving trace −3. |

The [gate result](lean-check.txt) lists the standard foundations used. The geometric inputs to these implications, Waterhouse's existence theorem, the endomorphism and polarization classifications, and descent are written proofs. The formalization has no model of the abelian varieties or of their elliptic subvarieties. The prime certificate is checked in Rust. The argument above explains why the integer checks suffice.

[The native checker](check.rs) uses a cubic extension and the group law at 17, a character sum at 31 and integer arithmetic for the 256-bit certificate. Its tests reject a graph with the wrong signs, a missing conjugation and invalid prime certificates. Results replace exploratory Python checks from the local notes. No timings enter the comparison.

From the repository root, with Rust 1.100.1, the pinned Lean toolchain and the lab wrapper, run

~~~sh
set -eu
d=docs/genus2-theta-fixed
w=$(mktemp -d)
cargo fmt --manifest-path "$d/Cargo.toml" -- --check
for mode in debug release; do
    flag=
    if [ "$mode" = release ]; then flag=--release; fi
    exp build -- cargo test --locked --manifest-path "$d/Cargo.toml" --target-dir "$w/build" -j 2 $flag
    exp build -- cargo build --locked --manifest-path "$d/Cargo.toml" --target-dir "$w/build" -j 2 $flag
    exp compute -- "$w/build/$mode/fixed-theta-check" > "$w/$mode.txt"
    diff -u "$d/counts.txt" "$w/$mode.txt"
done
exp build -- bash tools/lean/proof-gate.sh --out "$w/lean" "$d/Fixed.lean"
~~~

On 16 December 2026 the lab ecdb query found genus-two orders 285, 324 and 324 at 17 and 1295 at 31. There were no elliptic catalogue rows at 289 or 961. These are direct constructions with offline replay. Catalogue coverage is immaterial to the proofs.

~~~sql
SELECT genus, q, group_order FROM v_curve_summary
WHERE (genus=2 AND q IN (17,31)) OR (genus=1 AND q IN (289,961))
ORDER BY q, group_order;
~~~

[Editable diagram](counts.svg) · [Typst source](report.typ). From this directory with uv installed, rebuild the illustrated PDF with

~~~sh
uv run --no-project --with typst==0.15.2 python -c "import typst; typst.compile('report.typ', output='report.pdf', timestamp=1797408000)"
~~~
