# One rational point on a reducible theta divisor

16 December 2026 · T-886 · [Illustrated report](report.pdf) · [Exact counts](counts.txt)

![Exchanged and split axes over the field of 17 elements](axes.svg)

**For every finite field** $k=\mathbb F_q$ there is a principally polarized abelian surface with a symmetric effective theta divisor defined over $k$ whose only rational point is the identity. Its two geometric components are elliptic curves exchanged by Frobenius. The identity is their transverse intersection.

Even an **ordinary surface simple over the base field** can have this property. The [simplicity test](#when-the-surface-is-simple) below distinguishes this from geometric simplicity.

For $q>16$, this exchange of components is also **necessary** for a rational theta divisor on a principally polarized abelian surface to have just one rational point. Here “rational” means defined over the base field. The argument concerns the chosen principal polarization. An isogeny class alone does not specify it.

## Construct the divisor over the base field

Let $K=\mathbb F_{q^2}$ and write $\sigma$ for its nonidentity automorphism over $k$. Choose an elliptic curve $E/K$ with origin $O$. One may even base change a curve over $k$, for instance $y^2=x^3-x$ in odd characteristic and $y^2+y=x^3$ in characteristic two. Both models are smooth in the indicated characteristics.

Take the Weil restriction $A=\operatorname{Res}_{K/k} E$. Thus $A(k)=E(K)$, and over $K$ there is an identification $A_K=E\times E^\sigma$ coming from the two embeddings of $K$. The descent action conjugates coordinates and interchanges the factors. For background see [Howe, Maisner, Nart and Ritzenthaler, p. 3](https://arxiv.org/pdf/math/0602650#page=3) and the surface classification in [Howe, Nart and Ritzenthaler, Theorem 1.3](https://arxiv.org/pdf/math/0607515#page=3).

On this product form the sum of effective Cartier divisors
$$
D_K=(\{O\}\times E^\sigma)+(E\times\{O^\sigma\}).
$$

The descent action exchanges the two ideals and preserves their **product** as a subsheaf of the structure sheaf. The induced maps satisfy the cocycle condition because they are restrictions of the descent maps on that sheaf. [Galois descent for quasi-coherent sheaves](https://stacks.math.columbia.edu/tag/0CDR) therefore descends the ideal **and its inclusion**. It is an invertible ideal cutting out an effective Cartier divisor $D$ over $k$, since this can be checked after faithfully flat base change. Inversion preserves it. This supplies a specific divisor over $k$, going beyond invariance of a polarization class.

Over $K$ its line bundle is
$$
\mathcal O(D_K)=
 \operatorname{pr}_1^*\mathcal O_E(O)\otimes
 \operatorname{pr}_2^*\mathcal O_{E^\sigma}(O^\sigma).
$$
This external product is ample and induces the product of the two degree-one polarizations, an isomorphism. These properties descend, so $D$ represents a principal polarization. The product of the two origin sections cuts out the displayed sum. For the product formula and the unique effective representative of a fixed principal line bundle see [Debarre, p. 8, including Definition 14](https://perso.imj-prg.fr/olivier-debarre/wp-content/uploads/debarre-pub/AV.pdf#page=8). The polarization determines a theta divisor up to translation. A line bundle representing that polarization determines its divisor uniquely.

## Count rational points and compare with the split case

A rational point of $A$ has product coordinates $(P,\sigma P)$ with $P\in E(K)$. It lies on $D$ exactly when at least one coordinate is the origin. Either condition forces both. Equivalently, a fixed point on a component lies on its conjugate. The components meet only at $(O,O^\sigma)$.

The same reasoning works over **every odd degree extension**. Over even degrees the components separate. With $k_m=\mathbb F_{q^m}$,
$$
\#D(k_m)=
\begin{cases}
1 & m\text{ odd},\\
2\#E(k_m)-1 & m\text{ even}.
\end{cases}
$$
In the even case the two conjugate curves have equal point counts, and their common origin is counted once. In contrast, on a split product $E_1\times E_2$ over $k$ with its product polarization the union of the two axes has $\#E_1(k)+\#E_2(k)-1$ rational points. Any rational translate gives the same count.

The exchanged divisor is irreducible over $k$ because Frobenius acts transitively on its two geometric components. It is geometrically reducible and singular, with two elliptic components meeting in one node. The normalization sequence gives $\chi(\mathcal O_D)=0+0-1=-1$, hence arithmetic genus $1-\chi=2$. In the completed local ring over $K$ its equation is $uv=0$. For a curve defined over $k$ take the same local parameter on each factor. Writing $u=a+\omega b$ and $v=a+\sigma(\omega)b$ with $\omega\in K\setminus k$ gives the norm equation $N_{K/k}(a+\omega b)=0$. Its only solution in $k^2$ is $(0,0)$. This local description complements the global point count.

## Why the criterion is sharp for surfaces

[Weil's classification](https://arxiv.org/pdf/math/0607515#page=3) distinguishes three cases up to polarized isomorphism over $k$.

| Polarized surface | Rational theta locus for $q>16$ |
| --- | --- |
| Jacobian of a smooth genus-two curve | Its geometric theta divisor is a translate of the [Abel image](https://www.jmilne.org/math/xnotes/JVs.pdf#page=7), hence smooth of genus two. The [Hasse–Weil lower bound](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220) is $q+1-4\sqrt q>1$. |
| Split product with product polarization | Each elliptic curve has at least $q+1-2\sqrt q$ points, so the two axes have more than one point in their union. |
| Quadratic Weil restriction with the descended product polarization | Frobenius exchanges the two components. The unique node is the sole rational point. |

For the two product cases the table covers every $k$-defined representative of the given polarization. Geometrically it is a translate of the displayed axes. Their intersection is their unique singular point, so the translating point is the node and must be rational by Galois invariance. The [earlier odd-prime census](../genus2-theta-singletons/README.md) concerns smooth curves and remains unchanged. Counting points of a geometric component with a bound over $k$ requires that component to be defined over $k$.

## When the surface is simple

Let $E/K$ be elliptic, $A=\operatorname{Res}_{K/k} E$ and $t=q^2+1-\#E(K)$. Write $q=p^a$. Then

$$
A\text{ is nonsimple over }k
\quad\Longleftrightarrow\quad
2q+t=s^2\quad\text{for an elliptic trace }s\text{ over }k.
$$

To test an integer $s$, require $|s|\le 2\sqrt q$ and at least one row of [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17).

| Possible $s$ | Condition |
| --- | --- |
| Ordinary | $p\nmid s$ |
| $\pm 2\sqrt q$ | $a$ even |
| $\pm\sqrt q$ | $a$ even and $p\not\equiv 1\pmod 3$ |
| $\pm p^{(a+1)/2}$ | $a$ odd and $p\in\{2,3\}$ |
| $0$ | $a$ odd or $p\not\equiv 1\pmod 4$ |

**Proof.** A proper positive-dimensional abelian subvariety of a surface is elliptic. Equivalently, there is some elliptic curve $B/k$ admitting a nonzero homomorphism to $A$, since the image is then elliptic. The [defining property of Weil restriction](https://stacks.math.columbia.edu/tag/05Y8) gives
$$
\operatorname{Hom}_k(B,A)=\operatorname{Hom}_K(B_K,E)
$$
for group homomorphisms, by functoriality of the group law. A nonzero map on the right is an isogeny. The isogeny class of an elliptic curve over a finite field is determined by its trace. If $B$ has trace $s$ and Frobenius roots $\alpha,\beta$, its trace over $K$ is $\alpha^2+\beta^2=s^2-2q$. This gives both implications. The criterion tests descent up to isogeny. The equation of $E$ need not descend.

For **ordinary** $E$ we have $p\nmid t$. Any integer square root of $2q+t$ is prime to $p$ and lies in the Hasse interval because $|t|\le 2q$. Thus $A$ is simple over $k$ exactly when $2q+t$ is **not a square**. Outside the ordinary case the trace condition matters. For example, when $q=25$, trace $t=-50$ occurs over $\mathbb F_{625}$ by Waterhouse, but trace zero is impossible over $\mathbb F_{25}$. Here $2q+t=0$ and $A$ is simple over $k$.

## Existence and the polarization

Both traces $t=\pm1$ occur over $K$ by the ordinary row. The positive integers $2q-1$ and $2q+1$ cannot both be squares, since squares differing by two are impossible modulo four. Choose a trace giving a nonsquare. This gives simplicity over $k$ for every $q$, including characteristic two.

Over $K$, $A_K=E\times E^\sigma$ for the nontrivial conjugation $\sigma$. Each factor is ordinary, hence the geometric $p$-rank of the surface is two. The [descended product polarization](#construct-the-divisor-over-the-base-field) has theta divisor given over $K$ by the sum of the axes. A $k$-point has coordinates $(P,\sigma P)$, so touching either axis forces both coordinates to be the origin. Neither axis is defined over $k$. This explains how simplicity over $k$ coexists with the two geometric elliptic components.

## Two checks over 17

Take $k=\mathbb F_{17}$ and $K=k[u]/(u^2-3)$. This base field is already beyond the smooth genus-two cutoff. Both rows use the **exchanged** action, including the nonsimple control.

| $E$ over $K$ | $\#E(K)$ | $\#E(\mathbb F_{17^4})$ | $t$ | $34+t$ | $A$ over $k$ | $\#D(k)$ | $\#D(K)$ |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| $y^2=x^3+x+5+u$ | 291 | 84,099 | $-1$ | 33 | simple | 1 | 581 |
| $y^2=x^3+2x+2$ | 323 | 83,011 | $-33$ | 1 | nonsimple | 1 | 645 |

Both traces are prime to 17. The control descends to the curve with 19 points over $k$ and trace $-1$. The two possible base traces for the isogeny test are $\pm1$. Its elliptic diagonal over $k$ witnesses nonsimplicity. Its theta divisor still has only the node over $k$.

As an arithmetic cross-check, Frobenius interchanges the two Tate-module summands for any prime different from $p$. Its square on the first summand is the $K$-Frobenius of $E$. Taking the determinant of the resulting off-diagonal block matrix gives $X^4-tX^2+q^2$. In the first row $X^4+X^2+289$ is irreducible over $\mathbb Q$. Indeed, there are no real roots, and monic integral quadratic factors would have either zero linear coefficients (impossible by the negative discriminant in $X^2$) or opposite linear coefficients and identical constants $\pm17$ (requiring a square of 33 or $-35$). In the second row the polynomial is $(X^2-X+17)(X^2+X+17)$.

## Evidence and scope

The control is ecdb 294, `icv1-fp5-tm1-a77cc6af`. A 16 December 2026
lookup in `v_curve_summary` for genus one with `q = 289 OR id = 294`
returned only the control. The first row is a separate construction.
The [standalone Rust check](check.rs) needs no catalogue access.

It checks smoothness and conjugation, enumerates the two conjugate point sets
over $K$ by direct substitution including infinity, then tests every pair
for exchange and membership in the axes. It independently recounts over
$K$ by square membership. On the control it also counts the base points
fixed by conjugation, so the split product has $19^2=361$ points and its
axes have $2\cdot19-1=37$.

For the quartic count it checks that $u$ is a nonsquare in $K$ and works in
$L=K[v]/(v^2-u)$. For each of the 83,521 abscissas it tests the norm
of the right-hand side for squareness in $K$. For nonzero $z$ this works
because $N_{L/K}(z)^{(|K|-1)/2}=z^{(|L|-1)/2}$. Zero contributes one root.
The direct count including infinity must equal $q^4+1-(t^2-2q^2)$.

### Proof map

[Descent.lean](Descent.lean) uses Lean 4.35.0 and the repository proof gate.

| Statement | Evidence |
| --- | --- |
| The exchanged axes have exactly one fixed point | `ThetaDescent.fixedAxes` for arbitrary pointed sets and origin-preserving maps |
| At least one trace choice avoids every square | `squareResidue` and `traceChoice` for integer traces |
| Geometric construction, necessity above 16 and simplicity | Written proofs above using the cited classification, descent, adjunction and Waterhouse's theorem |
| Counts over 17 and its extensions | [Rust replay](check.rs) and [transcript](counts.txt) |

The formalization is partial. The Lean file has no construction of the
polarized Weil restriction or finite-field isogeny classification. Connecting
the abstract fixed-point action to that surface and realizing the selected trace
are the parts needed for a formal existence theorem.

### Reproduce from the repository root

```sh
set -eu
d=docs/genus2-theta-descent
w=$(mktemp -d)
rustfmt --edition 2021 --check "$d/check.rs"
for opt in 0 3; do
    exp build -- rustc --edition 2021 -Dwarnings -C overflow-checks=yes \
        -C opt-level=$opt "$d/check.rs" -o "$w/check$opt"
    exp compute -- "$w/check$opt" > "$w/out$opt"
    diff -u "$d/counts.txt" "$w/out$opt"
done
exp build -- bash tools/lean/proof-gate.sh --out "$w/lean" "$d/Descent.lean"
```

Both builds with Rust 1.98.1 on the shared CPU host agreed. The proof
gate audited all three lemmas without trust exceptions. These are deterministic
checks of the examples and two proof steps. They give no performance estimate.
[pcc:unverified]

[Report source](report.typ) · [Editable diagram](axes.svg). From this directory
with the Typst 0.15.2 Python wheel installed, run

```sh
python3 -c "import typst; typst.compile('report.typ', output='report.pdf', timestamp=1797408000)"
```
