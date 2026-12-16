# Localizing the central majorant

Let $x_i=2\cos(2\pi t_i)$ with $t_i$ on the circle, for the three normalized roots of the real cubic in the [test](README.md). Write
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2},\qquad
 \alpha=.18530+.133u,\quad \gamma=.213,\quad w=.0145.
$$
In the range $p^{-\gamma}<W\le p^{-\alpha}$ we separate triples within $2p^{-w}$ of the **same** endpoint. A single translated kernel covering that whole cluster would ignore the additional restriction on $W$. We use this restriction in the angular mean. [pcc:unverified]

## A neighborhood of the restricted set

Take $b_0=p^{-w/2}$, $j=.0775$, $n=\lceil p^j\rceil$. On the torus the cluster lies within a fixed multiple of $b_0$ in max distance from one of the centers $(v,v,v)$ for $v=0,1/2$, by the cosine formula. Let $S$ be the union of both enlarged cubes intersected with $\{W\le p^{-\alpha}\}$. Use $S_h$ for its closed max-distance $h$ neighborhood.

For $0<h\le b_0$ we claim that its Haar measure satisfies
$$
 \mu(S_h)\ll p^{-2\alpha}+h^3 b_0^{18}.
$$
By [the Weyl density formula](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md) the torus density is a fixed constant times $W^2$, and $W$ is the product of the nine absolute chords for the positive $C_3$ roots $2e_i,e_i\pm e_j$ with $i<j$ for the pairs. All nine chords are $O(b_0)$ in the enlarged cubes. For a point in $S_h$ choose a witness in $S$ within $h$. Every root distance to the integers changes by at most $2h$.

* If all root distances at the point exceed $4h$, each is at most twice its value at the witness. Comparing chords to distances gives $W\ll p^{-\alpha}$. Bounding flat volume by one suffices here.
* Otherwise one chord is $O(h)$ and the other eight are $O(b_0)$. In the enlarged cubes each of the nine possible strips has flat volume $O(h b_0^2)$ by fixing two coordinates and using the remaining nonzero coefficient of the root. Multiplication by $O(h^2 b_0^{16})$ gives the second term.

The bound includes intersections of walls and works at either center since the common half-shift changes every root by an integer.

## Smoothing and character cost

Use independent coordinates of a random $Z$ with circle probability density proportional to
$$
 \left|\sum_{m=0}^{n-1}\exp(2\pi\mathrm i m t)\right|^{12}.
$$
The normalizing integral is comparable to $n^{11}$ by restricting to a small interval of length comparable to $1/n$ and using the geometric sum bound $\min(n,1/(2\|t\|))$ elsewhere. Thus $\Pr(\|Z\|_\infty>h)\ll(nh)^{-11}$ for $h\ge1/n$.

Fix a sufficiently large constant $A$ so $\Pr(\|Z\|_\infty\le A/n)\ge1/2$. Use the polynomial
$$
 P_n(t)=2\Pr(t-Z\in S_{A/n}).
$$
It is bounded by two and dominates one on $S$. It is Weyl invariant and central-even since the kernel is even and identical in the three coordinates and $S$ has both symmetries. Convolution has bandwidth at most $6(n-1)$ per coordinate.

The Haar mean is bounded by twice the expectation of $\mu(S_{A/n+\|Z\|_\infty})$ by set inclusion, without assuming Haar density is invariant under arbitrary torus translations. For $\|Z\|_\infty\le b_0/2$ the neighborhood bound applies eventually and the third moment of the radius is $O(n^{-3})$ by the tail estimate. The complement costs $O((nb_0)^{-11})$. As $11(j-w/2)>.363$ and $2\alpha>.363$, this gives
$$
 \int P_n\,d\mu \ll p^{-2\alpha}+n^{-3}b_0^{18}+(nb_0)^{-11}
 \ll p^{-\eta},\qquad \eta=3j+9w=.363.
$$
The coefficient Euclidean norm is $O(p^{-\eta/2})$ by boundedness and orthogonality. Multiplying by the Weyl denominator leaves $O(n^3)$ possible dominant shifted indices, each $O(n)$ in size. The nine dimension factors give a squared dimension sum $O(n^{21})$. Cauchy gives absolute dimension cost
$$
 O(p^\xi),\qquad \xi=(21j-\eta)/2=.63225.
$$

Use [the cellular estimates](COUNT.md) with $y=(1-\eta-\xi)/7=19/28000$. This is above $1/70000$. The three curve costs are bounded up to $\mathcal E$ by
$$
 p^{5-\eta-(1-u)y},\qquad p^{4+\xi+(6+u)y},\qquad p^{7/2+\xi+10y}.
$$
Divide by the class mass at $p^{-\gamma}$ only on this band. The savings are $\eta+(1-u)y-\gamma=1-\xi-(6+u)y-\gamma$ and $3/2-\xi-10y-\gamma$.

## Other shapes and the deeper cut

Keep the [Fourier layer proof](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/LAYERS.md) and [two-center mesh](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md) with the following checks. At depth $t=\alpha$ or $\gamma$ put $\rho=p^{-2t}$. The short gap, span, left and right endpoint distances after flooring and dyadic rounding are $j_0,s,l,r$. Set
$$
 A_0=\max(l,j_0),\quad B_1=\max(r,s),\quad C_1=\max(l,s),\quad M=\min(A_0,B_1),
 \quad d=\min(l,j_0),\quad e=\min(r,s),\quad x=\sqrt{d j_0 s e}.
$$
Use $Q=cpx$, $R=Q^{3/(3-u)}$. The proof of the layer estimate requires $R/2$ to $R$ inside the range of the slot construction up to constants and the width conditions there. Its earlier $p^{.15}$ floor for $Q$ can be relaxed to $p^{.14}$ since the divisor bounds need only polynomial height, and $\log R\asymp H$ uniformly. Indeed $Q\ge cp\rho^2\gg p^{.148}$.

The trace width is at least $\sqrt p\,\rho\ge p^{.074}$. For $r\ge j_0$ use normalized widths $(e,j_0s,dj_0s)$. Here $de\le j_0s$ and $p\,dj_0s/e\ge p\rho^2$. For $r<j_0$ order $dj_0s,rs^2$ as $D_1\le D_2$. With the integral divided-difference shear of size comparable to $s\sqrt p$ the widths are $(j_0,D_2/s,D_1)$. Here $D_1D_2=s^2x^2$, $D_2\le j_0s^2$ and $ps^2D_1/D_2\ge pD_1/j_0\ge p\rho^2$. These give the two remaining actual widths at least $Q$ with the same determinant bounds in both branches. Rounding is admissible since $p^{-1/2}=o(\rho)$.

For $K=M s x$, the mesh gives $x^2\le K\ll p^{-8t/9}$. Thus $Q\ll p^{1-4t/9}$ and $R\le p$ eventually since $(1-4(.18530)/9)3/(3-u)<1$ uniformly. Also $R/Q\le p^{u/(3-u)}<p^{.074}$, verifying the horizontal condition $R\le L_1 L_2$ with $L_i$ the actual widths.

Each dyadic tuple costs $\mathcal E p^2 K Q^\delta$ with $\delta=2u/(3-u)$. At $\gamma$ keep all shapes. At $\alpha$ outside the two endpoint clusters we must have $\min(B_1,C_1)\ge p^{-w}$, since otherwise the span and one endpoint distance are both smaller. The [shape cancellation](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md) gives $K\ll p^{-\alpha+w/2}$. Since $Q^\delta\ll p^\delta K^{\delta/2}$ the two savings are
$$
 S(8\gamma/9),\quad S(\alpha-w/2),\qquad S(d_0)=d_0(1+\delta/2)-\delta .
$$
Together with the localized costs these cover every small-mass miss. All strict comparisons appear in [the ledger](ledger.rs).

## Simpler route at 14

For $14\le g\le15$ one can instead use $w=.0236$, $\gamma=.207$ and the [original central polynomial](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md) with $\eta=21w/2$, $\xi=0$, $y=(1-\eta)/7$. Both box savings and both cluster savings still exceed the target. At 13 the fixed noncluster estimate with this width falls short. Keeping just the original kernel and shrinking to $w=.0145$ also falls short at 13, which motivates localizing in $W$ as well. ∎
