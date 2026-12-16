# Two small chords or an isolated short root

Take the [stated range](README.md) and let $x_i=2\cos(2\pi t_i)$ be the normalized roots of the real cubic. Put
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2},\qquad
 d_\nu=\|\nu\cdot t\|_{\mathbf R/\mathbf Z},
 \quad \nu\in\{2e_i,\ e_i\pm e_j\ (i<j)\}.
$$
The nine positive roots give nine absolute chords $2|\sin(\pi\nu\cdot t)|$ between $4d_\nu$ and $2\pi d_\nu$. Their product is $W$, and Weyl density is $W^2/48$. Use the [character coefficient convention](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md). For a bounded nonnegative invariant majorant write $\eta,\xi$ for exponents giving Haar mean $O(p^{-\eta})$ and absolute dimension sum $\sum_\lambda |c_\lambda|\dim(\lambda)=O(p^\xi)$. Here and below all majorants are also invariant under simultaneous translation by $1/2$, the common change of sign. [pcc:unverified]

Our depth parameters are
$$
 \alpha=.18530+.133u,\qquad \theta=.1961+.100u,\qquad
 \gamma=.2298,\qquad w=.0046 .
$$
Call a triple clustered if the three $x_i$ are within $2p^{-w}$ of the same endpoint of $[-2,2]$. We use two covers, each a sum of separately estimated majorants. Overlap is allowed.

| Set in the cover | $\eta$ | $\xi$ | Divide at depth |
|---|---:|---:|---:|
| Two different roots | .34155 | .6581 | $\theta$ |
| One long root | .396 | .528 | $\theta$ |
| Global core | .360 | .6285 | $\theta$ |
| Strip inside a cluster | .3654 | .6342 | $\gamma$ |
| Cluster core | .366 | .6255 | $\gamma$ |

## First cover

Use $s=.10885$, $b=.005$, $a=.132$. On $p^{-\theta}<W\le p^{-\alpha}$ take the following three sets.

1. Some $d_\nu\le p^{-s}$ and a different $d_\mu\le p^{-b}$.
2. Some $d_{2e_i}\le p^{-a}$.
3. Every $d_\nu\ge p^{-s}$, with $W\le p^{-\alpha}$.

Anything missed has a single root with $d_\nu\le p^{-s}$, every other distance exceeding $p^{-b}$. This root must be short. Indeed the product inequality implies $d_\nu\ll p^{-\alpha+8b}$ and $\alpha-8b>a$. In particular all endpoint distances in $x$ are $\gg p^{-2b}$ by $4-x_i^2\gg p^{-2b}$. At least two of the three pair gaps are $\gg p^{-2b}$ because each is the product of the two corresponding chords. This gives the span bound used in [the mesh](MESH.md). No lower bound on the remaining pair gap is needed.

For a scale $h$ take
$$
 F_h(v)=\left|N^{-1}\sum_{j=0}^{N-1}\exp(2\pi\mathrm i jv)\right|^{24},
 \qquad N=\lfloor c/h\rfloor .
$$
Choose $c>0$ small in terms of the fixed window constants. Then $F_h\gg1$ throughout each required window of size $O(h)$ by bounding the phases, and $F_h\ll\min(1,(h/\|v\|)^{24})$ by the geometric sum. Its integral against one squared chord is $O(h^3)$.

For set 1 sum $F_{p^{-s}}(\nu\cdot t) F_{p^{-b}}(\mu\cdot t)$ over all ordered distinct positive roots and multiply by a fixed constant. This gives the required symmetries by evenness and the root sums of even parity. Any such pair has rank two. Flat Haar measure pushes to flat measure on the two-torus since every nonconstant character pulls back to a nonconstant character. This needs no unimodularity. Retaining the two corresponding squared chords, bounding the others by constants, gives $\eta=3s+3b$.

Let $A=p^s$ and $D=p^b$. After multiplication by the Weyl denominator, every possible shifted dominant index is of the form
$$
 \rho'+k\nu+h\mu,\qquad |k|\ll A,\quad |h|\ll D,
$$
where $\rho'$ runs over signed permutations of $(3,2,1)$. Thus there are $O(AD)$ indices. At least two positive roots are perpendicular to $\nu$, so two dimension factors are $O(D)$ and the other seven are $O(A)$. Summing squared dimensions costs $O(A^{15}D^5)$. Boundedness and character orthogonality bound the coefficient Euclidean norm by $O(p^{-\eta/2})$. Cauchy now gives $\xi=(15s+5b-\eta)/2=6s+b$. The argument uses the support of the sum and does not require a character expansion of a nonsymmetric summand.

For set 2 use the sum of $F_{p^{-a}}(2t_i)$ with a constant multiplier. The pushforward on one circle is uniform and four dimension factors are bounded on each shifted line because four roots are perpendicular to $2e_i$. Thus $\eta=3a$ and $\xi=(11a-3a)/2=4a$.

## Cluster cover

Cover every clustered triple with $p^{-\gamma}<W\le p^{-\alpha}$. Write $\sigma=p^{-w/2}$, $s_c=.108$. The angles lie in one of two cubes of radius $C_0\sigma$ centered at the common zero or common half. Use the [localized strips](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/STRIPS.md) for any $d_\nu\le p^{-s_c}$. Each term uses $F_{p^{-s_c}}(\nu\cdot t)$ times three factors $F_\sigma(t_i-v)$ at common $v=0$ or $1/2$. On dyadic cubes of radius $h\ge\sigma$ the eight other chords cost $O(h^{16})$ after squaring. Integrate on a slice where the selected root varies, costing $O(p^{-3s_c})$. The two remaining coordinates cost $O(h^2)$ and the outer annuli gain $O((\sigma/h)^{24})$. Summation gives $\eta=3s_c+9w$.

The indices lie within $O(\sigma^{-1})$ of the shifted lines. There are $O(p^{s_c}\sigma^{-2})$ indices by fixing one coordinate along a nonzero root component and two transverse integer differences as in the linked proof. Two dimension factors are $O(\sigma^{-1})$. Hence $\xi=(15s_c+3w-\eta)/2=6s_c-3w$.

## Both cores

For the global core put $(s_0,w_0)=(s,0)$ and for the remaining cluster core take $(s_c,w)$. In the latter include the cube restriction. Let $S$ have $W\le p^{-\alpha}$ and all $d_\nu\ge p^{-s_0}$ in the relevant region. With $\sigma_0=p^{-w_0/2}$, for max-distance neighborhoods of radius $0<h\le\sigma_0$ we have
$$
 \mu(S_h)\ll p^{-2\alpha}
 +p^{-2\alpha+2s_0}h^3\sigma_0^2+h^5\sigma_0^{16}.
$$
Indeed each distance changes by at most $2h$ from a witness in $S$. Distances exceeding $4h$ at the new point have chords comparable to their witness chords, giving the first bound if there are no closer roots. With one close root the product is $O(p^{-\alpha+s_0}h)$. With at least two it is $O(h^2\sigma_0^7)$ by the cube bound, valid also with $\sigma_0=1$. The union of close strips has flat volume $O(h\sigma_0^2)$ by slicing, giving the other two terms.

At $j=.077$ smooth the enlarged indicator by the [product kernel](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/STRIPS.md) with independent coordinates of density proportional to the absolute Dirichlet sum of length $\lceil p^j\rceil$ to power twelve. At radius $h\ge p^{-j}$ the max-distance tail is $O((p^{-j}/h)^{11})$ by the geometric sum and integration near zero. Enlarge by $C p^{-j}$ and double the convolution so it dominates on $S$. Its mean is bounded by twice the expected neighborhood measure with that radius plus the kernel displacement. Use the third and fifth moments and the full measure beyond $\sigma_0$. The savings are at least the minimum of
$$
 2\alpha,\quad 2\alpha-2s_0+3j+w_0,\quad 5j+8w_0,\quad 11(j-w_0/2).
$$
This exceeds the respective tabulated $\eta$. Bandwidth $O(p^j)$ gives $\xi=(21j-\eta)/2$ by counting three indices and nine dimension factors. Each row of the table uses its own sampling size in [the count](COUNT.md). ∎
