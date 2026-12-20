# A narrow strip inside an endpoint cluster

Write $x_i=2\cos(2\pi t_i)$ for the normalized roots of the real cubic, with circle variables $t_i$. Set
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}.
$$
By the [Weyl formula](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md), $W$ is the product of the nine absolute chords for the positive roots $2e_i$ and $e_i\pm e_j$ for $i<j$ in the pair terms. Haar density in torus coordinates is $W^2/48$. We propose the following majorant for a subset of the small-mass range. [pcc:unverified]

Use the fixed parameters
$$
 \alpha=.18530+.133u,\quad \gamma=.2214,\quad w=.0036,\quad
 s=.10865,\quad j=.077.
$$
In the band $p^{-\gamma}<W\le p^{-\alpha}$ consider triples with all three $x_i$ within $2p^{-w}$ of the same endpoint. Put
$$
 \sigma=p^{-w/2},\qquad a=p^{-s},\qquad b=p^{-j}.
$$
The cosine identity puts these triples in the union of two max-distance cubes of radius $C_0\sigma$ at the common centers zero and $1/2$ in the torus. We split each cube at root distance $a$. All constants below can be fixed independently of $g$.

## Strips

For $d=a$ or $\sigma$ let $N_d=\lfloor c/d\rfloor$ and
$$
 F_d(t)=\left|N_d^{-1}\sum_{m=0}^{N_d-1}\exp(2\pi\mathrm i m t)\right|^{24}.
$$
With $c>0$ sufficiently small these polynomials are bounded below by a fixed positive constant for $\|t\|\le(1+C_0)d$, by bounding each phase. They are at most $O(\min(1,(d/\|t\|)^{24}))$. For each positive root $\nu$ and center $v=0,1/2$ take
$$
 F_a(\nu\cdot t)\prod_i F_\sigma(t_i-v).
$$
Sum and multiply by a fixed large constant. This gives a bounded nonnegative majorant of all cluster points with some $\|\nu\cdot t\|\le a$. The root sum and the two centers ensure Weyl and common-sign invariance.

To integrate one summand use a cube of radius $\sigma$ and successive outer annuli with radius $h=2^k\sigma$ until covering the torus. On each piece eight chords are $O(h)$ since every root is integral at the center. The central factors cost $O((\sigma/h)^{24})$ on the annuli, also valid up to constants on the initial cube. Fix two coordinates and integrate along a coordinate with nonzero coefficient of $\nu$. The root distance has uniform circle law on the full slice even at coefficient two. Thus the integral along this slice of the squared remaining chord times $F_a$ is $O(a^3)$, using its tail bound. The two other coordinates cost $O(h^2)$. This bounds the mean by
$$
 \ll\sum_h(\sigma/h)^{24} h^{18}a^3\ll a^3\sigma^{18}=p^{-\eta_s},
 \qquad \eta_s=3s+9w=.35835 .
$$
A twelfth power at the cluster scale would not sum with this annular estimate.

## Absolute dimension cost on the strips

Put $A=a^{-1}$ and $M=\sigma^{-1}$ with $A\ge M$. By the [alternant support argument](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md), a possible dominant shifted index lies in the Fourier support after multiplication by the Weyl denominator. It therefore has the form
$$
 \rho'+k\nu+e,\qquad |k|\ll A,\qquad \|e\|_\infty\ll M
$$
with $\rho'$ in the signed-permutation orbit of $(3,2,1)$. There are $O(AM^2)$ distinct indices for each fixed root and shift. Indeed choose an axis $i$ with $\nu_i\ne0$. For $v'=k\nu+e$ there are $O(A)$ choices for $v'_i$ and $O(M)$ choices for each of the two integers $\nu_i v'_l-\nu_l v'_i$, $l\ne i$. These three numbers determine $v'$.

In the dimension formula at least two positive roots are perpendicular to $\nu$ (four for a long root). Their factors are $O(M)$ and the other seven are $O(A)$. Thus the sum of squared dimensions is $O(A^{15} M^6)$. The polynomial has bounded supremum, so character orthogonality bounds its coefficient Euclidean norm by $O(p^{-\eta_s/2})$. Cauchy gives absolute dimension cost
$$
 O(p^{\xi_s}),\qquad \xi_s=(15s+3w-\eta_s)/2=6s-3w=.6411 .
$$
This uses the count of distinct indices after adding the central frequencies. Multiplying the two individual support sizes would lose an extra transverse factor.

## Smoothed core

Take $S$ inside the enlarged endpoint cubes with $W\le p^{-\alpha}$ and every root distance at least $a$. For $0<h\le\sigma$ let $S_h$ be the closed max-distance neighborhood. We claim
$$
 \mu(S_h)\ll p^{-2\alpha}+p^{-2\alpha}a^{-2}h^3\sigma^2+h^5\sigma^{16}.
$$
For each point choose a witness within $h$. A root distance changes by at most $2h$. Call a root close when its distance at the point is at most $4h$.

* Without close roots every chord is bounded by a constant times its witness chord. The first term follows even with flat volume one.
* With a single close root the other comparisons still hold. The remaining chord is $O(h)$ and its witness chord is at least $4a$, so $W\ll p^{-\alpha}h/a$. The flat volume of the union of close strips in these cubes is $O(h\sigma^2)$ by the same slice argument.
* With two or more close roots use $W\ll h^2\sigma^7$ and the same union bound for flat volume. No independence of the close roots is needed.

Smooth as in [#8012](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/CLUSTERS.md) using independent coordinates of $Z$ with density proportional to the twelfth power of the absolute Dirichlet sum of length $\lceil1/b\rceil$. The normalizer is comparable to $b^{-11}$ by integrating on a short interval around zero and applying the geometric sum bound. Thus $\Pr(\|Z\|_\infty>h)\ll(b/h)^{11}$ for $h\ge b$. For large fixed $C_1$ take $2\Pr(t-Z\in S_{C_1 b})$. This bounded nonnegative polynomial dominates $S$ and retains both symmetries. Its mean is bounded by twice the expected measure of $S_{C_1 b+\|Z\|_\infty}$ by set containment. Up to radius $\sigma$ use the third and fifth moments $O(b^3)$ and $O(b^5)$, and beyond use total measure one and the tail. The four savings in the mean are
$$
 2\alpha,\qquad 2\alpha-2s+3j+w,\qquad 5j+8w,\qquad 11(j-w/2).
$$
They all exceed $\eta_c=.36$. The coordinate bandwidth $O(b^{-1})$ allows $O(b^{-3})$ shifted indices of dimension $O(b^{-9})$. The same orthogonality argument gives absolute dimension cost $O(p^{\xi_c})$ for $\xi_c=(21j-\eta_c)/2=.6285$.

## Two independent scales

For either polynomial with exponents $\eta,\xi$, choose $y=(1-\eta-\xi)/7$ and $Y=p^y$. This gives $y=11/140000$ on strips and $y=23/14000$ on the core. Both exceed $1/70000$. We apply the [cellular estimates](COUNT.md) separately before adding the two upper bounds. The curve costs up to $\mathcal E$ are
$$
 p^{5-\eta-(1-u)y},\qquad p^{4+\xi+(6+u)y},\qquad p^{7/2+\xi+10y}.
$$
Divide only by the mass at $p^{-\gamma}$ in the specified band. The savings from two are
$$
 \eta+(1-u)y-\gamma=1-\xi-(6+u)y-\gamma,\qquad
 3/2-\xi-10y-\gamma .
$$
The [interval check](ledger.rs) gives both savings strictly above $B$. The union includes any overlap of the strip and core majorants. ∎
