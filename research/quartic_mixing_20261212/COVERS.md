# Smoothed and packed counts on the original charts

Take $\Gamma=\mathrm{Sp}_4(\mathbf Z)$, $x=gK$ and the fixed truncated charts of [#7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/PACKING.md). Write $l=\log Y$ for sieve scale $Y$ (distinct from the disk coordinate in [MIXING.md](MIXING.md)). Both simple logs are cut at $O(l)$, and $T\asymp l$. Use $\ll_*$ to allow a fixed power of $l$ with effective constants. Counts below integrate on these charts with invariant measure and include all $\gamma$ in the specified group satisfying $F(x,\gamma x)\le 2T$. [pcc:unverified]

## Uniformity at the cusp

For any subgroup $H\subseteq\Gamma$ of finite index $d$ the integrated count is
$$
 I(H)\ll_* e^{2T}/d + e^{7T/4}. \tag{1}
$$
Choose Haar measure with compact factor of mass one, using **unnormalized** measure on $H\backslash G$. Take a bounded nonnegative bi-$K$ bump $\psi$ of integral one supported on Riemannian displacement at most one. Periodize $\psi(g^{-1}z)$ over the left action of $H$ to give $f$ on the quotient. Its integral is one. Unfolding its squared norm gives
$$
 \|f\|^2\le\|\psi\|_\infty \#\{\gamma\in\Gamma:\ d_{\rm Riem}(x,\gamma x)\le2\}.
$$
By [the root-width packing bound](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/RETURNS.md) this is $O(e^{4s'+2t'})$ for the **chart** coordinates $s',t'$. Its chart integral is $O((1+l)^2)$ because the density cancels that factor. Integral translates do not affect the full-group count.

Integrate $\langle\pi(a)f,f\rangle$ for right translations over $F(a)\le2T+6$. On unfolding and putting $z=gu$, $v=g^{-1}\gamma gua$ the integral becomes
$$
 \sum_{\gamma\in H}\int\!\!\int \psi(u)\psi(v)
 \mathbf1_{\{F(u^{-1}g^{-1}\gamma^{-1}gv)\le2T+6\}}\,du\,dv .
$$
Each counted $\gamma$ contributes one by the triangle inequality and $F\le3d_{\rm Riem}$. The constant projection contributes the enlarged volume divided by $d\operatorname{vol}(\Gamma\backslash G)$ since the only $G$-invariants are constants. The orthogonal term has absolute value $\ll_* e^{7T/4}\|f\|^2$ by [MIXING.md](MIXING.md), as $f$ is right $K$-invariant. Integration on the original charts proves (1). The fixed covolume can be bounded below by any sufficiently small injective neighborhood in $G$.

## Two uses of (1)

Reduction onto $\mathrm{Sp}_4(\mathbf F_q)$ is surjective, jointly for squarefree levels by Chinese remaindering the parameters of symplectic transvections $z\mapsto z+a\langle z,w\rangle w$. For completeness, over a field one such move sends a nonzero vector to another with nonzero pairing by choosing their difference as $w$. Otherwise pass through a vector outside both orthogonal hyperplanes. After aligning a first vector $e$, one can align the partner in $\langle e,z\rangle=1$ by the same moves, all differences lying in $e^\perp$. An intermediate partner avoiding both zero pairings exists over odd fields since these are proper affine hyperplanes. Continue on the orthogonal complement. Only odd primes are needed. Counting frames gives order $q^4(q^4-1)(q^2-1)$.

* For squarefree odd $c$, the principal index is $\gg c^{10}$ by the convergent Euler factors. Hence $I(\Gamma(c))\ll_* e^{2T}c^{-10}+e^{7T/4}$, with no positive level factor on the error.
* Pick an auxiliary prime $Y^{1/10}<Q<2Y^{1/10}$ by Bertrand. This counting device is outside the sieve band and is never a certification test. For each nonzero vector mod $Q$ apply (1) to its stabilizer of index $Q^4-1$. A rational rank-at-most-two matrix $\gamma-I$ fixes at least $Q^2-1$ nonzero vectors, since reduction cannot increase rank. Sum and divide by $Q^2-1$. The resulting integrated upper bound is
$$
 \ll_* e^{2T}Q^{-2}+e^{7T/4}Q^2. \tag{2}
$$
This pays for the error on every vector. No independence among the stabilizers is assumed.

## Large principal levels

For nonunipotents alone there is also
$$
 I_{\rm nonuni}(\Gamma(c))\ll_* e^{2T}c^{-122/55}. \tag{3}
$$
Use [#7978's net](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md) with **$F$-radius** $r=(12/5)\log c$ for the small balls. For large $c$ with any such return, $c\ll e^{T/(2m)}$ with $m=2.1$, by the trace and determinant divisibilities of [#7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/PACKING.md). Thus $r<2T$ for large $T$. Radial retraction by $r-1$ followed by a unit net costs $\ll_*e^{2T-r}$ centers. Inside each enlarged ball, compare to one representative. Differences belong to $\Gamma(c)$ and move the original point by $F$ at most $2r$. Their Riemannian displacement is at most $2R$ with $R=r/m=(8/7)\log c$. As $R<2\log c$ and $\sqrt2R<4\log c$, the same divisibilities force unipotence for large $c$.

Use the [separate unfolded estimates](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/UNIPOTENT.md) at the original point. At rank one a conjugate is identity plus a rank-one map. Its Gram matrix differs from identity by rank at most two, so at least two singular values are one and the second disk coordinate vanishes. The inequality $F\ge2.2X$ thus allows $R_1=r/2.2=(12/11)\log c$ for this term. The three bounds are
$$
 c^{-2}e^{2R_1}=c^{2/11},\qquad
 c^{-3}e^{(2+1/\sqrt2)R}\le c^{2/11},\qquad
 c^{-4}e^{(\sqrt5+1/10)R}\le 1
$$
up to fixed log powers. Including identity and multiplying by the net size gives (3) since $12/5-2/11=122/55$. Bounded $c$ follows from (1). All estimates compare differences at the initial chart point, without moving the truncation to the net centers. ∎
