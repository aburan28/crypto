# Two uniform estimates for harmonic forms

Use $G=\mathrm{Sp}_4(\mathbf R)$, $K=U(2)$ and Siegel space $\mathcal H_2=G/K$ with
$$
 ds^2=\operatorname{tr}(Y^{-1}dZ\,Y^{-1}d\bar Z),\qquad Z=X+iY.
$$
Let $\alpha$ be a square-integrable harmonic two-form on the cover in [RETURNS.md](RETURNS.md). We need a local estimate on its lift and a global bound on the proportion of its mass high in either simple root. All constants are independent of the cover. [pcc:unverified]

## Local exponential decay

On the universal space the Kähler form $\omega$ has primitive $\eta=\operatorname{tr}(Y^{-1}dX)$ of norm $\sqrt2$, as seen by differentiation and affine invariance. Set $L\alpha=\omega\wedge\alpha$. Completeness gives closedness and coclosedness of $\alpha$ and of $L\alpha$ downstairs, the latter by the Kähler commutation with the Laplacian and boundedness of $L$. These differential identities lift. On two-forms in complex dimension three,
$$
 |\alpha|^2\le |L\alpha|^2\le 4|\alpha|^2
$$
by the pointwise Lefschetz decomposition. Write $I(r)=\int_{B_r}|L\alpha|^2$ on a ball in the universal space. There $L\alpha=d(\eta\wedge\alpha)$. Integration by parts gives
$$
 I(r)\le\int_{\partial B_r}|\eta\wedge\alpha|\,|\iota_\nu L\alpha|
 \le\sqrt2 I'(r)
$$
with $\nu$ the outward unit normal. Integrate from one to $R$ and use the fixed-ball interior elliptic estimate at the center. Thus
$$
 |\alpha(x)|^2\ll e^{-R/\sqrt2}\int_{B_R(x)}|\alpha|^2\quad (R\ge1).
$$
There is no injectivity assumption on the projected ball.

## A fixed fraction of mass in a polynomial truncation

Use the coordinates $g=na k$ of [UNIPOTENT.md](UNIPOTENT.md), $u=s-t,v=2t$. By Siegel reduction a fixed finite family of integral left translates of $n$ bounded, $u,v\ge-C$ covers $\Gamma(4)\backslash G$ with bounded overlap. Enlarging the bounded unipotent box by a fixed amount preserves bounded overlap. We prove that imposing
$$
 u,v\le C_1\log(2M)
$$
retains at least half of the squared norm in the union. Haar on $K$ has mass one. Realize the form in the moving frame as a right $K$-covariant function $F$ with values in $\wedge^2\mathfrak p^*_{\mathbf C}\otimes\mathbf C[\Omega]$, where $\mathfrak p$ is the tangent space at $K$. Left $\Gamma(4)$ acts by the unitary sheet permutations and $\Gamma(4M)$ acts trivially. This remains true with the permutation action conjugated after each integral translation since the principal groups are normal. We work in one such chart.

All fixed orders of right differentiation (along $g\exp(tX)$) have global squared norm bounded by a constant times $\|\alpha\|_2^2$. Indeed the right $K$ derivatives use a fixed representation and the horizontal derivatives are controlled by local elliptic estimates on a fixed lifted ball. Integrating the resulting local estimates on the frame quotient uses only right invariance of Haar and Fubini, with the full lifted ball integral counted with multiplicities. No chart-dependent injectivity radius enters.

### Subtract the unipotent average

Choose $z=u$ or $v$ and call the other coordinate $w$. Write $n=n_P n_L$ for the maximal parabolic whose radical $N_P$ has the three roots involving $z$. The remaining positive root belongs to the Levi. In the chart both factors range over bounded boxes. Take the average
$$
 F_0(g)=\int_{(\Gamma(4M)\cap N_P)\backslash N_P} F(n'g)\,dn'
$$
with probability measure. The result is left $N_P$-invariant by unimodularity. It is important here to average the vector of sheets at the full principal period.

In ordered integral root coordinates the two radicals are the symmetric matrix group and a three-dimensional Heisenberg group. In the latter case one can use $U(S)D(A_h)$ with $S_{22}=0$. The product adds $h,b=S_{12}$ and adds $S_{11}$ with cross term $2hb'$ by matrix multiplication. In both cases Lebesgue measure is Haar and a box of side $4M$ is a fundamental region by reducing the central coordinate last. We may use a centered box of side a fixed integer multiple of $4M$ containing the chart. This gives the same average by successive integration of periodic central and then abelian coordinates. For a nonnegative function invariant under the period four lattice its integral on this box is bounded by a constant times the box volume times its integral over a fixed period box. This applies to the full squared norms, including those of right derivatives.

At fixed $n_L,a,k$ each Euclidean coordinate derivative on this box is a sum of right derivatives with coefficients bounded by
$$
 C(1+M)^j e^{-z}.
$$
In fact the logarithmic derivatives in the radical are polynomial in the box variables. Conjugation by $n_L^{-1}$ preserves the radical with bounded coefficients, and $a^{-1}$ contracts every such root by at most $Ce^{-z}$ since $w\ge-C$. The final rotation is compact. Euclidean Poincaré on the large box, followed by the period-four integral bound, now gives
$$
 \int_{\mathrm{chart},\,z>Z}|F-F_0|^2\,dg
 \ll (1+M)^{j'}e^{-2Z}\|\alpha\|_2^2.
$$
Here one first enlarges the integration in $n_P$ to the whole box, paying its polynomial volume and the squared side length. Integration of the fixed period box with bounded $n_L$ and Haar density $e^{-4u-3v}$ has bounded overlap as above. For $F_0$ itself Jensen divides by that volume, giving the bound $C\|\alpha\|_2^2$ on the whole chart, independently of $M$. We may take product charts with $n_P,n_L$ in fixed boxes throughout.

### The constant term cannot drift arbitrarily high

We give details of the fixed differential equation used here to include residual as well as cuspidal forms. All Lie algebras in this argument are complexified.

1. The components of $F$ have the infinitesimal character of the trivial representation. One proof uses the relative Lie algebra complex for smooth vectors in the unitary space of functions on the cover's frame bundle. Its cochains identify with differential forms in the moving frame, with the de Rham differential. Smoothness as vectors follows from the derivative bounds. In the standard relative resolution $U(\mathfrak g)\otimes_{U(\mathfrak k)}\wedge^\bullet\mathfrak p$ of the trivial module, multiplication by a central element and its scalar on the trivial module are chain homotopic. Indeed these are two lifts of the same end map, the induced terms are relatively projective and the resolution splits over compact $K$. After applying equivariant Hom this says that the central operator minus that scalar takes the closed cochain to an exact one with smooth square-integrable primitive. The resulting form is also coclosed, since the formal adjoint in this frame uses right differentiations and fixed tensor maps commuting with the center. Completeness, or cutoff integration by parts with the square-integrable primitive, makes the exact form zero.
2. Averaging commutes with right differentiation. On the Levi, right action of the center on a left $N_P$-invariant function reduces to the parabolic projection into $Z(\mathfrak l)$, with $\mathfrak l$ the Levi algebra. Order the enveloping algebra with radical first, then Levi, then opposite radical. At a Levi point the leftmost radical derivative vanishes on every left-invariant-under-$N_P$ differentiated function. Terms with only an opposite factor and no radical are excluded by split-center weight zero. The remaining projection is Levi central by adjoint equivariance.
3. The Levi center of the enveloping algebra is finite over the projected center. Indeed the Harish-Chandra isomorphisms for compatible triangular decompositions identify this inclusion, up to the usual translations by half-root sums, with the inclusion of full Weyl invariants into Levi Weyl invariants on the common Cartan dual. Projection in stages gives this compatibility by the same ordered basis calculation. Polynomial functions are integral and finite over full Weyl invariants by finite group invariance. In particular the Lie algebra direction $H_z$ varying $z$ at fixed $w$ belongs to the split center of the Levi and satisfies a fixed monic polynomial over the projected center.
4. Substituting the character from step 1 yields a fixed nonzero constant-coefficient ordinary differential equation in $z$ for $F_0(n_L a)$, since the right derivative along $H_z$ there is $\partial_z$. Right $K$ covariance gives the same conclusion with $k$ present. No coefficient depends on the level, the Levi point or the sheet.

For almost every choice of the remaining variables, $e^{-cz/2}F_0$ on $[-C,\infty)$ is square integrable in $dz$, with $c=4$ for $u$ and $3$ for $v$, by the Jensen bound. Each scalar component lies in a fixed finite-dimensional space of exponential polynomials. Square integrability retains only negative real exponents after the shift. Consequently the squared tail beyond $Z$ is $\ll e^{-\epsilon Z}$ times the squared norm on the whole interval, uniformly by norm equivalence on that fixed space. Summing components and integrating preserves the constant. The exponents can also be obtained by the Weyl orbit polynomial for $H_z$ at the trivial character with the indicated translations. All tail constants can be bounded by finite integrations of exponential polynomials.

Together the two estimates make the mass outside the truncation less than half for sufficiently large fixed $C_1$, summing over both roots and the finite cover by charts. This proves the assertion without a vanishing constant-term hypothesis. ∎
