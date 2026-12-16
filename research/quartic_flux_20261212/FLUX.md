# A directional boundary inequality for harmonic two-forms

Use the metric $\operatorname{tr}(Y^{-1}dZ\,Y^{-1}d\bar Z)$ on $\mathrm{Sp}_4(\mathbf R)/U(2)$, complex dimension three. Let $\omega$ be its Kähler form, $L$ exterior multiplication by $\omega$ and $\Lambda$ its adjoint. We work with the homogeneous coefficients of [#7961](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/HARMONIC.md), with the compatible Hermitian metric and unitary connection of that proof. Denote its exterior differential by $D$. This is the unitary part of the flat differential.

At a regular radial point use the maximal polydisk through that point and the origin. The radial unit vectors in the two factors are $e_1,e_2$ and the corresponding positively oriented angular vectors are $Je_1,Je_2$. For a radial gradient $g=g_1 e_1+g_2 e_2$ with $g_i\ge0$ define
$$
 z_0=g_1+g_2,\qquad
 B(g)=\frac{z_0+\sqrt{z_0^2+6|g|^2}}{3}.
$$
Our sharp pointwise cost at $(2,1)$ is $C=B(2,1)=1+\sqrt{39}/3$. Sharpness here concerns scalar tangent-space data at limiting angular lengths. There is no assertion of saturation by a global harmonic form. [pcc:unverified]

## The exact primitive

Use the radial homotopy primitive $\eta$ of $\omega$ from the origin, obtained by integrating the contraction of the pulled-back form in the homotopy variable along geodesic dilations. The space is a simply connected symmetric space of nonpositive curvature. The homotopy is smooth, $d\eta=\omega$ and $\eta$ is invariant under origin isotropy. On the diagonal polydisk the off-diagonal tangent line is negated by a sign change fixing the disk, so there is no missing normal component.

The polydisk is a totally geodesic product of two curvature $-1$ upper half planes, seen by restricting the metric to the fixed component of that sign change. In polar coordinates of one disk the area form is $\sinh r\,dr\wedge d\theta$. Radial homotopy gives $(\cosh r-1)d\theta$ with no radial component. The construction commutes with pullback to this product and sums the two disk answers. Thus when $r_1=2s$, $r_2=2t$ are the radial distances,
$$
 \eta^\sharp=Jw,\qquad w=(\tanh s)e_1+(\tanh t)e_2 .
$$
This also gives the circulation by Stokes on each disk. We only require the formula almost everywhere.

## The projections used in integration by parts

Lift a square-integrable flat harmonic two-form from the sheet space. By [the unitary splitting](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/HARMONIC.md) it is killed by the two type parts of $D$ and their adjoints. Recall that the flat Laplacian splits into the unitary Laplacian and a nonnegative algebraic part because the self-adjoint noncompact tensor is parallel and its first-order cross terms cancel. The unitary curvature is of type $(1,1)$, so the type differentials square to zero and the Kähler identities give the splitting of the unitary Laplacian. Applying the two quadratic identities to compactly supported distance cutoffs on the complete quotient and letting their gradients tend to zero gives the separate vanishing statements **before lifting**.

The projections to $(2,0),(1,1),(0,2)$ inherit the four equations since each operator has a fixed bidegree. On the middle type $\Lambda\alpha$ is parallel for the unitary connection by the commutators of $\Lambda$ with both type differentials, which are multiples of the opposite adjoints. Thus $(\Lambda\alpha)\omega/3$ and the primitive remainder also inherit all four equations. For each resulting piece $\beta$ we have
$$
 D(\eta\wedge\beta)=L\beta,\qquad D^*L\beta=0
$$
by the unitary Kähler identities. We will integrate **separately** for each piece. These projections need not commute with the full flat differential. At a point the norms squared of the pieces sum to the original norm squared. On primitive two-forms $|L\beta|^2=|\beta|^2$ and on the trace $|L\beta|^2=4|\beta|^2$ by the Lefschetz relations.

## The flux spectrum

For every piece the bound needed is
$$
 \operatorname{Re}\langle \iota_g L\beta,\eta\wedge\beta\rangle
 \le B(g)|L\beta|^2 .
 \tag{1}
$$
Choose an orthonormal coefficient basis at the point. It suffices to prove the inequality for scalar components. Set $z=\langle g,w\rangle$ and $v=|g|\,|w|$. The Hermitian inner product of the radial vectors is real in this frame. The Hermitian operator
$$
 T=\tfrac12(gw^*+wg^*)
$$
on the complex tangent space has eigenvalues $(z+v)/2,0,(z-v)/2$. This includes proportional and zero vectors.

**Primitive middle type.** Real and imaginary parts of a complex $(1,1)$ component contribute separately to the real quadratic form because wedge and contraction here are real. Diagonalize a real component in a unitary frame, writing $\beta=\sum a_i\omega_i$, where $\omega_i$ are the three oriented plane forms. Normalize $\sum a_i^2=1$, $\sum a_i=0$. In these coordinates $L\beta$ has coefficient $a_i+a_j$ on $\omega_i\omega_j$. Contraction on plane $j$ pairs with the angular covector there to give $\langle g_j,w_j\rangle$ in the real plane. Its coefficient in the boundary term is
$$
 \sum_{i\ne j} a_i(a_i+a_j)=1-2a_j^2.
$$
Consequently the flux equals $z-2\sum_j T_{jj}a_j^2$.

The diagonal of $T$ is a doubly stochastic mixture of its eigenvalues by squared unitary entries. For fixed $a_j$ the minimum of the weighted sum is therefore bounded below by a permutation of the eigenvalues paired with the squares, by the doubly stochastic matrix theorem. Allowing all trace-free unit triples reduces this to the smallest eigenvalue of the compression of the diagonal eigenvalue matrix to the plane perpendicular to $(1,1,1)$. The characteristic polynomial of that compression is
$$
 u^2-\tfrac{2z}3 u + (z^2-v^2)/12.
$$
Indeed its trace is $2z/3$ and its determinant is one third the sum of pair products, by the minors of an orthonormal basis of that plane. Substituting the smaller root gives precisely the maximum
$$
 \frac{z+\sqrt{z^2+3v^2}}{3}.
$$
Equality is possible in this algebraic calculation by using an eigenframe of $T$ and a minimizing trace-free triple. The expression is increasing in both nonnegative arguments. Now $z\le z_0$, $v\le\sqrt2|g|$, proving (1).

**Pure types.** In a unitary frame any nonzero scalar $(2,0)$ form uses just the first two complex lines since every alternating two-form on a complex three-space is decomposable. Then $L\beta=\omega_3\wedge\beta$. In the pairing only contraction on the third line contributes, since the other terms still have two real covectors there. The quotient by $|\beta|^2$ is the real pairing of the two projections onto that line, bounded by $(z+v)/2$. This is at most the middle-type bound since $4(z^2+3v^2)-(z+3v)^2=3(z-v)^2$. Conjugation handles $(0,2)$.

**Trace.** With $\beta=\omega$ the same diagonal expansion gives flux $4z$, while $|L\omega|^2=12$. The ratio $z/3$ suffices. This finishes (1).

## Coarea and point evaluation

Let $F$ be the proper Lipschitz radial distance of [DISTANCE.md](DISTANCE.md), whose gradient has nonnegative radial components and $B(\nabla F)\le C$ almost everywhere. Put $I(T)=\int_{F<T}|L\beta|^2$. Test the two differential identities against a cutoff equal to one below $T$ and decreasing linearly to zero between $T$ and $T+h$. The compactly supported Lipschitz test is allowed by smooth approximation. Integration by parts yields
$$
 I(T)\le \frac1h \int_{T<F<T+h}\operatorname{Re}
 \langle\iota_{\nabla F} L\beta,\eta\wedge\beta\rangle
 \le \frac{C}{h}(I(T+h)-I(T)).
$$
The level sets have measure zero and coarea gives local absolute continuity since the gradient length is bounded below almost everywhere. Chamber walls contribute no additional boundary term. Hence $I\le C I'$ almost everywhere and $I(1)\le e^{-(T-1)/C}I(T)$ for $T\ge1$.

Summing the four inequalities controls the original norm on a fixed small metric ball by the norm on $F<T$ with factor $O(e^{-T/C})$. Use [#7972's centered unitary frame](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md) to evaluate the **original** form at the center. In a principal frame with connection form zero there, rescaling by $N^{-1/2}$ makes the induced form and its fixed derivatives bounded in operator norm. The scalar principal symbol and componentwise Sobolev estimates give the six-real-dimensional squared cost $N^3$. Taking the initial ball small enough gives
$$
 |\alpha(x)|^2\ll N^3 e^{-T/C}\int_{F(x,y)<T}|\alpha(y)|^2\,dy .
$$
The same inequality holds at every lift by homogeneity. No separate truncation or evaluation argument for projected pieces is needed. ∎
