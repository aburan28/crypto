# A uniform spherical estimate from binary quadratic forms

Put $G=\mathrm{Sp}_4(\mathbf R)$ and $K=U(2)$. Use [#7978's distance](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/FIELD.md) $F$, Cartan coordinates $X=2s\ge Y=2t\ge0$ and density majorant $e^{2X+Y}$. In any strongly continuous unitary representation without invariant vectors and for $K$-fixed vectors $v,w$ we use
$$
 |\langle\pi(g)v,w\rangle|
 \ll (1+X+Y)e^{-(X+Y)/4}\|v\|\|w\|. \tag{1}
$$
Here is a direct proof including the decay rate. It avoids any dependence on a spectral gap for a particular quotient. [pcc:unverified]

## The spectral measure

Restrict to the abelian subgroup $n(B)$ with identity diagonal blocks, upper right block $B=B^t$ and lower left zero. Use the spectral theorem for unitary representations of $\mathbf R^3$ (Stone–Naimark–Ambrose–Godement). In concrete terms take the three commuting one-parameter groups in a symmetric matrix basis. Stone's theorem gives their self-adjoint generators. Commutation of the groups implies commutation of their spectral projections by uniqueness, so the joint projection measure $E$ satisfies
$$
 \pi(n(B))=\int e^{i\operatorname{tr}(ZB)}\,dE(Z)
$$
on real symmetric $Z$. Write $\mu_v(A)=\|E(A)v\|^2$. For $m(D)=\operatorname{diag}(D,D^{-t})$, conjugation sends $B$ to $DBD^t$. Consequently $\mu_{\pi(m(D))v}$ is the pushforward of $\mu_v$ by $Z\mapsto D^{-t}ZD^{-1}$. For $K$-fixed $v$ this gives rotation invariance under $D\in SO(2)$.

There is no mass at zero. A vector there would be fixed by the subgroup, in particular by each of the two coordinate upper unipotent groups. In one coordinate $\mathrm{SL}_2$, denote the upper and lower unipotents by $u,l$. For $a>0$,
$$
 u((a-1)/h)\,l(h)\,u((a^{-1}-1)/h)
 =\begin{pmatrix}a&0\\ h&a^{-1}\end{pmatrix}.
$$
On an upper-fixed vector the norm of the change is exactly that for $l(h)$, which tends to zero as $h\to0$. Thus both positive diagonal tori fix the vector. Every root subgroup is contracted to the identity by conjugation along a sequence in these tori, so also fixes it by continuity and unitarity. These subgroups generate $G$ since their Lie algebras and brackets span the symplectic Lie algebra and $G$ is connected. This proves the assertion.

## Rotation and a weighted pairing

Set $R(Z)=|Z_{11}/Z_{22}|$. Each diagonal entry vanishes on a null set for the measures in question. Indeed for any nonzero $Z$, after rotation each entry is a nonzero trigonometric polynomial in the angle. For $0<\sigma<1/2$,
$$
 \int R^{\pm\sigma}\,d\mu_v \ll (1-2\sigma)^{-1}\|v\|^2.
$$
To see uniformity, diagonalize and rescale so the first eigenvalue is $1$ and the other is $\lambda\in[-1,1]$, interchanging and changing overall sign if necessary. The numerator is bounded by one. A denominator is, up to a shift, $\cos^2\theta+\lambda\sin^2\theta$. If $\lambda>1/2$ it is bounded below. Otherwise the set where its absolute value is $\le h$ has normalized measure $O(\sqrt h)$ since $\cos^2\theta$ must lie in an interval of length at most $4h$ and has density $1/(\pi\sqrt{x(1-x)})$. Layer integration gives the stated bound, then average by rotation invariance. This includes singular forms.

By compact conjugation one may reverse the second Cartan sign and take $D=\operatorname{diag}(e^{X/2},e^{-Y/2})$. Then $R$ scales by $e^{-(X+Y)}$ under the dual action. Weighted Cauchy–Schwarz in the joint spectral measure gives
$$
 |\langle\pi(m(D))v,w\rangle|^2
 \le\int R^\sigma\,d\mu_{\pi(m(D))v}\int R^{-\sigma}\,d\mu_w
 \ll \frac{e^{-\sigma(X+Y)}}{(1-2\sigma)^2}\|v\|^2\|w\|^2 .
$$
One may restrict first to $1/j\le R\le j$ and let $j$ tend to infinity. Take $\sigma=1/2-1/(4(1+X+Y))$ to obtain (1). This argument applies to the entire orthogonal complement of constants on every finite-index quotient, including continuous spectrum.

## Integrating the error

For $F\le 2T+O(1)$ use $2X+Y\le F$ and $X+Y\ge(2X+Y)/2$. Thus
$$
 2X+Y-(X+Y)/4\le(7/8)(2X+Y)\le 7T/4+O(1).
$$
The flat area and prefactor cost $O((1+T)^3)$, so the integral of the majorant in (1) for unit vectors is $O((1+T)^3e^{7T/4})$. The constant term uses $O((1+T)^{1/2}e^{2T})$ by [the ball volume](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/FIELD.md). All estimates have effective absolute constants with fixed Haar normalization. ∎
