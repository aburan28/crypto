# Integrated unipotent returns on Siegel space

This is the counting input to [RETURNS.md](RETURNS.md). Write $G=\mathrm{Sp}_4(\mathbf R)$, $\Gamma=\mathrm{Sp}_4(\mathbf Z)$, $K=U(2)$ and use the metric of [HODGE.md](HODGE.md). For $R\ge1$ let $f$ indicate $d(K,gK)\le 2R$ on $G$. Put $E=e^R$, $D=e^{\sqrt2 R}$. Cartan decomposition gives
$$
 f(g)=1\ \Longrightarrow\ \|g\|\le E,\quad\|\wedge^2 g\|\le D.
$$
Let $B_L$ be the part of $\Gamma\backslash G$ on which $\min_{0\ne v\in\mathbf Z^4}|g^{-1}v|\ge e^{-L}$, $L\ge1$. For each positive integer $m$ we claim
$$
 \int_{B_L}\sum_{\substack{1\ne\gamma\in\Gamma(m)\\\gamma\ \mathrm{unipotent}}}
 f(g^{-1}\gamma g)\,dg
 \ll (1+L+R)^4\,m^{-1}\exp((2+1/\sqrt2)R).
 \tag{1}
$$
The implied constant is absolute. We keep the shortest-vector cutoff when unfolding. [pcc:unverified]

## Coordinates and unfolding

In basis $e_1,e_2,f_1,f_2$ put
$$
 U(S)=\begin{pmatrix}1&S\\0&1\end{pmatrix},\quad
 D(A)=\operatorname{diag}(A,A^{-t}),\quad
 A_x=\begin{pmatrix}1&x\\0&1\end{pmatrix}
$$
with $S$ symmetric. The symbol $D(A)$ denotes a matrix, with $D$ alone the area bound. Use $g=U(T)D(A_x)a k$ with $a=D(\operatorname{diag}(e^s,e^t))$. Set $u=s-t,\ v=2t$, so the positive root logs are $u,v,u+v,2u+v$ and the Haar density is a constant times $e^{-4s-2t}\,dT\,dx\,ds\,dt\,dk$. In every unfolding with the first line in standard position we have $s\le L$ from $g^{-1}e_1$. Also $s+t\le 2L+O(1)$ by applying the two-dimensional Minkowski bound to the first plane, of covolume $e^{-s-t}$ in its span.

A nonidentity symplectic unipotent in dimension four has Jordan type $211,22$ or $4$ (odd parts occur with even multiplicity). For the first two, the image of $\gamma-1$ is an isotropic line or a Lagrangian plane, since the square vanishes and the adjoint of $\gamma-1$ is then its negative. In the regular case the kernels of the first two powers give an isotropic flag, as follows also by taking orthogonals using the inverse. These rational flags are integral translates of the standard ones by completion of primitive isotropic bases. Each indicated object is unique. Group the positive sum by this object and change variables. This unfolds the integral to the integral over its integral parabolic stabilizer quotient, retaining $B_L$ by pullback. We may use covering Siegel domains for the Levi and unit boxes for integral radicals, with bounded constant factors. All congruences survive integral conjugation. The Haar variable $k$ can be omitted throughout.

## Image a line

After unfolding, $\gamma$ is the central root element $U(\operatorname{diag}(b,0))$, $0\ne b\in m\mathbf Z$. This follows from preservation of the pairing and the specified image. Its parameter after conjugation is $b e^{-2s}$. The radical is compact modulo its fixed lattice and the determinant-one rank-one Levi quotient has finite volume. The remaining density is $e^{-4s}ds$ (the three radical roots sum to $4s$). Thus the cost is
$$
 \ll \sum_{0\ne b\in m\mathbf Z}\int_{|b|e^{-2s}\le E} e^{-4s}\,ds
 \ll E^2/m^2.
$$

## Image a plane

Here $\gamma=U(mS)$ for an integral symmetric $S$ with entries $a_0,b,c$ and $a_0c-b^2\ne0$. The radical variable disappears. Use the ordinary binary lattice reduction $|x|\ll1,\ r=s-t\ge-C$, and set $l=s+t$. The density is $e^{-3l-r}$. The transformed symmetric block before diagonal scaling has entries
$$
 a_0-2xb+x^2c,\quad b-xc,\quad c.
$$
With $B=Ee^l/m,\ J=De^{2l}/m^2$ the entry bounds are respectively $Be^r,B,Be^{-r}$. The upper right two-by-two minor gives $1\le |a_0c-b^2|\le J$. Thus
$$
 \log m-\tfrac12\log D\le l\le 2L+O(1),\qquad r\le 2L-l.
$$

* For $c\ne0$ we have $B\gg1$. There are $O(B)$ choices of $b$ for each $c$, and at most $1+2J/|c|$ choices of $a_0$. Summing gives $O(B^2e^{-r}+BJ(1+L+R))$. After including the density these terms are bounded up to the polynomial by $E^2\sqrt D/m^3$ and $ED/m^3$ respectively.
* For $c=0$ we have $1\le |b|\le\sqrt J$. The number is $O(\sqrt J\,Be^r)$ since $B\ge1$ and $r\ge-C$. With density this is $O(ED/m^3)$. Here the $r$ decay cancels. The retained upper bound on $r$ pays for this integration.

Both coordinate lengths are $O(1+L+R)$. The first cost has exponential rate $2+1/\sqrt2$, the largest in (1).

## Regular flag

In the maximal unipotent group $N$ the elements are $U(S)D(A_h)$ with integral coordinates $a_0,b,c,h$ all divisible by $m$. Regularity requires $hc\ne0$, by the three consecutive upper entries in the order $e_1,e_2,f_2,f_1$. Conversely that condition suffices. On the quotient by $N(\mathbf Z)$ take unit intervals for $x,T_{11},T_{12},T_{22}$, reducing $x$ first by left multiplication, then the symmetric coordinates. We can drop all cutoff conditions except the upper bounds on $s,s+t$ above.

Conjugation by the unipotent part replaces $S$ by
$$
 A_{-x}(S+A_h T A_h^t-T)A_{-x}^t.
$$
The lower corner stays $c$. The cross entry is $b+hT_{22}-xc$. The first entry is $a_0+2hT_{12}$ plus a quantity independent of $T_{12},a_0$. Sum over $a_0\in m\mathbf Z$ and integrate $T_{12}$ first. This gives Lebesgue measure divided by $m$ in the first entry since $2h$ is a nonzero multiple of $m$. Next sum over $b$ and integrate $x$ for the same conclusion since $c$ is a nonzero multiple of $m$. This order removes all dependence on the quadratic shear. The other unit integrals cost one.

Conjugating by $a$ now scales the two continuous coordinates by $e^{-(2u+v)},e^{-(u+v)}$. The Jacobian cancels the corresponding roots in Haar density, leaving
$$
 m^{-2} e^{-u-v}\,du\,dv
$$
up to a constant. For each $h,c$ substitute $h'=h e^{-u}, c'=c e^{-v}$, paying $1/|hc|$ against Lebesgue measure. Only $|h|,|c|\le \exp(O(1+L+R))$ need be summed. Indeed both transformed simple entries are at most $E$ in absolute value, so $u,v\ge -R$ and $s=u+v/2\le L$ bounds both from above. Extending the transformed integral to all of $N$ now gives
$$
 \ll m^{-4}(1+L+R)^2\int_N f(n)\,dn.
$$

For the last volume thicken the $A$ coordinate in $NAK$ by a fixed compact neighborhood. The volume is bounded by a constant times the integral over the enlarged ball of radius $2R+O(1)$ against the weight $e^{\rho(\log a)}$, where $2\rho=4s+2t$. Left averaging over $K$ gives the elementary spherical function $\Xi$ (invert to use the $KAN$ convention). On a Cartan double coset of parameter $H$ its upper bound is $C(1+|H|)^j e^{-\rho(H)}$ by Harish-Chandra's estimate, with a fixed polynomial degree $j$. This yields a bound $O(e^{(\sqrt5+1/10)R})$ for the last volume. Indeed Cartan density is at most $Ce^{2\rho(H)}$ and $\rho(H)\le\sqrt5(R+O(1))$, so any fixed polynomial is absorbed. This weaker rate suffices for (1). ∎
