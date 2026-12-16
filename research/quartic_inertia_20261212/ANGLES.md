# A stronger angular mean with the old cohomology estimate

In the notation of [#7949's angular proof](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/ANGLES.md), for $0<\tau\le1$ a nonnegative central-even class polynomial majorizing $\mathbf1_{W\le\tau}$ exists with
$$
 \mu(P)\ll\tau^{21/10},\qquad
 \sum_\lambda |c_\lambda|\dim V_\lambda\ll\tau^{-21/5}.
 \tag{1}
$$
Here $\mu$ is Haar probability for $\mathrm{USp}(6)$ and $c_\lambda$ are the character coefficients. The earlier exponents were $2$ and $17/4$. [pcc:unverified]

## The flat moment

Write $x$ for the three torus coordinates modulo one, $e(t)=\exp(2\pi i t)$, $d_\alpha=\|\alpha\cdot x\|$ and $W=\prod_{\alpha>0}|1-e(\alpha\cdot x)|$ for the nine positive roots of type $C_3$. Haar measure on invariant functions is $W^2 dx/48$. Off the walls the map to the coefficients of the monic cubic with roots $2\cos(2\pi x_i)$ has absolute Jacobian $(2\pi)^3W$, with bounded multiplicity. This follows by differentiating each cosine then using the Vandermonde determinant. The walls have measure zero. Thus
$$
 \int W^{-1/10}\,dx\ll \int W^{-11/10}\,dA\,dU\,dV<\infty
$$
by [#7944's moment at 131/100](https://github.com/isogeny-labs/crypto/blob/20d2f3625cb383554fe9a5b13502ea9c5e78c077/research/quartic_lefschetz_20261212/BOUNDARY.md) and boundedness of $W$. On $W\le c\tau$ for any fixed $c$, the integral of $W^2$ is therefore $O(\tau^{21/10})$.

## Two polynomials

At width $v$ use the even probability kernel of [#7949](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/ANGLES.md)
$$
 K_n(z)=\frac{|\sum_{j=0}^{n-1}e(jz)|^4}{(2n^3+n)/3},
 \qquad n=\lceil10/v\rceil .
$$
For an independent sample $Z$ in one or three coordinates the maximum circle distance $r$ satisfies $\Pr(r>v)\le9/1600$ and $\Pr(r\ge h)\ll v^2/h^2$. Indeed the second chordal moment is $2n/((2n^3+n)/3)$ by differencing triangle coefficients and the chord dominates four times circle distance.

Take $\delta=\tau^{7/10}$. With the one-variable kernel at $\delta$, sum $2\Pr(\|\alpha\cdot x-Z\|\le2\delta)^2$ over positive roots. This first polynomial is Weyl invariant by evenness and dominates one when any $d_\alpha\le\delta$. Each summand has tail $O((\delta/d_\alpha)^4)$ for $d_\alpha>4\delta$. Since $W^2\ll d_\alpha^2$ and each root pushes uniform measure to uniform circle measure, integration costs $O(\delta^3)=O(\tau^{21/10})$.

On the remaining set use
$$
 S=\{W\le\tau,\ \min_\alpha d_\alpha\ge\delta\},\qquad
 \sigma=\tau^{1/2},\qquad P_2(x)=2\Pr(x-Z\in S_\sigma)^3 ,
$$
where $S_h$ is the closed max-distance $h$ neighborhood and the three-coordinate kernel has width $\sigma$. Cubing preserves domination on $S$ since $2(1591/1600)^3>1$. This polynomial is invariant and of bandwidth $O(1/\sigma)$.

For any $x\in S_h$ choose $y\in S$ within $h$. The factors with $d_\alpha(y)>4h$ grow by a bounded ratio, since root distances change by at most $2h$. If all are of this kind the flat moment applies at $W(x)\ll\tau$. If just one is closer, then $W(x)\ll\tau h/\delta$ since its original chord is at least $4\delta$. If at least two are closer, $W(x)\ll h^2$. In both latter cases $x$ lies in the union of strips of root width $6h$ with total Lebesgue measure $O(h)$. Thus
$$
 \mu(S_h)\ll\tau^{21/10}+\tau^2h^3/\delta^2+h^5 .
$$
On $S_{2\sigma}$ use boundedness. In the bands at distance between $h$ and $2h$ for $h=2^j\sigma$, $j\ge1$, the event forces $r\ge h/2$, giving the multiplier $O((\sigma/h)^6)$. All three dyadic sums converge at the lower end, so
$$
 \mu(P_2)\ll\tau^{21/10}+\tau^2\sigma^3/\delta^2+\sigma^5
 \ll\tau^{21/10}.
$$
With only the second-moment estimate and a square, the last sum would be bounded by $O(\sigma^4)$, insufficient for this mean.

## Character cost and shells

Each polynomial is bounded, so by character orthogonality its coefficient Euclidean norm is $O(\tau^{21/20})$. By the Weyl denominator and character formulas the possible shifted indices for the first polynomial lie on the lines $w(3,2,1)+k\alpha$ for $|k|\ll\delta^{-1}$. A long root is perpendicular to four positive roots and a short root to two. Hence at most seven Weyl dimension factors grow, and there are $O(\delta^{-1})$ indices. On the second polynomial all nine factors may grow with $O(\sigma^{-3})$ indices. Cauchy gives costs
$$
 O(\tau^{21/20}\delta^{-15/2}),\qquad
 O(\tau^{21/20}\sigma^{-21/2}).
$$
Both equal $O(\tau^{-21/5})$. Add and average over central sign, which preserves domination and removes the odd characters. This proves (1).

For $p^{-18/125}\le\tau\le1$ use [#7949's thirteen-prime square](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md) with $Y=p^{1/8}\tau^{63/80}$. The minimum product exponent is $1/8-(18/125)(63/80)=0.0116>0$. The inner width $1/6000$ and outer exponents $0.074,0.0795$ are still valid, with highest prime exponent at most $0.0795/8<1/100$. In particular the count is still $\asymp Y/H$, $H=\log p$, and all discriminant and gcd estimates have uniform constants. Use the angular trace **of #7949** with local cost $q^{5e_q-2}$, giving the squared-gcd diagonal. The count of missed separable curves with $W\le\tau$ is
$$
 \ll p^5\tau^{21/10}H/Y+p^4\tau^{-21/5}Y^7H
       +p^{7/2}\tau^{-21/5}Y^{10}
 \ll p^{5-1/8}H\tau^{21/16}.
 \tag{2}
$$
Indeed the first two powers of $\tau$ equal $21/16$, and the last is $147/40$ with lower power of $p$. Division by the shell mass leaves $\tau^{5/16}$. This uses no extension of the new finite-coefficient weight argument to a varying algebraic representation. ∎
