# Two boundary estimates

Write $h(w)=w^3+a w^2+d w+e$ and let $x_i$ be the ordered real roots divided by $\sqrt p$, all in $(-2,2)$. Put
$$
 A=a/\sqrt p,\quad U=d/p,\quad V=e/p^{3/2},\qquad
 H(X)=X^3+A X^2+U X+V ,
$$
$$
 J=\prod_{i<j}|x_i-x_j|,\quad
 W=J\prod_i\sqrt{4-x_i^2}=\sqrt D/p^3,
 \qquad D=\operatorname{disc}(h)\prod_i(4p-p x_i^2).
$$
The two estimates below serve different purposes. The first counts **all** triples of very low mass. The second counts only those missing the auxiliary primes in a thicker boundary region. Both are uniform in the trace. [pcc:unverified]

## 1. A negative moment and a smaller lattice error

For $0<\tau\le1$, the number of strict triples with $W\le\tau$ is
$$
 \boxed{O(p^3\tau^{11/10}+p^2\tau^{1/2}+p^{3/2}).}
$$

**Moment.** Fix $A$. On the plane $x_3=-A-x_1-x_2$ the Jacobian of the map to $(U,V)$ is $J$ by elementary symmetric functions. For $\rho=1/10$ the integral of $W^{-1-\rho}$ in coefficient area is bounded by
$$
 \int J^{-\rho}\prod_i f(x_i)^{1+\rho}\,dx_1dx_2,\qquad
 f(x)={\bf1}_{|x|<2}(4-x^2)^{-1/2}
$$
with $f$ set to zero outside the interval. Apply Hölder with exponents $6$ and $6/5$.

* For the first factor, translate the all-equal point to the origin by $y_i=x_i+A/3$. Then $y_3=-y_1-y_2$ and the domain lies in a disk of bounded radius. The Vandermonde is the absolute product of three nonproportional linear forms through the origin. In polar coordinates the radial integral converges because $18\rho<2$. Each angular singularity has exponent $6\rho<1$, and the three zero directions are disjoint on the projective line. The full homogeneous singularity must be treated together to get this range.
* For the second factor, put $g=f^{6(1+\rho)/5}$. Its integral before taking the Hölder root is bounded by $(g*g*g)(-A)\le\|g\|_{3/2}^3$ by Young's inequality. The endpoint power $9(1+\rho)/10$ is strictly less than one.

Thus the area of the sublevel set is $O(\tau^{11/10})$, uniformly even when the trace approaches either extreme. This proof works for $0<\rho<1/9$. For $\rho>1/9$ a uniform moment of this type is impossible. Take $x_i=2-\delta y_i$ with the $y_i$ positive, separated and in a fixed compact patch of their plane of constant sum. The coefficient area of that patch is comparable to $\delta^5$, while $W$ is comparable to $\delta^{9/2}$. The moment contribution has order $\delta^{(1-9\rho)/2}$. This explains the restriction without asserting failure at equality.

**Rounding.** The unrefined trace-slice error $O(p^2)$ in [#7915](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/MASS.md) would survive even as $\tau$ shrinks. Instead write $\lambda(U)$ for the vertical length at the given $A,\tau$. In the constant variable $V$,
$$
 W^2=\operatorname{disc}(H)\big(4(U+4)^2-(V+4A)^2\big).
$$
The leading coefficient is $27$ for every $A,U$, since the separate quadratic coefficients are $-27$ and $-1$. Thus $|W^2|\le\tau^2$ implies distance at most $(\tau^2/27)^{1/4}$ to one of the four complex roots of this polynomial. Intersecting those disks with the real axis gives $\sup\lambda\ll\sqrt\tau$.

The strict root and sublevel conditions have bounded semialgebraic complexity. Their vertical sections have a bounded number of intervals. Moreover the level sets $\{U:\lambda(U)>v\}$ have a uniformly bounded number of components. To justify the latter, a vertical set of bounded interval count has length greater than $v$ exactly when it contains that bounded number or fewer disjoint open intervals with total length greater than $v$. This is a first-order real formula of fixed format in the parameters and endpoints. Quantifier elimination over the reals gives a bounded list of fixed-degree polynomial tests, so the one-dimensional component count is uniform even at multiple roots.

Sum the vertical grid with step $p^{-3/2}$ over $O(p)$ horizontal grid values. This costs an error $O(p)$ per trace. For the sum of lengths use layer cake,
$$
 \sum_{d\in\mathbf Z}\lambda(d/p)=
 \int_0^{\sup\lambda}\#\{d:\lambda(d/p)>v\}\,dv
 =p\int\lambda(U)\,dU+O(\sqrt\tau).
$$
Multiply by $p^{3/2}$ and sum over $O(\sqrt p)$ integer traces. This proves the boxed estimate. The grid is unchanged by $d=b-3p,\ e=c-2pa$ in the reciprocal convention.

## 2. A translated cover for the missing-prime set

For $p^{-1/4}\le t\le1$ put $Q=pt$. Among strict triples with $W\le t^6$, at most
$$
 \boxed{O_\eta(p^2 t\log p)}
$$
lack a hit as in the [box sieve](SIEVE.md). Here the six factors in $W$ are the three gaps and the three square roots. Some factor is at most $t$.

**Two close roots.** Take integers $j$ on a mesh of step $\lfloor\sqrt p\,t\rfloor$ in the root range, including zero. There are $O(1/t)$ choices. Take $j$ with $r=j/\sqrt p$ within $t$ of one of the pair. The distances of $r$ from the three roots are bounded by $t,2t,4$ respectively. Therefore $|H(r)|\le8t^2$ and $|H'(r)|\le14t$. The coefficients of $h(X+j)$ after the leading term are
$$
 a+3j,\qquad d+2aj+3j^2,\qquad e+dj+aj^2+j^3 .
$$
They are bounded by fixed multiples of $\sqrt p, pt, p^{3/2}t^2$. These are precisely scales with $L_1 L_3=Q^2$.

**One endpoint.** If $\sqrt{4-x_i^2}\le t$, the root is within $t^2/2$ of an endpoint. Take $j=\pm\lfloor2\sqrt p\rfloor$. The rounding loss is at most $1/\sqrt p\le t^2$. Thus $|H(r)|\ll t^2$ while the derivative can be of constant size. Subdivide its coefficient interval of length $O(p)$ into $O(1/t)$ intervals of length $O(pt)$. The same scales apply.

Apply the box lemma to each translated box, retaining the offset in the residue condition. The total is $O_\eta(t^{-1}Q^2\log p)$. Neither argument divides by a root gap. This is why a repeated-root limit or an arbitrarily close endpoint causes no missing case.
