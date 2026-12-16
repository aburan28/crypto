# Balancing the counts

Let $\sqrt p\,x_i$ be the roots of the real cubic from [the test](README.md). Set $W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}$. Use halving shells with upper endpoint $\tau$, taking one for the top range including $W>1$ and clipping at the cuts below. Write $t=-\log\tau/H$. All bounds here use the inherited geometric inputs in [#8002's count](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md) and the [line-restricted conversion](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/COUNT.md). [pcc:unverified]

## Near shells

For $0\le t\le47/2000$ take $Y=p^b H^\kappa\tau^{333/250}$, $y=b-333t/250$. Then $\log Y\asymp H$ and the [prime products](PRODUCTS.md) are available. Use the [angular majorant](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) or the constant one at the top. Its mean is $O(\tau^{7/3})$ and $N\ll\tau^{-7/9}<Y$ eventually. The absolute character costs weighted by dimension are $O(\tau^{-49/9})$. With $N^3$ inserted the strip exponent is $14/3+7/3=7$ and the core exponent $49/9+17/9=22/3$.

Take the exact top mean before bounding absolute errors. Use the [averaged dimensions](RETURNS.md) on every ordering twist and the bounded cost of the two constant twists as in [the trace comparison](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/TRACE.md). Including the loss in domination, the count of ground-field curve misses of the relevant kind in a shell is bounded up to a constant by
$$
 p^5 H^{\rho+A+o(1)}\tau^{7/3}/Y
 +p^4\tau^{-22/3}Y^{28/5+o(1)}
 +p^{7/2}\tau^{-22/3}Y^{10-z}H^{-\sigma_*/2+o(1)}
 +p^3\tau^{-49/9}Y^{10+o(1)}.
$$
At one this applies to the entire curve count. The first and third powers balance by
$$
 (11-z)b=3/2,\qquad \rho+A-\kappa=(10-z)\kappa-\sigma_*/2=E_\rho.
$$
The others save strictly more than $b$.

For classes discard $O(p^{3/2}+p^{1/10})$ exceptional polynomials as in the effective mass input of #8002. Else $L\gg p^3 W/L_2^3$. A failure without a listed hit supplies at least $L/2$ hyperelliptic sources of the required kind, with disjoint sources for distinct sign representatives. Divide by a constant times $p^3\tau/L_2^3$. The savings from two, omitting subpower factors, are
$$
 b+t/750,\qquad 1-28y/5-25t/3,\qquad
 3/2-(10-z)y-25t/3,\qquad 2-10y-58t/9 .
$$
The first and third start at $b$ and have slopes $1/750$ and greater than three. Thus their halving sums cost a bounded factor with uniform $H^{o(1)}$ absorbing $L_2^3$. The others have strict gaps at both ends.

## Intermediate misses

Use $d=1$ in both cases below, even for augmented failures. The same $k$ fits since $\log Y/H\le b$ and is bounded away from zero. The first gcd moment, domination and expansion now lose at most fixed powers of $H$. By the cellular alternative at eight the cost before angular summation is $D Y^{6+o(1)}$, since the full $B_0$ equals $(mn)^3 h$.

* For $47/2000\le t\le1/25$ set $y=1/7-10t/9$, $Y=p^y$. Again $N<Y$ eventually. At seven relax $Y^{10-z}N^3$ to $Y^{19/2}N^6$, using the joint $N^6$ angular cost $O(\tau^{-28/3})$ in the linked majorant. The mean, eight and seven after mass division save respectively $y+4t/3$, $1-6y-58t/9$, $3/2-19y/2-31t/3$. All equal $1/7+2t/9\ge1/7+47/9000>b$. The lower saving $2-10y-58t/9$ is larger.
* For $1/25\le t\le a=.16656$ use $y=.142-.85t$, $Y=p^y$ with $y\ge.000424$. Use [the strip polynomial](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md) of mean $O(\tau^2)$ and dimension cost $O(\tau^{-4})$. Use the cellular cost $O(D Y^{10+o(1)})$ for all weights at most seven, without a size condition on $N$. The three savings $y+t,1-6y-5t,3/2-10y-5t$ are at least $.148>b$.

## Small mass and hits

For large enough $p$ the entire new list lies below $p^{1/1000}$. Use that list itself for both short and full hits. In the [incidence calculation](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md) every failure with a hit still has at least $L/2$ hyperelliptic vertices with hyperelliptic image for the least hitting prime and least qualifying root. All upper sums over primes can be enlarged after selecting the actual hit. For $W>p^{-a}$ the ambient cost $O(q^6p^4)$ per prime gives class power at most $1+a+.007$ up to logs.

For $W\le p^{-a}$ the [box estimate](BOX.md) saves $8a/9>b$ for misses. For hits retain the following upper powers from the same incidence calculation, with $e=.862$ and $f=.84$.

* Below $p^{-e}$ the strict-triple powers are $3-4e/3,5/2-277e/250,2-e/2,3/2$.
* Above $p^{-f}$ unrestricted incidence costs $1+f+.007$. In between, off the endpoint clusters, the volume power is $3-29f/20+(21/40)(3/50)$ with the same three rounding powers evaluated at $f$.
* In the two endpoint clusters retain the sign-invariant condition at scale $p^{-3/50}$ and $\lfloor p^{1/50}\rfloor$ moves. The localized powers are $1+e+.007-.02,1/2+e+.013,e+.025$.

All these powers are strictly below $2-b$ as checked in [balance.rs](balance.rs). The strict gaps absorb the dyadic sums and all stated subpower costs. ∎
