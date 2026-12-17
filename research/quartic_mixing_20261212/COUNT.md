# From the averaged dimensions to the two lists

Write $H=\log p$, $W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}$ for $\sqrt p\,x_i$ the roots of the real cubic $h$ in [README.md](README.md). Set
$$
 \alpha=327/2000,\qquad v=4049/2000,\qquad t=-\log\tau/H .
$$
We update [#7978](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/COUNT.md) with the new [averaged dimensions](AVERAGE.md) and the same $\delta$. We follow [the class reduction of #7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/COUNT.md), recording the dependence on the new power. [pcc:unverified]

## The near shells

On $0\le t\le21/2000$ use the [fifteen-prime square](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) with
$$
 Y=p^b H^\kappa\tau^{33/25},\qquad y=b-33t/25 .
$$
Since $0.0685b<1/100$ and $y$ is uniformly positive, all primes in the band of powers $[0.064,0.0685]$ of $Y$ fit both lists and $\log Y\asymp H$. The former upper endpoint fails since $0.069b>1/100$. The [revised divisor estimates](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md) preserve all moments used here. The square dominates a positive constant on misses with separable sextic. The only band primes admitting stable lines on a miss divide the nonzero sextic discriminant and hence there are boundedly many. The independent coset mean is $5^{15}$ divided by the number of products, of order $H/Y$ for the mean, by centering on unequal members and the moments one and three on each common prime.

Use [the angular majorant](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) of $W\le\tau$ or the constant one at $\tau=1$. The mean costs $O(\tau^{7/3})$ and the character sums weighted by dimension and by dimension times $N^3$ respectively cost $O(\tau^{-49/9})$ and $O(\tau^{-22/3})$. The latter comes from the maximum of the strip and core exponents $7,22/3$. Here $N\ll\tau^{-7/9}$ is below $Y$ even at the lower end of the mass range.

Take the exact mean using [the normalized trace reduction](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/COUNT.md) and apply [the new dimension bounds](AVERAGE.md) to the errors. The absolute coefficient sum per ordered product pair is bounded and every term is covered by the deletion estimates. Finite monodromy and algebraic density on the finite kernel give the same main term. Ordering twists preserve dimensions and weights after finite extension. All unordered branch configurations are included by summing over these twists and allowing the two constant twists, since the geometric signs are invisible here. The resulting curve bound is
$$
 \ll p^5 H\tau^{7/3}/Y
 +p^4 H\tau^{-22/3}Y^{146/25}
 +p^{7/2} \tau^{-22/3}Y^{10-v\delta}
 +p^3\tau^{-49/9}Y^{10}.
$$
At one this gives the unrestricted missed-curve estimate.

By [the effective mass input](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md), discard $O(p^{3/2}+p^{1/10})$ polynomials and use $L\gg p^3 W/(\log H)^3$ on the remainder. A failure supplies at least $L/2$ ground-field hyperelliptic classes with the chosen polynomial. Distinct sign representatives have disjoint sources. On each halving shell $\tau/2<W\le\tau$ the resulting savings from $p^2$ for failures without a hit are as follows, apart from the common factor $(\log H)^3$.

| Term | Saving | Power of $H$ |
|---|---|---|
| Mean | $b+t/75$ | $1-\kappa$ |
| Eight | $1-146y/25-25t/3$ | $1+146\kappa/25$ |
| Seven | $3/2-(10-v\delta)y-25t/3$ | $(10-v\delta)\kappa$ |
| Lower | $2-10y-58t/9$ | $10\kappa$ |

The two active terms agree at zero because $(11-v\delta)b=3/2$ and $(11-v\delta)\kappa=1$. Their slopes are $1/75$ and greater than three. At eight the minimum is at $21/2000$ and exceeds $b+0.00081$. The lower contribution has a strict power margin too. These checks use $0.327883509<\delta<0.327883510$ and $0.14512103<b<0.14512104$. Thus the two active terms sum geometrically and all other fixed logs are absorbed. At one include $W>1$ and clip the final shell. The log power balances the two opposite slopes in the choice of $\kappa$ at the power endpoint.

## Intermediate shells

For all listed hits with $W>p^{-\alpha}$ the unrestricted incidence charge has power at most $1+\alpha+7/22<2-b$, up to logs. Indeed a failed test supplies at least $L/2$ incidence sources at its least hit and [the ambient bound](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/DEGREE.md) costs $O(q^6p^4)$ per prime.

For the remaining misses use [#7967's earlier near bound](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) on $21/2000\le t\le1/25$. Its minimum saving after mass division is $1/7+7/3000>b+0.000069$. Starting at $1/100$ as in #7978 would leave just $1/7+2/900<b$.

On $1/25\le t\le\alpha$ keep the [fourteen-prime trace bound before optimization](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md) with $o=3/22$ and $y=o-83t/100$. The minimum of $y$ is positive and $0.073o<1/100$. The three savings are
$$
 o+27t/100,\qquad 1-6o-11t/50,\qquad o+31t/10 .
$$
All are strictly above $b$, including at the far endpoint. The fixed log factors and the number of shells are absorbed.

## Smaller masses

For $W\le T=p^{-\alpha}$ we need the power of the short-miss estimate to improve as well. The old threshold gave $8(163/1000)/9<b$. Keeping #7976's threshold, the [two-center proof in #7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/COUNT.md) still gives
$$
 \#\{W\le T,\ \text{no hit through }p^{1/1000}\}
 \ll p^2 T^{8/9}H^5
$$
for the relevant strict cubics. In its notation the scale floor $\rho=T^2$ has $\sqrt p\,\rho=p^{0.173}$ and $p\rho^3=p^{0.019}$. These are the mesh and lower width tests for the two integral shears. The parameter $Q\gg pT^4=p^{0.346}$ still exceeds $p^{0.34}$, the lower threshold justified there for the box lemma. The middle widths, determinant ratios and four-scale cancellation of [the two-center cover](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/COVER.md) do not change. The resulting saving $8\alpha/9$ exceeds $b+0.00021$. This includes any later hits.

The [other small-mass terms](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/COUNT.md) are unchanged. Count all triples below $p^{-43/50}$ by power $139/75$. Charge short hits above $p^{-21/25}$ by power $1.847$. In the band between these thresholds nonclusters cost power at most $1.8135$, and extreme clusters cost powers $1.847,1.373,0.885$ by [localized incidence](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/INCIDENCE.md). All are strictly below $2-b$. These auxiliary subdivisions preserve the least-hit convention on both original lists. This proves the proposed bound. ∎
