# From the averaged trace to sign orbits

Put $H=\log p$, $\delta=1/\sqrt{10}$, $\xi=5\delta/4$ and
$$
 b=\frac{3/2}{11-2\delta},\qquad \kappa=\frac{1-\xi}{11-2\delta}.
$$
Use the test and notation of [README.md](README.md). We count failures on each unchanged prime list. As in [#7970](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/COUNT.md) the effective mass comparison discards $O(p^{3/2}+p^{1/10})$ polynomials, leaving $L\gg p^3 W/(\log H)^3$. A failed test supplies at least $L/2$ hyperelliptic classes, and at a hit at least $L/2$ incidence sources at its first hit. Sources are disjoint for distinct sign representatives. [pcc:unverified]

## The largest masses

For $0\le t=-\log\tau/H\le9/1000$ use
$$
 Y=p^b H^\kappa\tau^{33/25},\qquad y=b-33t/25 .
$$
The prime band of [AVERAGE.md](AVERAGE.md) fits even the shorter list since $0.069b<1/100$ and $y$ is uniformly positive. In particular $\log Y\asymp H$. Use [the fifteen-prime square](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) with these products. On an ordering twist, let $X_q$ count stable lines on the six-dimensional torsion, $s_q=1-X_q$, and multiply these functions across prime sets. With $J$ members the statistic is
$$
 J^{-2}\sum_I X_I^2\left(\sum_{m\supseteq I}s_{m\setminus I}\right)^2.
$$
The subsets include the empty set. A miss with separable integral sextic admits eigenlines only at primes dividing its discriminant. It therefore has boundedly many contributing subsets, since the discriminant is $O(p^{15})$. Cauchy and $X_q+s_q=1$ give a fixed positive lower bound. On independent multiplier-$p$ cosets the mean is $5^{15}/J$ by centering and the first two line moments one and three.

Use the [positive angular majorant](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) of $W\le\tau$ with coefficients $c_\lambda$, or the constant one for $\tau=1$ to include all masses. With $D$ the character dimension and $N=1+|\lambda|$,
$$
 c_0\ll\tau^{7/3},\quad
 \sum |c_\lambda|D\ll\tau^{-49/9},\quad
 \sum |c_\lambda|D N^3\ll\tau^{-22/3}.
$$
Indeed for strip and core the respective exponents with $N^3$ are $14/3+3(7/9)=7$ and $49/9+3(17/27)=22/3$. The maximum $N\ll\tau^{-7/9}$ is below $Y$.

As in [#7970's trace argument](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/COUNT.md), apply the geometric main term from finite monodromy and algebraic density on the finite kernel. It vanishes for a nontrivial angular type. Use the exact mean before taking absolute errors. For each ordered pair the expansion has bounded absolute coefficient sum and contains only submultisets of the prime occurrences. Apply [the averaged dimension bounds](AVERAGE.md) to the normalized compact weights eight, seven and below, multiplying by $p^4,p^{7/2},p^3$ respectively. These bounds apply to either dual, and the pointwise upper envelopes in that proof are independent of the deletion choice. Passing to ordering twists preserves weights and dimensions after finite extension. Twice the sum over the fixed set of ordering twists covers all ground-field curve classes for this nonnegative statistic, since the common sign is invisible and the genus-zero form is split. We obtain the curve bound
$$
 \ll p^5H\tau^{7/3}/Y
   +p^4 H\tau^{-22/3} Y^{117/20}
   +p^{7/2} H^\xi\tau^{-22/3}Y^{10-2\delta}
   +p^3\tau^{-49/9}Y^{10}.
$$

Divide by mass in a shell $\tau/2<W\le\tau$. The first shell can include $W>1$ and the last can be clipped. Apart from the common $(\log H)^3$, the savings from $p^2$ and exponents of $H$ are

| Term | Saving | Log power |
|---|---|---|
| Mean | $b+t/75$ | $1-\kappa$ |
| Eight | $1-117y/20-25t/3$ | $1+117\kappa/20$ |
| Seven | $3/2-(10-2\delta)y-25t/3$ | $\xi+(10-2\delta)\kappa$ |
| Lower | $2-10y-58t/9$ | $10\kappa$ |

The mean and seven agree in both powers at zero by $(11-2\delta)b=3/2$ and $(11-2\delta)\kappa=1-\xi$. The slope at seven exceeds three. At eight the minimum at the right endpoint exceeds $b+0.003$ and the lower term has strict room. These follow from $0.31622776<\delta<0.31622777$ and $0.14468227<b<0.14468230$. Halving shells therefore sum geometrically for the two active terms, while strict power gaps absorb all remaining logarithms. Taking $Y$ at a larger power for $\tau=1$ would lose at weight seven. The two logarithmic exponents similarly move in opposite directions if $\kappa$ changes.

## Transition to small mass

Let $\alpha=163/1000$, $T=p^{-\alpha}$. For any listed hit with $W>T$ the [unrestricted incidence charge](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/COUNT.md) has power at most $1+\alpha+7/22<2-b$ up to logarithms. For misses use the preceding calculation and these two further ranges.

* For $9/1000\le t\le1/25$ the [angular estimate of #7967](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) has saving at least $1/7+2(9/1000)/9>b$ after division by mass.
* For $1/25\le t\le\alpha$ use [the unoptimized fourteen-prime calculation](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md) with $o=3/22$ and $Y=p^y$, $y=o-83t/100$. Its proof up to the three-term bound only requires a uniformly positive $y$ with $0.073y<1/100$, which holds even at the new endpoints. The mean, eight and combined lower weights after division give
$$
 y+11t/10=o+27t/100,\qquad
 1-6y-26t/5=1-6o-11t/50,\qquad
 3/2-10y-26t/5=o+31t/10.
$$
Each is strictly above $b$ throughout. All fixed logarithms and the number of shells are harmless in these two ranges.

## Moving the short-miss cutoff

The previous threshold $81/500$ would leave a saving of just $0.144$. For the new $T$ we need
$$
 \#\{W\le T,\ \text{no hit through }p^{1/1000}\}
 \ll p^2 T^{8/9}H^5
$$
for the relevant strict integral cubics with separable sextics. Here are the changes to [#7961's two-center argument](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SMALL.md). With floor $\rho=T^2$ and scale parameter $Q=c p\sqrt{d_0 g s e_0}$ of that proof,
$$
 \sqrt p\,\rho=p^{0.174},\qquad p\rho^3=p^{0.022},\qquad
 Q\gg p T^4=p^{0.348}>p^{0.34}.
$$
The first two inequalities control the mesh and the last-width tests in both shears, namely $p d_0 g s/e_0\gg p\rho^3$ and $p s^2 D_1/D_2\ge p D_1/g\gg p\rho^3$. The other width and determinant tests are independent of this change by [the covering calculation](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/COVER.md).

For clarity, the [box argument](https://github.com/isogeny-labs/crypto/blob/9139e930614c5f2c6f11aadd15a3863b3ac7e99d/research/quartic_tilt_20261212/BOX.md) extends to $p^{0.34}\le Q\le p$. Choose a fixed number $k>2000$ of primes per modulus, each in $[Q^{1/(2k)},Q^{2/k}]$, so all exceed a fixed power of $p$ and lie below the short cutoff. The number of discriminant primes in the band stays bounded and $\log Q\asymp H$. For distinct moduli $m,n\le Q/10$ and $d'=(m,n)$ the lifted determinant has size at most $(mn/d')^2/Q^2<mn/(d')^2$ and is divisible by $mn/(d')^2$. The squarefree-part count is still $O((Q/d')\log Q)$ since both upper bounds $Z,\sqrt{XZ}$ there are at most $Q/d'$. The $d'^2$ lifting multiplicity and the diagonal and proper divisor estimates use no stronger threshold. Thus the cost per four-scale tuple remains $O(p^2 T^{8/9}H)$, giving the displayed bound. Its power saving $8\alpha/9$ exceeds $b$ by over $0.000206$.

For $W\le T$ this handles all short misses, including later hits. The other parts of [#7967's small-mass proof](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/COUNT.md) have unchanged bounds. At $W\le p^{-43/50}$ count all triples with power $139/75$ or less. Short hits at $W\ge p^{-21/25}$ cost power $1.847$. In between, nonclusters cost at most $1.8135$ and the [localized incidence estimate](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/INCIDENCE.md) at clusters gives powers $1.847,1.373,0.885$. All are strictly below $2-b$. This proves the proposed bound. ∎
