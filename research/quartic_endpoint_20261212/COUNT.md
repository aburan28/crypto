# Summing the angular count at the finite endpoint

Use $H=\log p$, the constants of [README.md](README.md) and the parameters of [WEIGHT.md](WEIGHT.md). On an ordering twist let $X_q$ count stable lines on the six-dimensional torsion, $Z=\prod X_q^{e_q}$, $\nu$ denote expectation on independent multiplier-$p$ cosets and $\chi_\lambda$ the central-even angular character of normalized Frobenius. The proposed trace estimate is [pcc:unverified]
$$
 \sum_x\chi_\lambda(g_x)Z(x)=
 \mathbf 1_{\lambda=0}p^5\nu(Z)+O\left(D\left[
 p^4N^6 B M^{-1/10}+
 p^{7/2}N^6 A M^{-\delta}(\log(2M))^{2\delta}+p^3 A
 \right]\right).
$$
Indeed [#7961's trace calculation](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SIEVE.md) uses density on the finite kernel for the main term. Duality takes the two ordinary degrees in (1) of [WEIGHT.md](WEIGHT.md) to normalized compact weight eight. The next two contributions there at ordinary weight $w+3$ give compact weight seven. Lower terms use the fixed cellular bound. All ordering twists split over finite extensions, preserving weights and dimensions. For a sign-invariant nonnegative statistic count curve classes by twice the sum over ordering twists as in that proof.

## Near the largest masses

Take $p^{-1/500}\le\tau\le1$ and use the [positive majorant](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) of $W\le\tau$. At $\tau=1$ we may use the constant one and count every mass. The character coefficients satisfy
$$
 c_0\ll\tau^{7/3},\quad
 \sum |c_\lambda|D\ll\tau^{-49/9},\quad
 \sum |c_\lambda|D N^6\ll\tau^{-28/3}.
$$
Use the [fifteen-prime square](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) with
$$
 Y=p^b H^\kappa\tau^{6/5}.
$$
The band $[0.064,0.069]$ in powers of $Y$ fits both lists since $0.069 b<1/100$, with uniformly positive lower power. Its $\asymp Y/H$ products $m$ are squarefree and lie in $[Y/2,Y]$. The square dominates by a fixed positive constant on misses with separable sextic. Indeed the primes admitting eigenlines on a miss divide its nonzero discriminant, leaving boundedly many relevant subsets. Expansion with the centered singles $1-X_q$ gives coset mean $5^{15}$ divided by the family size. Use this mean before bounding the errors.

With $h=(m,n)$, the costs for each pair, including deletions by expansion, are bounded by
$$
 (mn)^{29/10}h^{11/10},\qquad
 (mn)^{5-\delta}h^\delta,\qquad
 (mn)^5 .
$$
On a repeated prime the radical contains the prime once. The averages of $h^{11/10}$ and $h^\delta$ cost $O(Y^{1/10}H)$ and $O(1)$ by the proper divisor and diagonal estimates there. Thus the curve count costs
$$
 \ll p^5 H\tau^{7/3}/Y
 +p^4 H\tau^{-28/3}Y^{59/10}
 +p^{7/2} H^{2\delta}\tau^{-28/3}Y^{10-2\delta}
 +p^3\tau^{-49/9}Y^{10}.
$$

By [the effective mass comparison](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md) discard $O(p^{3/2}+p^{1/10})$ polynomials and use $L\gg p^3 W/(\log H)^3$. A failed test supplies at least $L/2$ hyperelliptic classes, disjoint for distinct sign representatives. On $\tau/2<W\le\tau$ divide by the lower mass. Put $t=-\log(\tau)/H$, $y=b-6t/5$. Omitting the common $(\log H)^3$, the savings from $p^2$ and powers of $H$ are

| Term | Power saving | Log power |
|---|---|---|
| Mean | $b+2t/15$ | $1-\kappa$ |
| Eight | $1-59y/10-31t/3$ | $1+59\kappa/10$ |
| Seven | $3/2-(10-2\delta)y-31t/3$ | $2\delta+(10-2\delta)\kappa$ |
| Lower | $2-10y-58t/9$ | $10\kappa$ |

The mean and weight seven agree at zero in both powers since
$$
 (11-2\delta)b=3/2,\qquad (11-2\delta)\kappa=1-2\delta.
$$
The slope at seven exceeds one. At eight the minimum is at $t=1/500$ and exceeds $b+0.006$. The lower term has strict room as well. These inequalities follow already from $0.25843<\delta<0.25845$ and $0.14308<b<0.14309$. Hence the active terms sum geometrically on halving shells, and the other terms absorb any fixed logarithms. Use the constant polynomial at the first step to include $W>1$, and clip the last shell. The lost mass factor costs no further power of $H$.

## Remaining range

The earlier estimates can now be used without endpoint modifications. We give the margins because the target here is stronger than the one in [#7967](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/COUNT.md).

* From $t=1/500$ through $1/25$ use [#7967's near estimate](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) with its own scale $p^{1/7}\tau^{10/9}$. Its saving after mass division is at least $1/7+2/(9\cdot500)>b$. Retaining the new weight-eight term up to $1/25$ instead would lose the margin.
* Through $t=81/500$ the [far estimate](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SIEVE.md) gives the minimum of $3/22+13t/50$, $1-18/22-4t/25$ and $3/22+16t/5$, uniformly greater than $b$. These shell counts and logs are absorbed. For any listed hit above mass parameter $p^{-81/500}$ the unrestricted incidence charge is at most power $1+81/500+7/22$ up to log factors.
* For $W\le p^{-81/500}$ use [the small-mass division](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/COUNT.md). Below $p^{-43/50}$ the volume bound has power $139/75$. Short misses through $p^{1/1000}$ cost power $2-18/125=1.856$, including later hits. Short hits at $W\ge p^{-21/25}$ cost $1.847$. Below this threshold in the remaining band the noncluster volume costs $1.8135$ or less, while [localized incidence](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/INCIDENCE.md) costs powers $1.847,1.373,0.885$. All are strictly below $2-b$. The short cutoff only groups failures of the unchanged test.

This proves the proposed class bound, with the mass lower bound accounting for the remaining $(\log\log p)^3$. Raising the power of $Y$ at $\tau=1$ would reduce the weight-seven saving below $b$. This is a limit of the displayed estimates. ∎
