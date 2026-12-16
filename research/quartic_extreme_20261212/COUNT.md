# Dividing by mass on the full range

Use the notation and test of [README.md](README.md), with $H=\log p$, $b_0=1/7$ and $b,\kappa$ from [#7964](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md). Write
$$
 \Delta=b-b_0,\qquad g=b_0+2\Delta/11,\qquad \lambda_0=1-2\kappa/11.
$$
We prove the exceptional count $O(p^{2-g}H^{\lambda_0}(\log H)^3)$. [pcc:unverified]

By the [effective mass comparison](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md) discard $O(p^{3/2}+p^{1/10})$ polynomials and use
$$
 L\gg p^3 W/(\log H)^3
$$
on the rest. Each failure supplies at least $L/2$ hyperelliptic curve classes by the first test. At a hit it also supplies at least $L/2$ incidence sources at its least hitting prime. These are disjoint across the chosen sextics. For hits through $p^\nu$ with $W\ge p^{-\beta}$, the [unrestricted incidence bound](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/DEGREE.md) therefore costs at most
$$
 O(p^{1+\beta+7\nu}(\log H)^3).
 \tag{1}
$$
All hits used in these estimates are within the original lists. Simple non-self-paired roots give the indicated neighbor type by the local lattice calculation in [#7943](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md).

## Small mass without an endpoint cluster

We need the number of strict integral cubic triples with
$$
 W\le p^{-21/25}
$$
for which neither endpoint contains all three roots at distance at most $p^{-3/50}$. Use the normalized coefficient volume in [#7961](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SMALL.md). In a size order of the four consecutive gaps $y_1\le y_2\le y_3\le y_4$, use $r_1=y_1/y_2,\ r_2=y_2/y_3,\ r_3=y_3/4$. Write $P_j,E_j$ for the numbers of pair and endpoint distances supported on the first $j$ gaps. Set $v_j=j+P_j$, $h_j=P_j+E_j/2$. The weight is comparable to $\prod r_j^{h_j}$ and the volume density to $\prod r_j^{v_j-1}$.

Take the sublevel power $29/20$. For each prefix $v_j-(29/20)h_j>0$ except when three selected gaps form a consecutive block at an endpoint. Indeed in the other prefixes each endpoint block has at most two gaps and has ratio $v/h\ge3/2$, as does every interior block of at most three gaps, by the block counts in #7961. In the exceptional case $v_3=6,h_3=9/2$, giving margin $-21/40$. The sum of those three endpoint gaps exceeds $p^{-3/50}$ by the noncluster condition. Hence $r_3\ge p^{-3/50}/12$. Integrating the power bound on the indicator now gives volume
$$
 \ll p^{-(29/20)(21/25)+(21/40)(3/50)}.
$$

The [trace mesh and interval rounding](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/BOUNDARY.md) apply with the same remainders. In the dyadic enlargement of a cell meeting this set, each of the nine distances changes by a bounded factor, so the sublevel and the two noncluster lower bounds hold with fixed multipliers. The fixed-trace supremum uses the unrestricted sublevel. The new lower constraints on the two extreme root distances preserve fixed semialgebraic complexity for the original region. Thus the four powers after rounding are
$$
 3-(29/20)(21/25)+(21/40)(3/50),\quad
 5/2-(277/250)(21/25),\quad 2-(21/25)/2,\quad 3/2 .
$$
The first is $1.8135$ and all are strictly below $2-g$ even with the fixed powers of $H$.

## All failures at or below $T=p^{-81/500}$

1. For $W\le p^{-43/50}$ count all strict triples by [#7961, equation (1)](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SMALL.md). The leading power $3-(4/3)(43/50)=139/75$ and the three remainders are strictly below $2-g$.
2. For the remaining failures without a hit through $p^{1/1000}$ use [#7961, equation (3)](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SMALL.md) uniformly up to $T$. The power is $2-18/125=1.856<2-g$ with factor $H^5$. In particular this includes later hits. The one-dimensional constant-coefficient sieve of that paper is no longer needed at this threshold.
3. Charge short hits at $W\ge p^{-21/25}$ by (1), costing power $1+21/25+7/1000=1.847$.
4. Of the remaining short hits discard nonclusters by the volume argument above. At a cluster apply [the localized incidence estimate](INCIDENCE.md) to all sources with the fixed polynomial. The endpoint condition is sign invariant. Sum over primes through $p^{1/1000}$ and divide by $p^{3-43/50}/(\log H)^3$. With $k=\lfloor p^{1/50}\rfloor$ the three powers are
$$
 1+43/50+7/1000-1/50,\qquad
 1/2+43/50+13/1000,\qquad
 43/50+25/1000 .
$$
The maximum is $1.847$. In this step (1) alone would give $1.867$, too large.

The strict gaps absorb all fixed logarithms. The auxiliary short list is common to the two original lists and is used only for charging failures.

## Large mass and the optimized crossing

At $W>T$ charge any listed hit by (1) with $\beta=81/500$ and $\nu=1/100$ or $1/22$. In both cases the power is strictly below $2-g$. For no-hit failures put
$$
 U=p^{-9\Delta/11}H^{-9\kappa/11}.
$$
Eventually $p^{-1/25}<U<1$. Above $U$ use the [unrestricted missed-curve estimate](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md) at mass $U$. The cost is
$$
 \ll (\log H)^3 p^{2-b} H^{1-\kappa}/U .
$$
For $p^{-1/25}<W\le U$ halve from $U$ in shells $\tau/2<W\le\tau$, clipping at the lower endpoint. The [near angular bound](ANGLES.md) divided by mass at $\tau/2$ sums geometrically to
$$
 \ll (\log H)^3 p^{2-b_0} H U^{2/9}.
$$
These expressions coincide at $p^{2-g}H^{\lambda_0}(\log H)^3$. This is the best crossing for these two bounds since one decreases in $U$ and the other increases.

For $T<W\le p^{-1/25}$ halve from $p^{-1/25}$ and clip the final shell at $T$. The [far angular calculation](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/SIEVE.md) applies including the upper endpoint by the same inequalities. At $t=-\log \tau/H$ the three savings are
$$
 3/22+13t/50,\qquad 1-18/22-4t/25,\qquad 3/22+16t/5 .
$$
Their minimum over $1/25\le t\le81/500$ exceeds $g$ strictly, so the shell count and logarithms are absorbed. This completes the proof. ∎
