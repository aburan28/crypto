# Uniform count and remaining ranges

Use [the test and constants](README.md) and $\mathcal E=\exp(O(H/(gL)))$. All counts below allow this factor. To handle the nonbinding terms it is convenient to check the larger interval $11.98\le g\le15$. The [two binding rank terms](PREFIX.md) use $g\ge g_*$ throughout. [pcc:unverified]

## Sieve and harmonic inputs

Use [ordered prime sampling](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/SLOTS.md) at $Y=p^y$, $1/70000\le y\le1$. With $G=gL$ and $P=H^g$, the number of factors is $k=\lceil(\log Y)/(G-3)\rceil$. The construction with deviations of size one to two opposite to the accumulated log error and a final fresh dyadic completion still has all primes in $[e^{-7}P,P]$. Rounding shifts the log center by $O(G^2/\log Y)=o(1)$. At every attainable prefix each specified fresh prime $q$ has conditional probability at most $C_1G/q$ by the effective prime theorem on fixed ratios. Removing $O(H/G)$ primes is negligible since $P\ge H^{11.98}$.

For $m$ drawn from this distribution, summing over injections of $j$ specified prime factors of $e$ gives
$$
 \Pr(e\mid m)\le (C_2H)^j/e\le\mathcal E Y^u/e
$$
when $j\le k$, and the probability is zero for longer products. Indeed $k\log(C_2H)\le u\log Y+O(H/G)$. With $\nu_m$ the product masses, $\sum_m\nu_m^2\le\mathcal E Y^{-1+u}$. For two independent draws, conditioning on the first gives
$$
 \mathbf E((m,n)^\theta\mid m)\le\prod_{q\mid m}(1+C_2H q^{\theta-1}).
$$
This is bounded by $\mathcal E Y^u$ at one and by $1+o(1)$ for $0\le\theta\le1/2$ as $kH P^{-1/2}=o(1)$. For any fixed set of $O(H/G)$ bad primes the number $j_0$ selected satisfies $\mathbf E(7^{j_0}-1)\le(1+O(H/P))^k-1=o(1)$, as required for [the layer calculation](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/LAYERS.md).

Use the [original square](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/SLOTS.md) with the number $X_q$ of stable lines, $s_q=1-X_q$ and multiplicative notation on prime sets,
$$
 \sum_I X_I^2\left(\sum_{I\mid m}\nu_m s_{m/I}\right)^2.
$$
On a separable miss any band prime with a stable line divides the nonzero sextic discriminant by symplectic pairing. Its polynomial height bounds the number of such primes by $O(H/G)$. Thus $\mathcal E$ bounds the support of the outer sum and the expansion of $1=X_q+s_q$ gives domination up to $\mathcal E$ by Cauchy. Different members have a centered singleton in the independent multiplier cosets. The line moments one and three give exact mean $5^k\sum_m\nu_m^2$.

Apply [the trace comparison](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/TRACE.md) as in [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/COUNT.md). All primes are eventually below $p^{1/22}$, giving the same prime-to-$p$ comparison for the finite orders. The level-two CRT image and dense finite kernel give the exact independent top mean for the constant angular type and zero there for other types. Take this before absolute errors on each ordering twist. Twist multiplicities, fixed-depth cellular operations, local constants, retention and deletion choices cost at most $\mathcal E$. The normalized compact weights outside the top term are at most eight.

## Dimension audit

Write $D_0$ for angular dimension and $N_0$ for one plus partition size. For $N_0\le Y$ the averaged dimension estimates up to $\mathcal E$ are
$$
 D_0N_0^3Y^{10-z}\quad(7),\qquad
 D_0N_0^3Y^{28/5+u}\quad(8),\qquad D_0Y^{10}\quad(\le6).
$$
For unrestricted $N_0$, use $D_0Y^{6+u}$ at eight and $D_0Y^{10}$ below eight by the cellular alternatives in [#8007](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md). Here are the uniformity checks for the larger $u$.

* The full label bound at eight before oscillatory improvement is $(mn)^3h$ with $h=(m,n)$. The boundary ratios after restoring all deletions at seven and eight are $(mn)^4h$ and $(mn)^{5/2}h^{3/2}$. By the first moment and $h\le Y$ the latter average at most $\mathcal E Y^{8+u}$ and $\mathcal E Y^{11/2+u}$. The period bound $4Y^2$ on the integrated systems and common truncation for $N_0\le Y$ are unchanged.
* At seven take the [same radii](PREFIX.md) and range weight $U^{\lambda/C}$ for $U\le h<2U$. Identity uses $\lambda/C<1/2$. Minus identity costs at most $\mathcal E Y^6$ before that weight. The [two-lift cutoff](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/PRODUCTS.md) for transvections is $O(YU^{-\lambda/v})$. The exact sum of $ab/[a,b]^2$ for $a\mid m,b\mid n$ equals $2^{\omega(h)}\prod_{q\mid mn}(1+1/q)$. The [line integral](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/RETURNS.md) gives decay $U^{-\lambda(2/v-1/C)}$ with exponent below $-1/2$, covering the shared levels.
* Use the unchanged moving-plane, unipotent plane and regular flag integrals, retaining the pairing divisor at the moving level and the three inverse level sums with powers $-2,-1,-2$. The powers after paying the two independent exceptional divisors are $9.5+2u$, $6+(2+1/\sqrt2)v/2.1+2u$, $6+(\sqrt5+.1)v/2.1+2u$. They remain below ten, and the rates exceed $1/C$. The other ranks are exactly [the sparse calculation](PREFIX.md).
* At eight keep the old radius $.400C\log Y$. Global signs cost $\mathcal E Y^{6+u}$ before evaluation. For signed noncentral unipotents prescribe the common divisor and the scalar products in the residual quotients. Retain the common signed principal level $j$ and sum $j^2/h$ over multiples of $j$ against the three inverse powers $j^{-2},j^{-3},j^{-4}$. Otherwise two nonzero signed second minors control the exceptional products. Use the [original-center packing](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md) at $2.5\log j$ separately in at most $2^{2k}$ sign patterns. The two resulting powers are at most $4+(2+1/\sqrt2)(.400)C/2.1+2u$ and $3+2.2(.400)C+2u$, both below six. Evaluation saves $Y^{-.400}$.

## Angular shells and class division

Let $W$ be as in [CLUSTERS.md](CLUSTERS.md). Use halving shells with upper endpoint $\tau=p^{-t}$, clipped at the cuts below, with one for the entire top range including $W>1$. Use the [effective mass and incidence inputs](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md). For classes discard $O(p^{3/2}+p^{1/10})$ exceptional polynomials. Else $V\gg p^3W/L^3$. Each failure without a hit supplies at least $V/2$ hyperelliptic sources of the chosen polynomial, disjoint across representatives. Divide by a constant times $p^3\tau/L^3$ on a shell.

For $0\le t\le.020$ put $y=\beta-4t/3$. The [sharp polynomial](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) has mean $O(\tau^{7/3})$, dimension cost $O(\tau^{-49/9})$ and dimension times $N_0^3$ cost $O(\tau^{-22/3})$ by the separate strip and core bounds. Here $N_0\ll\tau^{-7/9}<Y$ eventually. Use the constant one at the top. The curve cost up to $\mathcal E$ is
$$
 p^5\tau^{7/3}Y^{-1+u}+p^4\tau^{-22/3}Y^{28/5+u}
 +p^{7/2}\tau^{-22/3}Y^{10-z}+p^3\tau^{-49/9}Y^{10}.
$$
At one this covers all separable curve misses. The leading savings from five coincide at $B=(1-u)\beta=3/2-(10-z)\beta$. After class division the savings from two are
$$
 B+4ut/3,\quad 1-(28/5+u)y-25t/3,\quad
 B+(4(10-z)/3-25/3)t,\quad 2-10y-58t/9 .
$$

For $.020\le t\le1/25$ put $y=1/7-10t/9$. Use the cellular alternative at eight and the relaxed dimension factor $N_0^6 Y^{19/2}$ at seven since $N_0<Y$ eventually. The corresponding angular cost is $O(\tau^{-28/3})$. The mean and eight give equal savings. The three distinct savings are
$$
 1/7+2t/9-uy,\qquad 3/2-19y/2-31t/3,\qquad 2-10y-58t/9.
$$
At $14\le g\le15$ one may also use $.021$ for the transition. This is the separate simpler route of [PREFIX.md](PREFIX.md).

For $1/25\le t\le\alpha=.18530+.133u$ put $r_0=\min(t,.16665)$ and $y=(1-6r_0)/7\ge1/70000$. Use [the strip polynomial](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md) at $p^{-r_0}$ with mean $O(p^{-2r_0})$, dimension cost $O(p^{4r_0})$ and the unrestricted cellular bounds. The savings are
$$
 (1-u)y+2r_0-t=1-(6+u)y-4r_0-t,\qquad
 3/2-10y-4r_0-t.
$$
Below $p^{-\alpha}$ use the two boxes and the localized angular bound of [CLUSTERS.md](CLUSTERS.md).

## Listed hits and uniform checks

All primes are eventually below $p^{1/1000}$. At the actual least hit and least qualifying root a failure supplies at least $V/2$ hyperelliptic vertices with hyperelliptic image. Enlarge upper sums only after that selection. The [incidence calculation](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md) gives power $1+\alpha+.007$ above $p^{-\alpha}$. At smaller mass keep $e=.862$, $f=.84$.

* Below $p^{-e}$ use $3-4e/3$, $5/2-277e/250$, $2-e/2$, $3/2$ for strict triples.
* Above $p^{-f}$ use $1+f+.007$. In between, outside the incidence clusters at scale $p^{-3/50}$ use $3-29f/20+(21/40)(3/50)$ and the last three rounding powers evaluated at $f$.
* For those incidence clusters keep the sign-invariant localized count with $\lfloor p^{1/50}\rfloor$ moves. The powers are $1+e+.007-.02$, $1/2+e+.013$, $e+.025$.

As in [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/COUNT.md), from the [outward enclosure](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/endpoint.txt) use $B\le.147958-.1333u$, $\beta\le.147958+.0148u$. In the near eight comparison use the latter majorant and in the product $u\beta$ use its maximum times $u$. This gives bounds affine separately in $t,u$. For the simpler transition the eight lower bound at $.021$ is concave in $u$ and so also minimized at an endpoint. For the capped strip interval take $t=\alpha$. The two active slopes are nonnegative. For the mesh savings $S(d_0)$ the difference from the affine majorant of $B$ is decreasing since $d_0'\le.133$, $d_0\le.213$ and $\delta'\ge2/3$. Thus the [rational ledger](ledger.rs) checks the continuum by endpoints. The nonbinding comparisons have strict gaps, and the two balanced rank terms allow equality with loss $\mathcal E$. Fixed logarithms and dyadic sums fit that same loss, giving the stated uniform exponents. ∎
