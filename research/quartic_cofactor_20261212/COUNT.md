# Uniform counts for powers ten through twelve

Use [the test and constants](README.md), $1/12\le u\le1/10$ and $\mathcal E=\exp(O(H/(gL)))$. We check the changes to [#8012's count](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/COUNT.md). Fixed log powers and dyadic sums are absorbed by $\mathcal E$. [pcc:unverified]

## Sieve and harmonic inputs

Use [ordered prime sampling](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/SLOTS.md) at $Y=p^y$, $1/70000\le y\le1$. With $G=gL$ and $P=H^g$, the number of factors is $k=\lceil(\log Y)/(G-3)\rceil$. The construction with deviations of size one to two opposite to the accumulated log error and a final fresh dyadic completion still has all primes in $[e^{-7}P,P]$. Rounding shifts the log center by $O(G^2/\log Y)=o(1)$. At every attainable prefix each specified fresh prime $q$ has conditional probability at most $C_1G/q$ by the effective prime theorem on fixed ratios. Removing $O(H/G)$ primes is negligible since $P\ge H^{10}$.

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
* At seven take the [new radii](COFACTOR.md) with $\lambda=3/2$ and range weight $U^{\lambda/C}$ for $U\le h<2U$. Identity uses $\lambda/C<1/2$. Minus identity costs at most $\mathcal E Y^6$ before that weight. The [two-lift cutoff](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/PRODUCTS.md) for transvections is $O(YU^{-\lambda/v})$. The exact sum of $ab/[a,b]^2$ for $a\mid m,b\mid n$ equals $2^{\omega(h)}\prod_{q\mid mn}(1+1/q)$. The [line integral](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/RETURNS.md) gives decay $U^{-\lambda(2/v-1/C)}$ with exponent below $-1/2$, covering the shared levels.
* Use the unchanged moving-plane, unipotent plane and regular flag integrals, retaining the pairing divisor at the moving level and the three inverse level sums with powers $-2,-1,-2$. The powers after paying the two independent exceptional divisors are $9.5+2u$, $6+(2+1/\sqrt2)v/2.1+2u$, $6+(\sqrt5+.1)v/2.1+2u$. They remain below ten, and the rates exceed $1/C$. The other ranks are exactly [the cofactor and determinant calculation](COFACTOR.md).
* At eight keep the old radius $.400C\log Y$. Global signs cost $\mathcal E Y^{6+u}$ before evaluation. For signed noncentral unipotents prescribe the common divisor and the scalar products in the residual quotients. Retain the common signed principal level $j$ and sum $j^2/h$ over multiples of $j$ against the three inverse powers $j^{-2},j^{-3},j^{-4}$. Otherwise two nonzero signed second minors control the exceptional products. Use the [original-center packing](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md) at $2.5\log j$ separately in at most $2^{2k}$ sign patterns. The two resulting powers are at most $4+(2+1/\sqrt2)(.400)C/2.1+2u$ and $3+2.2(.400)C+2u$, both below six. Evaluation saves $Y^{-.400}$.

## Angular shells and class division

Let $W$ be as in [STRIPS.md](STRIPS.md). Use halving shells with upper endpoint $\tau=p^{-t}$, clipped at the cuts below, with one for the entire top range including $W>1$. Use the [effective mass and incidence inputs](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md). For classes discard $O(p^{3/2}+p^{1/10})$ exceptional polynomials. Else $V\gg p^3W/L^3$. Each failure without a hit supplies at least $V/2$ hyperelliptic sources of the chosen polynomial, disjoint across representatives. Divide by a constant times $p^3\tau/L^3$ on a shell.

For $0\le t\le.01855$ put $y=\beta-4t/3$. The [sharp polynomial](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) has mean $O(\tau^{7/3})$, dimension cost $O(\tau^{-49/9})$ and dimension times $N_0^3$ cost $O(\tau^{-22/3})$ by the separate strip and core bounds. Here $N_0\ll\tau^{-7/9}<Y$ eventually. Use the constant one at the top. The curve cost up to $\mathcal E$ is
$$
 p^5\tau^{7/3}Y^{-1+u}+p^4\tau^{-22/3}Y^{28/5+u}
 +p^{7/2}\tau^{-22/3}Y^{10-z}+p^3\tau^{-49/9}Y^{10}.
$$
At one this covers all separable curve misses. The leading savings from five coincide at $B=(1-u)\beta=3/2-(10-z)\beta$. After class division the savings from two are
$$
 B+4ut/3,\quad 1-(28/5+u)y-25t/3,\quad
 B+(4(10-z)/3-25/3)t,\quad 2-10y-58t/9 .
$$

For $.01855\le t\le1/25$ put $y=1/7-10t/9$. Use the cellular alternative at eight and the relaxed dimension factor $N_0^6 Y^{19/2}$ at seven since $N_0<Y$ eventually. The corresponding angular cost is $O(\tau^{-28/3})$. The mean and eight give equal savings. The three distinct savings are
$$
 1/7+2t/9-uy,\qquad 3/2-19y/2-31t/3,\qquad 2-10y-58t/9.
$$

For $1/25\le t\le\alpha=.18530+.133u$ put $r_0=\min(t,.16665)$ and $y=(1-6r_0)/7\ge1/70000$. Use [the strip polynomial](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md) at $p^{-r_0}$ with mean $O(p^{-2r_0})$, dimension cost $O(p^{4r_0})$ and the unrestricted cellular bounds. The savings are
$$
 (1-u)y+2r_0-t=1-(6+u)y-4r_0-t,\qquad
 3/2-10y-4r_0-t.
$$

## Small-mass misses

Take $\gamma=.2214$, $w=.0036$. At depths $t=\alpha$ and $t=\gamma$ use [the two-center mesh](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md) with $\rho=p^{-2t}$. For completeness let $j_0,s_0,l,r_1$ be the short gap, span and the two endpoint distances, floored at $\rho$ and rounded up dyadically. Write
$$
 A_0=\max(l,j_0),\quad B_1=\max(r_1,s_0),\quad C_1=\max(l,s_0),\quad
 M=\min(A_0,B_1),\quad d=\min(l,j_0),\quad e=\min(r_1,s_0),\quad
 x=\sqrt{d j_0 s_0 e}.
$$
Use $Q=cpx$ and $R=Q^{3/(3-u)}$. The [layer proof](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/LAYERS.md) still works for $Q>p^{.11}$ because the prime estimates require only $p^{1/70000}\le R\le p$ and all divisor counts of polynomial-height integers are $\mathcal E$ for bounded $g$. The exceptional-prime moment was checked above. The inequalities for the widths are as follows.

* Rounding is admissible since $\sqrt p\,\rho\ge p^{.0572}$. Also $Q\ge cp\rho^2\ge cp^{.1144}>p^{.11}$ eventually. Multiply the following three normalized widths by $\sqrt p,p,p^{3/2}$ respectively.
* For $r_1\ge j_0$ take $(e,j_0s_0,dj_0s_0)$ with the original translation and offset. Then $de\le j_0 s_0$, $e(dj_0s_0)=x^2$ and $pdj_0s_0/e\ge p\rho^2$.
* For $r_1<j_0$ order $dj_0s_0,r_1s_0^2$ as $D_1\le D_2$. Use the integral divided difference shear of size comparable to $s_0\sqrt p$ and widths $(j_0,D_2/s_0,D_1)$ with the trace offset. Here $D_1D_2=s_0^2 x^2$, $D_2\le j_0s_0^2$ and $ps_0^2D_1/D_2\ge pD_1/j_0\ge p\rho^2$.

These inequalities give actual second and third widths at least $Q$ and the original determinant inequality for small $c$. Put $K=M s_0 x$. The mesh cancellation gives $x^2\le K\ll p^{-8t/9}$. Thus $Q\ll p^{1-4t/9}$ and $R\le p$ eventually by $(1-4(.18530)/9)3/(3-u)<1$. The horizontal terms require $R$ at most the product of the first two widths, valid since $R/Q\le p^{u/(3-u)}\le p^{1/29}<\sqrt p\,\rho$.

For each shape the layer estimate summed over centers costs $\mathcal E p^2 K Q^\delta$ with $\delta=2u/(3-u)$. Here $Q^\delta\ll p^\delta K^{\delta/2}$. At $t=\gamma$ retain all shapes. At $t=\alpha$ in the band $p^{-\gamma}<W\le p^{-\alpha}$ put the triples within $2p^{-w}$ of one common endpoint into the [strip and core calculation](STRIPS.md). For every other triple $\min(B_1,C_1)\ge p^{-w}$ since otherwise the span and one endpoint distance would both be smaller. The [shape identity](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/MESH.md) gives $K\ll p^{-\alpha+w/2}$. The two polynomial counts therefore save
$$
 S(8\gamma/9),\qquad S(\alpha-w/2),\qquad
 S(d_0)=d_0(1+\delta/2)-\delta .
$$
The clustered part uses the mass at $p^{-\gamma}$ and the two independent character estimates. There is no mass division in the direct polynomial bounds.

At $g=10$ both arguments of $S$ equal $.1968$, yielding $S=.1346206896\ldots$ against $B=.1344887084\ldots$. At $g=9$ even $S(\alpha)<B$. This last inequality concerns the current transition and layer estimates only.

## Listed hits and uniform checks

All primes are eventually below $p^{1/1000}$. At the actual least hit and least qualifying root a failure supplies at least $V/2$ hyperelliptic vertices with hyperelliptic image. Enlarge upper sums only after that selection. The [incidence calculation](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md) gives power $1+\alpha+.007$ above $p^{-\alpha}$. At smaller mass keep $e=.862$, $f=.84$.

* Below $p^{-e}$ use $3-4e/3$, $5/2-277e/250$, $2-e/2$, $3/2$ for strict triples.
* Above $p^{-f}$ use $1+f+.007$. In between, outside the incidence clusters at scale $p^{-3/50}$ use $3-29f/20+(21/40)(3/50)$ and the last three rounding powers evaluated at $f$.
* For those incidence clusters keep the sign-invariant localized count with $\lfloor p^{1/50}\rfloor$ moves. The powers are $1+e+.007-.02$, $1/2+e+.013$, $e+.025$.

Put $h_0=11-z$ and $b=(3/2)/h_0$. By [the outward root interval](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/endpoint.txt),
$$
 B=b-\frac{b(1-1/h_0)u}{1-u/h_0}\le.147958-.1344u,\qquad
 \beta=b+\frac{bu}{h_0-u}\le.147958+.01475u.
$$
For the first inequality take the coefficient of $u$ at $u=1/12$, for the second at $u=1/10$. Use the latter affine majorant for $\beta$ and its maximum in the term multiplying $u\beta$ in the near weight-eight check. The other shell comparisons are affine in each variable separately. On the capped strip interval take $t=\alpha$. Both active slopes are nonnegative. The difference of each mesh saving from the affine majorant of $B$ is decreasing since $d_0'\le.133$, $d_0\le.2214$ and $\delta'\ge2/3$. The two cluster comparisons are affine in $u$. Thus the [rational checks](ledger.rs) at the endpoints cover the entire interval. The smallest strict shell margin exceeds $.000034$. Summation with the allowed factor $\mathcal E$ gives both estimates. ∎
