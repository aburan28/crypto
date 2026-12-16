# From label saving to two counting exponents

Use the certificate and notation of [README.md](README.md). Put $H=\log p$ and $o=3/22$. We distinguish finite and angular coefficients throughout. [pcc:unverified]

## A finite trace formula

For an ordering twist $X_\sigma$ of $M_{0,8}$ let $X_q$ count Frobenius-stable lines on six-dimensional $q$-torsion. Use
$$
 Z=\prod_{q\mid M}X_q^{e_q},\quad e_q=1,2,\quad
 B=\prod_{q\mid M}q^{4e_q-1},\quad A=\prod_{q\mid M} q^{5e_q}.
$$
Allow at most thirty primes $5<q\le p^{1/22}$ and the empty product. Write $\nu$ for expectation on the independent multiplier-$p$ cosets. We obtain
$$
 \sum_{x\in X_\sigma(\mathbf F_p)}Z(x)
 =p^5\nu(Z)+O\left(p^4 B+p^{7/2} A M^{-1/4}+p^3 A\right).
 \tag{1}
$$

Use the [top-degree and twist calculation of #7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md) at trivial angular type. Chinese remaindering is unchanged for thirty primes. Full symplectic product invariants give the stated mean. By duality the ordinary degrees one and two at weight two cost $O(B)$ by [#7950](https://github.com/isogeny-labs/crypto/blob/711dd63d1876ed7369e5df58c75fd753626cd335/research/quartic_inertia_20261212/WEIGHTS.md), and degree one is pure of that weight. The constants there use only boundedly many primes. Ordinary weight three in degrees two and three costs $O(d M^{-1/4})$ by [REDUCTION.md](REDUCTION.md), $d\asymp A$. These are the only possible remaining terms of compact weight seven since compact weights are bounded above by the degree. All lower weights cost $O(A)$ in total dimension by fixed finite cellular comparison. This gives (1). Passing to any ordering twist preserves the weight estimates over a splitting field. For nonnegative sign-invariant statistics twice the sum over all $8!$ twists suffices, including nonsplit branch configurations and both quadratic twists.

## Unrestricted misses

Set $b=1/7$, $Y=p^b$. Use the family $\mathcal N$ of squarefree $N\in[Y/2,Y]$ with fifteen prime factors of exponents in $Y$ between $0.064$ and $0.069$. The largest prime exponent in $p$ is at most $0.069/7<1/100$. Write $J=|\mathcal N|$. Taking fourteen initial primes with exponents $1/15\pm1/10000$ leaves the last exponent within $14/10000+O(1/\log Y)$ of $1/15$. The prime number theorem and partial summation as in [#7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md) give $J\asymp Y/H$. Leaving one prime for last gives $O(J/d_0)$ multiples for every proper divisor $d_0$ of a member, and the sum of reciprocals of possible proper divisors is bounded by the fixed powers of the band reciprocal sum. Hence, for $h=(N,N')$,
$$
 J^{-2}\sum_{N,N'}h\ll H,\qquad
 J^{-2}\sum_{N,N'} h^{1/4}\ll 1.
$$
Off the diagonal even the first moment is bounded by the divisor argument. On the diagonal the two contributions are $O(Y/J)$ and $O(Y^{1/4}/J)$.

Identify products with prime sets, use $s_q=1-X_q$ and extend multiplicatively. The nonnegative test
$$
 P=J^{-2}\sum_I X_I^2\left(\sum_{N\supseteq I}s_{N\setminus I}\right)^2
$$
uses subsets of members. It is $\gg1$ on misses with separable integral sextic. Indeed, a rational eigenline at a miss forces a repeated root by the symplectic pairing, so such primes divide the nonzero discriminant of size $O(p^{15})$. Only boundedly many band primes can do so. The unsquared expressions including $X_I$ sum to $J$ and only boundedly many can be nonzero. Apply Cauchy. The line and ordered pair moments are one and three on each multiplier coset by the symplectic orbits. Unequal members leave a centered singleton, so $\nu(P)=5^{15}/J$.

For a pair $N,N'$ the absolute coefficient sum is bounded by a fixed constant. Costs are monotone when restoring dropped occurrences and using the full radical $NN'/h$ gives upper bounds
$$
 B\le(NN')^3h,\qquad
 A M^{-1/4}\le(NN')^{19/4}h^{1/4},\qquad A\le(NN')^5 .
$$
The middle inequality follows prime by prime, including the case of omitting a prime entirely. Equation (1) now bounds the curve count by
$$
 \ll p^5 H/Y+p^4 H Y^6+p^{7/2}Y^{19/2}+p^3Y^{10}.
$$
Its four respective savings are $b,1-6b,3/2-19b/2,2-10b$. The first three equal $1/7$ and the last is $4/7$. This proves the unrestricted estimate. Any increase in $b$ makes the second saving smaller than $1/7$ with this termwise bound.

## Dividing by class mass

Use the [effective mass and incidence comparison](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/README.md) and [its source review](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/CHECKS.md). The discarded polynomials number $O(p^{3/2}+p^{1/10})$ and the rest have $L\gg p^3 W/(\log H)^3$. Put
$$
 \beta=43/50,\quad\eta=1/10000,\quad\alpha=157/1000,
 \quad T=p^{-\alpha},\quad s=5/1176,\quad g=163/1176.
$$

* For $W\le p^{-\beta}$ the [global moment](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/BOUNDARY.md) gives largest power $1.8562<2-g$, allowing the logarithms.
* For hits through $p^\eta$ between $p^{-\beta}$ and $T$, or through the chosen $p^\theta$ above $T$, each failed certificate supplies at least $L/2$ disjoint incidence sources at its least hit. The bound $O(\ell^6 p^4)$ per hitting prime gives powers $1+7\eta+\beta$ and $1+7\theta+\alpha$ with factor $(\log H)^3$. The maximum is $1.8607<2-g$.
* Remaining failures below or at $T$ lack a short hit. The [two-center argument](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/BOUNDARY.md) still gives $O(p^2T^{8/9}H^5)$. In that proof the lower powers for $\sqrt p\,T^2,pT^3$ are $0.186,0.529$, and $Q\gg pT^4=p^{0.372}$ still beats $p^{0.37}$. The first and second shear last-width test $pT^6=p^{0.058}$ still grows. All other box and progression tests there are unchanged. The saving $8\alpha/9=157/1125>g$ absorbs the logs.
* Above $T$ any remaining failure has no hit and supplies at least $L/2$ hyperelliptic curve classes with separable integral sextic. For $W>p^{-s}$ charge all such curves by the unrestricted count and divide by the mass at $p^{-s}$. The saving is $b-s=g$.

For $T<W\le p^{-s}$ take consecutive halving shells $\tau/2<W\le\tau$, starting at $p^{-s}$ and clipping the last shell at $T$. Put $t=-\log\tau/H$. Here use **only** the angular trace estimate of [#7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md) before its choice of scale. That estimate costs
$$
 p^5 H\tau^{21/10}/Y+p^4 H\tau^{-21/5}Y^6+
 p^{7/2}\tau^{-21/5}Y^{10}.
$$
Use its fourteen-prime band with $Y=p^y$ and choose
$$
 y=\begin{cases}
 o-63t/110 & s\le t\le 1/100,\\
 o-43t/50 & 1/100<t\le\alpha .
 \end{cases}
$$
The minimum $o-43\alpha/50$ is strictly positive, and $0.073o<1/100$. The character majorant is valid at every positive scale up to one. The earlier lower endpoint in #7953 ensured the prime band grew for its particular $Y$. Here the new minimum ensures that condition uniformly.

After division by $p^3\tau/(\log H)^3$, the savings from $p^2$ are
$$
 y+11t/10,\qquad 1-6y-26t/5,\qquad 3/2-10y-26t/5 .
$$
On the first interval the outer savings equal $o+29t/55$, equal to $g$ at $s$ and growing with fixed positive slope. The middle saving is strictly above $g$ even at $1/100$, its minimum there. On the second interval the outer savings are at least $o+0.24t$, and the middle one is $1-6o-0.04t$. All are uniformly above $g$ there. Summing the growing savings gives a geometric series, and the strict gaps absorb the number of shells for the others. This proves the stated $O(p^{2-g}H(\log H)^3)$ bound.

Within this combination the first and third angular costs imply a maximum shell saving $o+29t/55$ by balancing in $y$. Its crossing with $b-t$ forces the quoted split. No lower bound for the true exceptional count follows. ∎
