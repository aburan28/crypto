# Steering a growing number of prime factors

Use the [notation of the estimates](README.md). Uniformly take $\log Y\asymp H$, $\log Y\le bH+O(L_2)$. Constants can depend on the fixed lower bound on $\log Y/H$ and on $c_0$. Set
$$
 k=\left\lceil A\frac{L_2}{L_3}(1+3/L_3)\right\rceil,\qquad \eta=1/\log k.
$$
Use squarefree products $m=ud$ in $[Y/2,Y]$, with $u$ a core of exactly $k$ primes satisfying
$$
 0.9\le k\log_Y q\le 1+\eta.
$$
In the original row $d=1$. In the augmented row allow squarefree $d\le Y^{.001}$ supported on $[H^2,Y^{1/k^2}]$. These bands are disjoint eventually. Since $\log k\sim L_3$ we have $\eta\le 2/L_3$ eventually and $(1+\eta)\log Y/k\le \log P$. Set $w_d=2^{-\omega(d)}$, $J=\sum_m w_d$. [pcc:unverified]

## Counting once per ordering class

Use the effective real-variable prime bounds
$$
 \pi(x)-\pi(x/2)\asymp x/\log x,\qquad
 \sum_{a<q\le b'}1/q=\log(\log b'/\log a)+O(1/\log a),\qquad
 \sum_{q\le x}(\log q)/q=\log x+O(1).
$$
Here and below prime sums are over primes only. The first two follow for example from the classical effective prime number theorem with error $O(x/\log^3 x)$ and partial summation. The third follows likewise. All lower endpoints used for cores have log comparable to $H/k$.

For fixed $d$ take $\mu=1-\log_Y d$ and start with error zero. At each of the first $k-1$ steps choose a fresh prime with deviation $k\log_Y q-\mu$ of magnitude in $[\eta/4,\eta/2]$ opposite to the sign of the accumulated error, choosing negative at zero. The new error, the sum of the deviations, has absolute value at most $\eta/2$ by induction. Each such interval has reciprocal mass at least $c_1\eta$ with $c_1>0$ absolute, since the log ratio gives $\gg\eta$ and $k/H+kY^{-.9/k}=o(\eta)$. All these intervals fit the band because $\mu\in[.999,1]$.

For prefix product $v$ complete with a prime in $[Y/(2dv),Y/(dv)]$. Its scaled log is $\mu$ minus the accumulated error plus $O(k/H)$, still in the band. There are $\gg kY/(dvH)$ choices even excluding the prefix primes. Summing from the leaves back and dividing by at most $k!$ gives a lower bound for the number $N_d$ of distinct cores. For the upper bound use the whole band of bounded reciprocal mass for each prefix prime. For any prefix admitting completion the final interval has upper endpoint of log $\gg H/k$. At least $(k-1)!$ prefixes count each full product. Consequently
$$
 \frac{Y}{dH}\frac{k(c_1\eta)^{k-1}}{k!}\ll N_d\ll
 \frac{Y}{dH}\frac{k C_1^k}{(k-1)!},\qquad
 N_d=\frac{Y}{dH}H^{-A+o(1)}.
$$
Indeed $\log(k!)=A L_2+o(L_2)$, $k\log\log k=o(L_2)$. An independent width of order $1/k^2$ in $\log_Y q$ gives reciprocal mass of order $1/k$ and loses another $A$ in that lower-bound calculation.

## Auxiliary mass and moments

In the augmented row the full product $Z=\prod_q(1+1/(2q))$ on the auxiliary band is comparable to $\sqrt{H/(k^2 L_2)}$. Under the corresponding reciprocal weights the expected $\log d$ is $\sum_q\log q/(2q+1)\le (\log Y)/(2k^2)+O(1)$. Markov thus keeps $1-o(1)$ of $Z$ after truncation. Use $Z=1$ in the original row. In both rows
$$
 J=Y H^{-\rho-A+o(1)}.
$$
Choose members independently with probabilities $w_d/J$. For an auxiliary-only divisor $f$, summing first over multiples of $f$ gives at most $w_f Z/f$ in reciprocal weight. The matching factorial rates above therefore give
$$
 \Pr(f\mid m)\le H^{o(1)}w_f/f,\qquad
 \Pr(e\mid m)\le H^{O(1)}/e
$$
for general $e$ in the second estimate, by counting all multiples up to $Y$. For $h=(m,n)$ sum $e^\theta\Pr(e\mid m)^2$ over divisors to bound $\mathbf E h^\theta$. If $0<\theta<1$ is fixed, auxiliary-only divisors cost $H^{o(1)}\sum e^{\theta-2}$. Every remaining possible divisor is at least $Y^{.9/k}$, so the tail costs $H^{O(1)}Y^{-.9(1-\theta)/k}=o(1)$. Thus $\mathbf E h^\theta\le H^{o(1)}$, while $\mathbf E h\le H^{O(1)}$ by the crude bound alone. Both estimates cover the core gcd as well.

## Detecting misses

Use [the mixed square](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/SIEVE.md) with $X_q$ the number of stable lines on the six-space, $s_q=1-X_q$, and multiplicative notation on sets of primes. Take
$$
 \mathcal S=J^{-2}\sum_I X_I^2
 \left(\sum_{m=ud,\ I\subseteq u}w_d\,s_{u\setminus I}s_d\right)^2.
$$
For a separable miss every prime with lines divides the nonzero discriminant since a self-paired eigenvalue has even multiplicity. The discriminant is $O(p^{15})$, so at most $O(k)$ core-band primes have lines. Hence at most $2^{O(k)}=H^{o(1)}$ outer terms can contribute. In the augmented row the bad auxiliary set $B$ has reciprocal sum $O(1/(H L_2))$. By the line bound and the first probability estimate,
$$
 \mathbf E|s_d-1|\le H^{o(1)}\left(\prod_{q\in B}(1+3/q)-1\right)=o(1).
$$
In the original row this deviation vanishes. The unsquared normalized terms including one $X_I$ sum to $\mathbf E s_d$ by $s_q+X_q=1$. Cauchy gives $\mathcal S\ge H^{-o(1)}$ on the stated misses without any core line restriction.

In the independent multiplier cosets the first two line moments are one and three by the line and ordered pair orbits. Different members have a centered singleton. Each diagonal core prime contributes $2+3=5$, and each auxiliary prime contributes two, canceling one copy of its weight. The exact mean is $5^k/J=Y^{-1}H^{\rho+A+o(1)}$. Neither the support loss nor $5^k$ costs a fixed power of $H$. ∎
