# A sublogarithmic loss for both genus-three prime lists

[Local factors](LOCAL.md) · [Overlapping prime bands](TUPLES_PROOF.md) · [Joint moments](MOMENTS.md) · [Input audit](AUDIT.md) · [Reproduction](CHECKS.md)

**Theorem for review.** For either of the two unchanged polarized tests in [#7933](https://github.com/isogeny-labs/crypto/pull/7933), the number of exceptional ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$ is
$$
 \boxed{O\!\left(p^{2-1/22}(\log p)^{21/22}(\log\log p)^4\right)}.
$$
The logarithmic factor is $o(\log p)$. In particular the bound is $O(p^{2-1/22}\log p)$ for **both** lists, including the list ending at $p^{1/100}$. Every passing orbit contains a smooth plane-quartic Jacobian with geometric endomorphism order exactly $\mathbf Z[\pi,p/\pi]$. The argument is unconditional, pending mathematical review. It includes zero trace, all coefficient parities and arbitrary conductors. [pcc:unverified]

The short list reaches the same power by taking a sum over many five-prime products, with corrections for primes of repeated reduction. Each prime tested is still on the short list. An auxiliary small-prime statistic gives the fractional log saving.

There are two separate ways to handle the local factors. The fractional Selberg bound removes the three log-log powers in the local mass comparison and by itself gives the requested single-log estimate. Adding a splitting band gives a loss of $(\log p)^{22/23}\log\log p$. Using a larger splitting band and the earlier pointwise factor bound gives the stronger asymptotic estimate in the box. We include both arguments because they address different costs.

## 1. Certificate

Write
$$
 F(X)=X^6+aX^5+bX^4+cX^3+pbX^2+p^2aX+p^3=X^3h(X+p/X),
 \qquad h(u)=u^3+au^2+(b-3p)u+c-2pa .
$$
Choose the member of $\{F(X),F(-X)\}$ with $a>0$ or $a=0,c>0$. Ordinarity gives $p\nmid c$. Let $\pi$ be a root, $R=\mathbf Z[\pi,p/\pi]$, and let $u_i$ be the roots of $h$ divided by $\sqrt p$. Use
$$
 W=\prod_{i<j}|u_i-u_j|\prod_i\sqrt{4-u_i^2}.
$$

Let $L$ count ground-field principally polarized Deligne classes with underlying lattice an invertible $R$-ideal and $N$ the geometrically nonhyperelliptic Jacobians among them. By [the order and descent argument](AUDIT.md), $N>0$ suffices for the assertion about a sign orbit.

For $\theta=1/22$ or $1/100$ take the primes $\ell\equiv1\bmod4$ through $p^\theta$ with the bounded rotation deletions of the earlier test. A hit is a simple nonzero root $t$ of $F$ modulo such a prime with $t^2\ne p$.

* Pass if fewer than $L/2$ ground-field hyperelliptic curve classes of any endomorphism order have polynomial $F$. Then $N>L/2$.
* Also pass if there is a hit and the number $E$ of hyperelliptic vertices with hyperelliptic image under the neighbor permutation is below $L/2$. Use the least hitting prime, least such root and $P=(\ell,\pi-t)$. Multiply the lattice by $P/\bar P$ and preserve the trace parameter. Since $E\ge L-2N$, this gives $N>L/4$.

Failure of both tests leaves existence undecided. The conclusion does not prescribe a sign or count distinct unpolarized varieties. It applies as an absolute bound to any subset, including prime values at both $1$ and $-1$. A relative assertion on that subset would require a separate denominator estimate.

## 2. Reduction to the weighted curve count

Set $H=\log p$, $\theta_*=1/22$, $\alpha=6\theta_*/5$, $T=p^{-\alpha}$, $\beta=19/20$ and $\eta=1/2000$. In particular the boundary threshold uses $\theta_*$ for both lists.

First discard $O(p^{3/2})$ polynomials in quadratic-containing fields and $O(p^{1/10})$ further polynomials from the signed-character average, as in [the audit](AUDIT.md). On the rest the [local comparison](LOCAL.md) gives
$$
 \frac{p^3 W}{L}\ll U(F),\qquad 0<U(F)\ll(\log H)^3.
$$
The cost $U$ is a nonnegative function of finite Frobenius classes, defined also on the ambient curve family. It can be used before summing over polynomials.

**Very small mass and hits.** By the earlier fixed-trace estimate, counting every triple with $W\le p^{-\beta}$ costs
$$
 O(p^{3-(1+27/250)\beta}+p^{2-\beta/2}+p^{3/2}).
$$
For $p^{-\beta}<W\le T$, charge failures with a hit through $p^\eta$. This initial segment includes the selected least hit whenever a short hit exists. For $W>T$, charge failures with any hit on the actual list through $p^\theta$. At fixed $\ell$ the incidence estimate permits $O(\ell^6p^4)$ source classes, disjoint for different polynomials. Each charged failure uses at least $L/2$ sources. Thus the cost is
$$
 O\left((\log H)^3(p^{1+7\eta+\beta}+p^{1+7\theta+\alpha})\right).
$$
All five exponents are at most $1.9535<2-1/22$.

**Boundary with no short hit.** Count all remaining $W\le T$, including those with a later hit. The two-center estimate applies since $\alpha<1/12$. The resulting
$$
 O(p^2 T^{8/9} H^5)=O(p^{2-16\theta_*/15} H^5)
$$
has spare power $\theta_*/15$.

**Interior without any hit.** For $T<W\le1$ use shells $\tau/2<W\le\tau$ with $\tau=2^{-j}\ge T$, retaining only $W>T$. If a retained polynomial fails both tests, at least $L/2$ hyperelliptic curve classes have that polynomial. The sum of $U$ over those classes is at least
$$
 U(F)L/2\gg p^3 W\gg p^3\tau .
$$
This is the key weighted charge. The pointwise mass bound alone would insert the worst local factor in every shell. Distinct polynomials use disjoint sets of curve classes and the weights remain nonnegative when enlarging to all missed curves with separable integral polynomial.

By [the joint moment lemma](MOMENTS.md), the available total weight of those curves with $W\le\tau$ is
$$
 O\left(p^{5-\theta_*}\tau^{14/11}H^{21/22}(\log H)^4\right).
$$
Division gives a factor $\tau^{3/11}$ per shell, summable over all dyadic $\tau$. For $W>1$ use the unrestricted version of the lemma and a charge $\gg p^3$. This proves the boxed bound. The two other logarithmic costs in the lemma give the stated alternatives by the same division. ∎

## 3. Limits and dependencies

The effective number-theoretic bounds of #7933 remain in force, with very large constants and no use of a Siegel lower bound. The inherited geometric argument has unspecified excluded characteristics and jet order. No practical threshold, effective overall constant or formal verification is claimed.

For the secondary split statistic of size $Z_0=H^\gamma$, the two costs in the pointwise argument are, up to log-log factors, $H^{1-\gamma}$ and $H^{21\gamma}$. The minimum of their maximum occurs at $\gamma=1/22$. This limits this particular Plancherel and termwise trace estimate. A smaller representation cost or a different treatment of repeated roots could improve the log exponent. No lower bound on the true exceptional population follows. The [exact tests](CHECKS.md) check finite algebra and accounting separately from the theorem inputs.
