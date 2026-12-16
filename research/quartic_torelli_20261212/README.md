# A power saving from the full genus-three branch family

[Residue injection](RESIDUES.md) · [Comparison](COMPARISON.md) · [Trace formula](TRACE.md) · [Sieve](SIEVE.md) · [Boundary](BOUNDARY.md) · [Input review](INPUTS.md) · [Reproduction](CHECKS.md)

**Theorem for review.** For the two unchanged all-odd-prime tests of [#7939](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/README.md), with cutoffs $p^{1/100}$ and $p^{1/22}$, the number of exceptional ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$ is
$$
 \boxed{O\!\left(p^{2-1/11}(\log p)^{5/11}(\log\log p)^3\right)} .
$$
In particular this is $O(p^{2-1/20})$. A passing orbit certifies a smooth plane-quartic Jacobian over the ground field with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$ for some sign. This is a written proof submitted for mathematical review. It includes trace zero, arbitrary coefficient parities and arbitrary conductors. [pcc:unverified]

The previous exponent of $p$ was $2-1/22$. The principal change is a trace error of order $p^4$ times representation dimension on the five-dimensional ordered branch family. Squared odd-cluster twists detect the entire first cohomology after a lattice vanishing theorem. Their residues have two extra units of weight. This removes the possible term of order $p^{9/2}$ per dimension. A second change averages the small-mass estimate over traces to accommodate the new power.

## What the certificate says

Write
$$
 F(X)=X^6+aX^5+bX^4+cX^3+pbX^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the member of $\{F(X),F(-X)\}$ with $a>0$ or $a=0,c>0$, using $p\nmid c$ by ordinarity. For $u_i$ the real cubic roots divided by $\sqrt p$, set
$$
 W=\prod_{i<j}|u_i-u_j|\prod_i\sqrt{4-u_i^2},\qquad H=\log p .
$$
Let $\pi$ be a root of $F$, $R=\mathbf Z[\pi,p/\pi]$, and $L$ the count of ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. Let $N$ count those geometrically nonhyperelliptic.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all endomorphism orders have polynomial $F$. Then $N>L/2$.
2. A hit is a simple nonzero root $t$ of $F$ modulo an odd prime $\ell\le p^\theta$, $t^2\ne p$ in the residue field. Use $\theta=1/22$ or $1/100$. At the least hitting prime use the least such root, set $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$, preserving the trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation. Their number is at least $L-2N$, so passing gives $N>L/4$.

An exception fails to pass and leaves existence undecided. See [the descent and geometry review](INPUTS.md) for the minimal order, sign and incidence arguments. The conclusion does not prescribe a sign. Restriction to the subset with $F(1)$ and $F(-1)$ both prime gives the same **absolute** upper bound on exceptions. No relative estimate there is asserted.

## Class accounting

By [the effective mass comparison](INPUTS.md), discard $O(p^{3/2}+p^{1/10})$ exceptional polynomials, and use $L\gg p^3 W/(\log H)^3$ elsewhere. Put
$$
 \alpha=11/100,\quad T=p^{-\alpha},\quad
 \beta=89/100,\quad \eta=1/10000 .
$$

* **Very small mass.** For $W\le p^{-\beta}$ count every triple by [the averaged moment](BOUNDARY.md). The largest exponent is $1.9053<2-1/11$.
* **Hits.** In $p^{-\beta}<W\le T$ charge failures with a hit through $p^\eta$. In $W>T$ charge failures with a hit through $p^\theta$. In each case the selected least hitting prime belongs to that range. Each such failure uses at least $L/2$ distinct sources in the $O(\ell^6p^4)$ incidence estimate. Different polynomials use disjoint sources. Summing over the primes costs $O((\log H)^3(p^{1+7\eta+\beta}+p^{1+7\theta+\alpha}))$. The exponents are at most $1.8907$.
* **Small mass without a short hit.** Every remaining triple with $W\le T$ lacks a hit through $p^\eta$, even if it has a later hit. The [extended two-center estimate](BOUNDARY.md) gives $O(p^{2-8\alpha/9}H^5)$ with $8\alpha/9>1/11$.
* **Interior.** For $T<W\le1$, use $\tau/2<W\le\tau$ with $\tau=2^{-j}\ge T$, $j\ge0$, retaining only $W>T$. Each remaining failure has no hit and supplies at least $L/2\gg p^3\tau/(\log H)^3$ ground-field hyperelliptic curve classes. The [ten-prime estimate](SIEVE.md) bounds all available such curves by $O(p^{5-1/11}\tau^{14/11}H^{5/11})$. Division gives the boxed bound times $\tau^{3/11}$, summable over shells. For $W>1$ apply the unrestricted version and $L\gg p^3/(\log H)^3$. ∎

## A route to the requested saving using only the finite version of the new trace lemma

There is a separate argument for $O(p^{2-1/20})$ that uses neither the new angular extension of the trace lemma nor the improved boundary ranges. Use $\alpha=3/50$, $\beta=949/1000$, $\eta=1/10000$. The [old uniform moment](https://github.com/isogeny-labs/crypto/blob/bc966e44f991ceff5504cb4a8fadc78ff56439d7/research/quartic_sieve_20261212/BOUNDARY.md) at excess $27/250$ gives exponent $3-(277/250)\beta<1.95$. The two rounding errors have powers $2-\beta/2$ and $3/2$. The short-hit exponent is $1.9497$ and the long-hit exponent is smaller. The old two-center range applies since $\alpha<1/12$, with $8\alpha/9>1/20$.

Split the interior at $W=p^{-1/28}$. Above this point use the unrestricted [finite trace and sieve estimate](SIEVE.md) and divide by the mass at the split. Below it use the [previous angular estimate](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/SIEVE.md) shellwise. Its range can be continued to $\tau=p^{-3/50}$: in the primary lower exponent replace $7/(55\cdot22)$ by $1/22-(8/11)(3/50)$, which still leaves
$$
 0.18\big(1/22-(8/11)(3/50)-1/10000-9/1000000\big)>1/100000 .
$$
The bad-model allowance still has exponent $1-1/22-(14/11)(3/50)>0$. The other trace and range checks there are unchanged. The two interior savings agree,
$$
 1/11-1/28=1/22+3/(11\cdot28)=17/308>1/20 .
$$
All logarithmic losses are absorbed. This route still uses the old pencil angular estimate, while the new full-family calculation here only needs finite monodromy coefficients and property T.

## Scope

The number-theoretic comparison remains effective without a Siegel lower bound. No useful overall numerical threshold or formal verification is claimed. The rank estimate and termwise balancing at fixed mass give a precise $1/11$ limit for this method, discussed in [SIEVE.md](SIEVE.md). The [finite controls](CHECKS.md) cannot certify the cohomological or analytic inputs.
