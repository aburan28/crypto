# A genus-three class bound from averaged harmonic returns

[Congruence packing](PACKING.md) · [Averaged weights](AVERAGE.md) · [Class calculation](COUNT.md) · [Audit and verification](CHECKS.md)

**Proposed theorem for mathematical review.** For all sufficiently large primes $p$, use either list of all odd primes through $p^{1/100}$ or $p^{1/22}$. Among ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$ the number left uncertified by the test below is
$$
 \boxed{O\!\left(p^{2-b}(\log p)^{1-\kappa}(\log\log p)^3\right)},\qquad
 \delta=\frac1{\sqrt{10}},\quad b=\frac{3/2}{11-2\delta},\quad
 \kappa=\frac{1-5\delta/4}{11-2\delta}.
$$
The saving is about **0.14468228**, up from [#7970's 0.14308715](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/README.md). The exponent on $\log p$ is about 0.94167227. The corresponding bound on missed ground-field hyperelliptic curve classes with separable sextic is $O(p^{5-b}(\log p)^{1-\kappa})$. Both are upper bounds, with no assertion of sharpness for actual counts. [pcc:unverified]

Analytic constants are effective. Trace zero, arbitrary conductors and arbitrary parities are allowed. In a certified orbit some sign is realized by a smooth plane-quartic Jacobian over the ground field with geometric endomorphism ring $\mathbf Z[\pi,p/\pi]$. Restricting to orbits with both $F(1)$ and $F(-1)$ prime preserves the **absolute** bound. There is no prescribed sign or relative paired-prime estimate.

## What changed

An integral return can fix many labels if it is the identity at some of the sieve primes. Averaging over the sieve products removes one factor of each exceptional prime. To pay for the remaining factor at identity primes, cover the displacement ball by smaller balls whose radii depend on the congruence. Inside a small ball, differences of group elements are unipotent. Integrating their three rank bounds gives a summable gain. A shorter evaluation radius on products sharing primes handles the repeated identity factors.

Two further changes are needed to carry this saving to classes. Centering the unitary connection reduces the dependence on angular size in the local evaluation estimate. Moving the two-center cutoff then controls the smaller masses where the previous short-miss estimate had insufficient margin. The new balance at the largest masses is between the sieve mean and weight seven.

## The unchanged test

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. For a root $\pi$ of $F$ put $R=\mathbf Z[\pi,p/\pi]$. Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$.
2. At the least hitting prime and least qualifying root, put $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation.

Use [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). If $n$ vertices are geometrically nonhyperelliptic, the first test implies $n>L/2$ by hyperelliptic descent and Torelli. At least $L-2n$ hyperelliptic vertices have hyperelliptic image, so the second implies $n>L/4$. Invertible ideals have multiplier ring $R$, and ordinary absolute simplicity preserves the endomorphism field under Frobenius powers. Descent up to sign and the canonical embedding give the required quartic. Both signs generate the same ring. Failure leaves existence open.
