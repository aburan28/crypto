# Directional harmonic decay and the genus-three class exponent

[Boundary calculation](FLUX.md) · [Cartan distance](DISTANCE.md) · [Harmonic returns](RETURNS.md) · [Class calculation](COUNT.md) · [Audit and verification](CHECKS.md)

**Proposed theorem for mathematical review.** For sufficiently large primes $p$, take either list of all odd primes through $p^{1/100}$ or $p^{1/22}$. Among the ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$, the number left uncertified by the test below is
$$
 \boxed{O\!\left(p^{2-b}(\log p)^{1-\kappa}(\log\log p)^3\right)},
 \quad
 \delta=\frac{\sqrt{39}-3}{10},\qquad
 b=\frac{3/2}{11-2\delta},\qquad
 \kappa=\frac{1-5\delta/4}{11-2\delta}.
$$
Thus the power saving is **about 0.14491353**, compared with [#7972's 0.14468228](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/README.md). The exponent on $\log p$ is about 0.94257799. The bound for missed ground-field hyperelliptic curve classes with separable sextic is $O(p^{5-b}(\log p)^{1-\kappa})$. These are exponents in upper bounds. The synthetic checks are separate from the proposed proof. [pcc:unverified]

The analytic constants are effective. The conclusion allows arbitrary conductors, coefficient parities and trace zero. A certified orbit has some sign realized over the ground field by a smooth plane-quartic Jacobian with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$. Restricting to orbits with both $F(1)$ and $F(-1)$ prime gives the same absolute upper bound. No prescribed sign or relative paired-prime count is asserted.

## Source of the improvement

The harmonic estimate trades the decay of a two-form against the number of integral matrices that move a point only a short distance. On the Siegel space of degree two these quantities respond differently to the two radial directions. The boundary calculation gives a quadratic constraint on the radial gradient. Maximizing over that constraint produces a distance whose ball growth still costs a square-root factor times an exponential. At this volume growth the decay exponent improves from $1/\sqrt{10}$ to $(\sqrt{39}-3)/10$.

The new distance stays large enough in every direction to sum the congruence levels of #7972. The class estimate also requires moving two thresholds in the angular and small-mass ranges. The ordering twists, sign test and full prime lists are unchanged.

## The unchanged test

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. For a root $\pi$ of $F$ put $R=\mathbf Z[\pi,p/\pi]$. Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$.
2. At the least hitting prime and least qualifying root, put $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation.

Use [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). If $n$ vertices are geometrically nonhyperelliptic, the first test implies $n>L/2$ by hyperelliptic descent and Torelli. At least $L-2n$ hyperelliptic vertices have hyperelliptic image, so the second implies $n>L/4$. Invertible ideals have multiplier ring $R$, and ordinary absolute simplicity preserves the endomorphism field under Frobenius powers. Descent up to sign and the canonical embedding give the required quartic. Both signs generate the same ring. Failure leaves existence open.
