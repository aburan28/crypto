# Matching the genus-three class and curve exponents

[Weight calculation](WEIGHT.md) · [Restriction kernel](RESTRICTION.md) · [Elliptic square](SQUARE.md) · [Class calculation](COUNT.md) · [Audit and verification](CHECKS.md)

**Proposed theorem for review.** For sufficiently large primes $p$, on either list of all odd primes through $p^{1/100}$ or $p^{1/22}$, the number of ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$ left uncertified by the test below is
$$
 \boxed{O\!\left(p^{2-b}(\log p)^{1-\kappa}(\log\log p)^3\right)},\qquad
 \delta=\frac{\sqrt2}{1+2\sqrt5},\quad b=\frac{3/2}{11-2\delta},\quad
 \kappa=\frac{1-2\delta}{11-2\delta}.
$$
The analytic constants are effective. Each certified orbit has a sign realized over the ground field by a smooth plane-quartic Jacobian with geometric endomorphism ring $\mathbf Z[\pi,p/\pi]$. This includes trace zero, arbitrary conductors and coefficient parities. Restricting to $F(1)$ and $F(-1)$ both prime gives the same absolute bound. No particular sign or relative density among paired primes is asserted. [pcc:unverified]

The saving $b\approx0.14308715$ replaces [#7967's class saving](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/README.md) of about $0.14289896$. It matches both the power saving and the exponent $1-\kappa=10/(11-2\delta)$ on $\log p$ in [#7964's finite missed-curve estimate](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/SIEVE.md). The additional iterated logarithm comes from the class mass lower bound. These are upper bounds. The results concern neither the observed frequency of misses nor a runtime.

## The unchanged test

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. For a root $\pi$ of $F$ put $R=\mathbf Z[\pi,p/\pi]$. Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$.
2. At the least hitting prime and least qualifying root, put $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation.

Use [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). If $n$ vertices are geometrically nonhyperelliptic, the first test implies $n>L/2$ by hyperelliptic descent and Torelli. At least $L-2n$ hyperelliptic vertices have hyperelliptic image, so the second implies $n>L/4$. Invertible ideals have multiplier ring $R$, and ordinary absolute simplicity preserves the endomorphism field under Frobenius powers. Descent up to sign and the canonical embedding give the required quartic. Both signs generate the same ring. Failure leaves existence open.

## Where the gap closes

Write $\sqrt p\,x_i$ for the three roots of $h$ and $W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}$. At $W$ just below one, division by class mass used to lose part of the finite saving. To keep it we extend the normalized weight-eight estimate to growing angular characters. The main difficulty is a boundary component with two terminal pairs. A restriction calculation controls the higher stalks at dependent degenerations. On a lifted elliptic square the angular action can be filtered before cohomology. The two collision diagonals contribute residues, each controlled by a four-parameter shear count.

The new estimate is needed only down to $W=p^{-1/500}$. Below that transition the previous angular, volume and localized incidence bounds suffice. The remaining power constraint at mass one comes from normalized weight seven. The finite controls in this directory do not prove the asymptotic estimates.
