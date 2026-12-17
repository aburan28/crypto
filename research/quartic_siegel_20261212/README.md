# A one-seventh saving for missed curves and a stronger genus-three class bound

[Geometric reduction](REDUCTION.md) · [Harmonic analysis](HODGE.md) · [Unipotent integral](UNIPOTENT.md) · [Return count](RETURNS.md) · [Sieve](SIEVE.md) · [Audit and replay](CHECKS.md)

**Proposed theorem for review.** Keep each list of all odd primes through $p^{1/100}$ or $p^{1/22}$, with $p$ a sufficiently large prime. Put $H=\log p$. The bounds on either list are as follows. [pcc:unverified]

| Population over $\mathbf F_p$ | Upper bound | Previous saving in [#7953](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/README.md) |
|---|---|---|
| Genus-three hyperelliptic curve classes with separable integral Frobenius sextic and no hit | $O(p^{5-1/7}H)$ | $3/22$ |
| Ordinary absolutely simple genus-three Frobenius sign orbits left uncertified | $O(p^{2-163/1176}H(\log H)^3)$ | $3/22$ |

For every certified orbit some sign is realized by the Jacobian of a smooth plane quartic over the ground field with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$. The count includes trace zero, arbitrary coefficient parities and arbitrary conductors. The same **absolute** exceptional bound applies on restricting to those with both $F(1),F(-1)$ prime. Neither a prescribed sign nor a relative estimate for that subfamily follows. The analytic inputs retain effective constants, with no practical threshold asserted.

## Certificate

Use the [same test and order inputs](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/README.md). Write
$$
 F(X)=X^6+aX^5+bX^4+cX^3+pbX^2+p^2aX+p^3=X^3 h(X+p/X).
$$
Represent the sign orbit by $a>0$ or $a=0,c>0$, possible since $p\nmid c$. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$. Let $\pi$ be a root of $F$ and put $R=\mathbf Z[\pi,p/\pi]$. For roots $\sqrt p\,x_i$ of $h$ write
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}.
$$

Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals and $N$ the geometrically nonhyperelliptic ones.

1. Pass if there are fewer than $L/2$ ground-field hyperelliptic curve classes with polynomial $F$ across all orders. Hyperelliptic descent and Torelli imply $N>L/2$.
2. At the least hit prime and least qualifying root use $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation. At least $L-2N$ do, so passage implies $N>L/4$.

Invertibility gives multiplier ring $R$, and ordinary absolute simplicity keeps the endomorphism field unchanged under all Frobenius powers. Descent up to sign on a nonhyperelliptic vertex gives a smooth plane quartic by the canonical embedding. Both signs generate the same order. Failure leaves existence open.

## What changes

For line tuples of total rank $d$ with radical $M$ the new step bounds the two contributions at normalized weight seven by $O(d M^{-1/4})$ in dimension for **finite** coefficients. Proper odd divisors leave one genus-two degree-two problem. Harmonic decay on Siegel space, polynomial truncation and separate integrals for the three unipotent types give the needed power. The proof also allows every fixed exponent below $2/(\sqrt2(1+2\sqrt5))$ in place of $1/4$.

The unrestricted sieve reaches the point where the mean and both largest errors meet. For classes we use it above $W=p^{-5/1176}$, then rebalance the existing angular estimate and extend the small-mass cutoff. The class saving improves by $29/12936$ over $3/22$ and remains $5/1176$ short of $1/7$. To close that gap one would need additional control of angular errors or another way of dividing by the mass. The proof here gives no uniform weight-seven saving for growing algebraic types.

These are asymptotic class and curve counts. The [finite tests](CHECKS.md) are separate from the proposed proof.
