# Counting exceptional returns in the genus-three class bound

[Uniform mixing](MIXING.md) · [Stabilizer covers and packing](COVERS.md) · [Averaged dimensions](AVERAGE.md) · [Class calculation](COUNT.md) · [Audit and replay](CHECKS.md)

**Proposed theorem for review.** For sufficiently large primes $p$, take either list of all odd primes through $p^{1/100}$ or $p^{1/22}$. Among ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$, the number left uncertified by the test below is effectively
$$
 O\!\left(p^{2-b}(\log p)^{1-\kappa}(\log\log p)^3\right),
 \qquad b=\frac{3/2}{11-v\delta},\quad \kappa=\frac1{11-v\delta},
 \quad v=\frac{4049}{2000},\quad \delta=\frac1{1+\sqrt{(13+5\sqrt{17})/8}} .
$$
The corresponding number of ground-field hyperelliptic curve classes with separable sextic and no hit is $O(p^{5-b}(\log p)^{1-\kappa})$. The bounds use the earlier geometric and analytic inputs linked below. [pcc:unverified]

| Estimate | Radius coefficient at seven | Saving $b$ | Power of $\log p$ |
|---|---:|---:|---:|
| [#7978](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/README.md) | 2 | 0.14500833 | 0.94294931 |
| Exceptional return count | 2.0245 | 0.14512103 | 0.90325264 |

The improvement comes from counting matrices with many fixed lines more selectively. A low-rank difference from identity fixes many vectors modulo an auxiliary prime. Summing counts on their stabilizer quotients controls those matrices. At higher rank the action usually has smaller eigenspaces. For the remaining principal congruences we use mixing at small levels and the special displacement of rank-one matrices in a packing argument at large levels. This leaves room to increase the radius and drop the earlier logarithmic correction. The harmonic decay constant is unchanged.

A certified orbit has some sign realized by a smooth plane-quartic Jacobian over the ground field with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$. The statement allows arbitrary conductors, all coefficient parities and trace zero. Restricting to orbits with both $F(1)$ and $F(-1)$ prime gives the same absolute bound. There is no prescribed sign or relative paired-prime claim. The auxiliary prime in the proof never enters the certification lists.

## The unchanged test

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. For a root $\pi$ of $F$ put $R=\mathbf Z[\pi,p/\pi]$. Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$.
2. At the least hitting prime and least qualifying root, put $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation.

Use [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). If $n$ vertices are geometrically nonhyperelliptic, the first test implies $n>L/2$ by hyperelliptic descent and Torelli. At least $L-2n$ hyperelliptic vertices have hyperelliptic image, so the second implies $n>L/4$. Invertible ideals have multiplier ring $R$, and ordinary absolute simplicity preserves the endomorphism field under Frobenius powers. Descent up to sign and the canonical embedding give the required quartic. Both signs generate the same ring. Failure leaves existence open.
