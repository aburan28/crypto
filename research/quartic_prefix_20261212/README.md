# Sparse exceptional products in genus three

[Prefix and metric](PREFIX.md) · [Localized mass bound](CLUSTERS.md) · [Uniform count](COUNT.md) · [Reproduction](CHECKS.md)

**Proposed effective estimates for review.** With $p$ a sufficiently large prime, let $H=\log p$, $L=\log H$, $u=1/g$. Use the complete list of odd primes through $H^g$. Write
$$
 z>0,\quad z^4+4z=4,\quad
 \beta=\frac{3/2}{11-z-u},\qquad B=(1-u)\beta .
$$
On the geometric and harmonic inputs of [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/README.md) the following bounds hold uniformly for $g_*\le g\le15$, in particular at **14, 13 and 12**. [pcc:unverified]

| Population | Upper bound |
|---|---|
| Ordinary absolutely simple genus-three Frobenius sign orbits failing the original test | $p^{2-B+O(1/(gL))}$ |
| Ground-field genus-three hyperelliptic curve classes with separable sextic and no hit | $p^{5-B+O(1/(gL))}$ |

There is no stable-line assumption on the curve count. The limiting savings at $14,13,12$ are about $.13836436,.13762075,.13675218$ respectively.

## Where the cutoff comes from

Use
$$
 C=1+\sqrt{(13+5\sqrt{17})/8},\quad v=Cz,\quad
 r=463/274,\quad a=(2-r)v/4,\qquad
 g_*=\frac{2-a}{5-2v+2a}.
$$
Then $11.98102<g_*<11.98103$. This is the crossover of the two higher-rank bounds for this choice of inputs. It makes no assertion of optimality or practical threshold.

* For $14\le g\le15$, counting only eligible squarefree prefix products removes a loss in both stabilizer sums. The earlier mixing exponent and the earlier central kernel suffice with adjusted cutoffs.
* For the rest of the interval, two faces of the existing homogeneous metric sharpen the nonconstant spherical integral. Smoothing only the part of a central cluster of small mass keeps the small-mass estimate within budget at the new crossing.

The [exact controls](CHECKS.md) separate the arithmetic checks from the geometric and analytic arguments. They include the failed dense count at 14 and the failed old mixing exponent at 13.

## Original test and interpretation

Use the original test of [#8002](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/README.md). Write
$$
 F(X)=X^6+aX^5+b_2 X^4+cX^3+p b_2 X^2+p^2 a X+p^3=X^3 h(X+p/X).
$$
Choose the representative $a>0$ or $a=0,c>0$, possible by ordinarity. With root $\pi$ let $R=\mathbf Z[\pi,p/\pi]$. Let $V$ count the ground-field principally polarized Deligne classes on invertible fractional $R$-ideals, called vertices.

1. Pass if fewer than $V/2$ ground-field hyperelliptic classes across all orders have polynomial $F$.
2. A hit is a simple nonzero root $t$ of $F$ modulo a listed prime $q$, with $t^2\ne p\bmod q$. Take the least hitting prime and least qualifying root. For $\mathfrak p=(q,\pi-t)$ use the permutation by $\mathfrak p/\bar{\mathfrak p}$ with unchanged trace parameter. Also pass if fewer than $V/2$ hyperelliptic vertices have hyperelliptic image under that permutation.

The [order and descent argument](https://github.com/isogeny-labs/crypto/blob/c44860c2c7a7e98209fa4a08d048b37c5f39e3f5/research/quartic_shortlist_20261212/README.md) is unchanged. Absolute simplicity preserves the endomorphism field under Frobenius powers. The multiplier ring on invertible ideals gives the geometric order $R$. Geometrically hyperelliptic vertices give distinct ground-field hyperelliptic sources by Torelli and absorption of the sign by the involution. The two reciprocal simple factors at a hit split by Hensel even when other factors repeat. If $n$ vertices are nonhyperelliptic then at least $V-2n$ hyperelliptic vertices have hyperelliptic image. Either pass supplies a nonhyperelliptic vertex, hence a smooth plane-quartic Jacobian over the ground field for **some sign** by descent up to sign and the canonical embedding. Both signs generate the same order.

All conductor and parity cases and trace zero are included. Restricting to paired primes $F(1),F(-1)$ gives the same absolute upper bound. No prescribed sign or relative paired-prime estimate is implied. Failure leaves existence open.

## Earlier lists

Retain [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/README.md) for $15\le g\le40$, [#8007](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/README.md) for $40\le g\le H^{1/3}/L$, [#8006](https://github.com/isogeny-labs/crypto/blob/c44860c2c7a7e98209fa4a08d048b37c5f39e3f5/research/quartic_shortlist_20261212/README.md) at its own cutoffs $\exp(c_0 H\log L/L)$ and [#8003](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/README.md) and [#8002](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/README.md) on both lists through $p^{1/100}$ and $p^{1/22}$ with their original logarithmic factors. Their augmented estimates retain their respective line conditions. We select the least hit separately on each actual list.
