# A shorter prime list for genus-three sign orbits

[Angular cover](ANGLES.md) · [Coefficient boxes](MESH.md) · [Uniform count](COUNT.md) · [Checks and limitations](CHECKS.md)

**Proposed effective bounds for review.** Let $p$ be a sufficiently large prime, $H=\log p$ and $L=\log H$. Use all odd primes through $H^g$ for each real $8.7\le g\le10$. Put
$$
 u=1/g,\qquad z>0,\qquad z^4+4z=4,\qquad
 \beta=\frac{3/2}{11-z-u},\qquad B=(1-u)\beta.
$$
With the geometric and harmonic inputs of [#8014](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/README.md) the estimates are uniform in this interval. [pcc:unverified]

| Population | Upper bound |
|---|---|
| Ordinary absolutely simple genus-three Frobenius sign orbits failing the original test | $p^{2-B+O(1/(gL))}$ |
| Ground-field genus-three hyperelliptic curve classes with separable sextic and no hit | $p^{5-B+O(1/(gL))}$ |

The second count has no stable-line restriction. At nine the limiting saving is about $.132975$, and at $8.7$ it is about $.132452$. Thus fixed savings $.1329$ and $.1324$ respectively hold eventually on these inputs. We give no practical threshold or optimality claim.

The uniform square-root estimate for the modulus in #8014 loses too much at nine. Two small chords now give an extra factor in the angular mean while requiring only one additional frequency index. A single small long root has four bounded dimension factors. What remains outside the smoothed core is an isolated short root. Its other chords bound the span and endpoint distances from below, so we can retain a smaller modulus. A separate endpoint-cluster bound and a deeper direct count complete the cover. Increasing the weight-eight radius allows the earlier near-shell transition. The present deep comparison still fails at eight.

## Test, sign and geometric order

Keep the [original test](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/README.md). For
$$
 F(X)=X^6+aX^5+bX^4+cX^3+pbX^2+p^2aX+p^3=X^3h(X+p/X)
$$
choose $a>0$ or $a=0,c>0$, using ordinarity. Let $\pi$ be a root and $V$ the number of ground-field principally polarized Deligne classes on invertible fractional ideals of $R=\mathbf Z[\pi,p/\pi]$, called vertices.

1. Pass if fewer than $V/2$ ground-field hyperelliptic classes across all orders have polynomial $F$.
2. A hit is a simple nonzero root $t$ of $F$ modulo a listed prime $q$ with $t^2\ne p\bmod q$. Use the least such prime and least qualifying root. For $\mathfrak p=(q,\pi-t)$ use the permutation by $\mathfrak p/\bar{\mathfrak p}$ with unchanged trace parameter. Also pass if fewer than $V/2$ hyperelliptic vertices have hyperelliptic image.

By the [order and descent argument](https://github.com/isogeny-labs/crypto/blob/c44860c2c7a7e98209fa4a08d048b37c5f39e3f5/research/quartic_shortlist_20261212/README.md), the multiplier ring on the invertible ideals is the geometric order under absolute simplicity. The two simple reciprocal factors split locally even with other repeated factors. Torelli and the hyperelliptic involution give distinct ground-field sources from hyperelliptic vertices. If there are $n$ nonhyperelliptic vertices, at least $V-2n$ hyperelliptic vertices have hyperelliptic image. Either pass therefore supplies a nonhyperelliptic vertex. Descent up to sign and the canonical embedding give a smooth plane-quartic Jacobian over the ground field for **some sign**, with the same order for either sign.

All conductors, parities and trace zero are included. The estimate on restriction to paired primes $F(1),F(-1)$ is absolute. No sign is prescribed and failure leaves existence open.

## Existing ranges

Retain [#8014](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/README.md) for $10\le g\le12$, [#8012](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/README.md) on its interval through 15, [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/README.md) through 40, [#8007](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/README.md) through $H^{1/3}/L$ and [#8006](https://github.com/isogeny-labs/crypto/blob/c44860c2c7a7e98209fa4a08d048b37c5f39e3f5/research/quartic_shortlist_20261212/README.md), [#8003](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/README.md) and [#8002](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/README.md) on their own lists with all stated logarithmic factors and restrictions on augmented estimates. Select the least hit on each actual list.
