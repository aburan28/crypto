# A genus-three class saving strictly greater than one seventh

[Plane sections](SLICES.md) · [Localized incidence](INCIDENCE.md) · [Angular estimate](ANGLES.md) · [Class calculation](COUNT.md) · [Audit and replay](CHECKS.md)

**Proposed theorem for mathematical review.** For a sufficiently large prime $p$ use either list of **all odd primes** through $p^{1/100}$ or $p^{1/22}$. Among ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$, the number left uncertified by the test below is
$$
 \boxed{O\!\left(p^{2-g}(\log p)^{1-2\kappa/11}(\log\log p)^3\right)} ,
 \qquad g=\frac17+\frac2{11}\left(b-\frac17\right),
$$
where
$$
 \delta=\frac{\sqrt2}{1+2\sqrt5},\quad
 b=\frac{3/2}{11-2\delta},\qquad
 \kappa=\frac{1-2\delta}{11-2\delta}.
$$
Thus $g\approx0.14289896$, a gain of about $0.00004182$ over the [previous class exponent](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/README.md). The [finite missed-curve saving](https://github.com/isogeny-labs/crypto/blob/e619d192e8e219d1f158313213f864afed27ca1b/research/quartic_eight_20261212/README.md) remains $b\approx0.14308715$. These are exponents in upper bounds, with no estimate of observed frequencies. [pcc:unverified]

The analytic constants are effective. The conclusion allows trace zero, arbitrary coefficient parities and arbitrary conductors. A certified orbit contains a polynomial realized over the ground field by a smooth plane-quartic Jacobian with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$. Restriction to orbits with both $F(1)$ and $F(-1)$ prime gives the same **absolute** bound. No prescribed sign or relative paired-prime count is asserted.

## The unchanged test

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. For a root $\pi$ of $F$ put $R=\mathbf Z[\pi,p/\pi]$. Let $L$ count ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. A hit is a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

1. Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$.
2. At the least hitting prime and least qualifying root, put $P=(\ell,\pi-t)$ and multiply the lattice by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation.

Use [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md). If $n$ vertices are geometrically nonhyperelliptic, the first test implies $n>L/2$ by hyperelliptic descent and Torelli. At least $L-2n$ hyperelliptic vertices have hyperelliptic image, so the second implies $n>L/4$. Invertible ideals have multiplier ring $R$, and ordinary absolute simplicity preserves the endomorphism field under Frobenius powers. Descent up to sign and the canonical embedding give the required quartic. Both signs generate the same ring. Failure leaves existence open.

## Where the gain comes from

Write $\sqrt p\,x_i$ for the roots of $h$ and $W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}$. Dividing the old incidence estimate by the mass lower bound near $W=p^{-6/7}$ blocked a strict gain. There are two ways the new proof gets past this.

* Away from the two endpoint clusters a direct integral in ordered gaps gives a stronger sublevel bound. At a cluster, cut the incidence hypersurfaces into curves. A forced even degeneration supplies nontrivial unipotent inertia. The invariant fraction in an endomorphism system of a symmetric power then tends to zero, giving a localized incidence estimate.
* At larger masses the sharp coefficient volume implies a Haar sublevel bound of exponent $7/3$. A rebalanced angular kernel and sieve give a surplus $2/9$ after division by mass. Crossing with the finite estimate yields the stated exponent, doubling the increment that the previous $1/10$ surplus would have given.

The remaining difference from $b$ is $9(b-1/7)/11$. The incidence and volume errors here would still fit at $b$. Closing the remaining gap requires more control at large masses, such as a version of the finite weight-eight estimate uniform in growing angular coefficients. The numerical checks are separate from the proposed proof.
