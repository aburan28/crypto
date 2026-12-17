# Genus three with a subpolynomial prime list

[Prime products](PRODUCTS.md) · [Trace and returns](RETURNS.md) · [Tilted boxes](BOX.md) · [Counts](COUNT.md) · [Verification](CHECKS.md)

**Proposed effective estimates for review.** Take sufficiently large primes $p$, write $H=\log p$, $L_2=\log H$, $L_3=\log L_2$. For any fixed $c_0>0$ use all odd primes through
$$
 P=\exp(c_0 H L_3/L_2)=p^{o(1)}.
$$
Let $z$ be the positive root of $z^4+4z=4$, $\sigma_* = 0.154126102745\ldots$ as in [#8002](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/README.md). Set
$$
 b=\frac{3/2}{11-z}=0.1479579227\ldots,\quad
 A=b/c_0,\quad \kappa=\frac{\rho+A+\sigma_*/2}{11-z},\quad
 E_\rho=\rho+A-\kappa .
$$
Use $\rho=1$ for the original test (steps 1 and 3 below) and $\rho=1/2$ for the augmented test (all three steps). On the geometric and harmonic inputs linked below we obtain [pcc:unverified]

* $O(p^{2-b} H^{E_\rho+o(1)})$ uncertified ordinary absolutely simple genus-three Frobenius sign orbits.
* $O(p^{5-b} H^{E_\rho+o(1)})$ ground-field genus-three hyperelliptic curve classes with separable sextic and no hit, unrestricted for the original row and subject to the line bound below for the augmented row.

The little-oh can be replaced by any fixed positive slack with an effective threshold depending on that slack and $c_0$. The following **rounded up** powers of $H$ absorb every iterated logarithm, including the mass cost for classes.

| $c_0$ | Original | Augmented |
|---|---|---|
| 1.39 | 0.99 | 0.54 |
| 5 | 0.921 | 0.470 |

The key saving is in the number of available products. Steering the next prime according to the accumulated log error keeps a wide reciprocal interval available at each step. The factorial for forgetting order costs $H^{A+o(1)}$ once. Independent narrow intervals would charge that exponent twice. No optimality is asserted.

## Unchanged lists

On **each** of the lists through $p^{1/100}$ and $p^{1/22}$ retain the sharper original-list estimates by using the original fixed bands and the earlier line interval $[H^2,p^{1/100000}]$ for the augmented test. In [#8002](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md) the logarithmic factor for curves is $H^{1-(1+\sigma_*/2)/(11-z)}$. In [#8003](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/COUNT.md) it is $H^{1/2-(1/2+\sigma_*/2)/(11-z)} L_2^{1/2-(1/2)/(11-z)}$. Multiply each by $L_2^3$ for classes. These statements use the same respective scopes. The new estimates use the least hit in the actual list and do not require monotonicity of a chosen move.

## Test and certificate

Write
$$
 F(X)=X^6+aX^5+b_2X^4+cX^3+pb_2X^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible since $p\nmid c$. With a root $\pi$ let $R=\mathbf Z[\pi,p/\pi]$ and let $L$ count the ground-field principally polarized Deligne classes on invertible fractional $R$-ideals, called vertices. A hit remains a simple nonzero root $t$ modulo a listed prime $\ell$ with $t^2\ne p\bmod\ell$.

Following [#8003](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/README.md), for the additional check use the following line bound on the source curve. At each prime $H^2\le q\le P$ the Frobenius on its Jacobian's $q$-torsion has at most six stable projective lines. It only restricts the count in the new check.

1. Retain the original pass when fewer than $L/2$ ground-field hyperelliptic classes across all orders have polynomial $F$.
2. Also pass if fewer than $L/2$ such classes with polynomial $F$ satisfy the line bound. The first pass is included here. Equivalently for the estimate, one may use the stronger sufficient test that fewer than $L/2$ of the vertices themselves are geometrically hyperelliptic.
3. Keep the least hitting prime and least qualifying root when a hit exists. With $P=(\ell,\pi-t)$ use the lattice permutation by $P/\bar P$ with unchanged trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image.

Passing certifies a smooth plane-quartic Jacobian over the ground field for some sign with geometric endomorphism ring exactly $R$. The statement includes arbitrary conductors, all coefficient parities and trace zero. The same absolute upper bound holds on restriction to paired primes $F(1),F(-1)$, with no prescribed sign or relative paired-prime claim. Failure leaves existence open.

## Why the extra test is valid

At any $q\ne p$ the element $\pi$ is a unit in $\mathbf Z_q[\pi]$ by its monic polynomial with constant term $p^3$. Hence $R\otimes\mathbf Z_q=\mathbf Z_q[\pi]$. The minimal polynomial has degree six by ordinary absolute simplicity. Division by the monic polynomial gives a basis of six powers, which survives reduction modulo $q$. For an invertible fractional ideal $I$ the module $I\otimes\mathbf Z_q$ is free of rank one over this semilocal ring. Indeed a generator at every residue field can be chosen simultaneously by Chinese remaindering and lifted by Nakayama, giving an isomorphism locally and hence globally. No maximality at $q$ enters.

Under the ordinary Deligne correspondence the prime-to-$p$ Tate module is the corresponding lattice tensored with $\mathbf Z_q$ with its Frobenius action. This comparison follows by taking the canonical lift, identifying prime-to-$p$ torsion by smooth proper specialization and using the complex lattice modulo $q^n$ with the lifted endomorphism. Thus on $q$-torsion we get multiplication by $X$ in $\mathbf F_q[X]/(F)$. Using the inverse Frobenius convention leaves stable lines unchanged. For every rational root $t$, the kernel of $X-t$ consists of the multiples of $F/(X-t)$ modulo $F$ and has dimension one, even for repeated roots. There are at most six lines. Negating Frobenius has no effect on the line count. This proof applies to **invertible** ideal vertices. A general noncyclic realization can have a larger eigenspace.

By [the order and descent inputs](https://github.com/isogeny-labs/crypto/blob/749e80298a3b70a5a5404e7edaaa1eeddbc6b4df/research/quartic_torelli_20261212/INPUTS.md), absolute simplicity keeps the endomorphism field unchanged under Frobenius powers. Endomorphisms over the algebraic closure therefore already descend, and the multiplier ring of an invertible ideal is $R$. The principal polarizations are geometrically indecomposable. Genus-three Torelli and descent up to sign identify geometrically hyperelliptic vertices with distinct ground-field hyperelliptic sources of polynomial $F$, since the sign is absorbed by the hyperelliptic involution. They all satisfy the new line bound. Thus either of the first two passes leaves more than $L/2$ nonhyperelliptic vertices.

At a hit the two simple reciprocal factors split by Hensel lifting. The fractional move is invertible with opposite exponents there, trivial elsewhere, even if other factors repeat. If $n$ vertices are nonhyperelliptic, at least $L-2n$ hyperelliptic vertices have hyperelliptic image. Thus the third pass gives $n>L/4$. For any such nonhyperelliptic vertex descent up to sign and the canonical embedding give the quartic. Both signs generate the same order. These implications also explain why the new failure bound need not bound the failures of step 1 together with step 3 alone.
