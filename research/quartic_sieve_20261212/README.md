# A subquadratic exceptional set for genus-three plane Jacobians

[Inherited inputs and new prime range](INPUTS.md) · [Box sieve](SIEVE.md) · [Boundary](BOUNDARY.md) · [Hyperelliptic pencils](PENCILS.md) · [Exact checks](CHECKS.md)

**Theorem for review.** As the prime $p$ grows, at most
$$
 \boxed{O\!\left(p^{\,2-1/800}\right)}
$$
ordinary absolutely simple genus-three Frobenius sign orbits fail the polarized count below. Every passing orbit admits a smooth plane-quartic Jacobian over $\mathbf F_p$ with geometric endomorphism ring exactly $\mathbf Z[\pi,p/\pi]$. This is an unconditional written argument with ineffective constants. It includes trace zero, every coefficient parity and arbitrary conductors. [pcc:unverified]

The conclusion concerns **some sign in the orbit**. It does not imply that a specified signed polynomial has a plane model. The preceding [#7915](https://github.com/isogeny-labs/crypto/pull/7915) gave $O_\epsilon(p^{2+\epsilon})$. Here a separate argument using only its geometric and analytic inputs gives $O(p^2\log p)$ with a fixed log exponent. Going below quadratic also uses a two-prime equidistribution estimate for a family of curves, proved in [PENCILS.md](PENCILS.md). Those auxiliary primes are unrelated to primality of the two Jacobian orders.

## 1. The count and its two sufficient tests

Use the orbit of $F(T)$ and $F(-T)$, where
$$
 F(T)=T^6+aT^5+bT^4+cT^3+pbT^2+p^2aT+p^3=T^3h(T+p/T),
 \qquad h(X)=X^3+aX^2+dX+e
$$
with $d=b-3p$, $e=c-2pa$. Choose $a>0$ or $a=0,c>0$ as the representative. Ordinary excludes $a=c=0$. Choose a root $\pi$, put $R=\mathbf Z[\pi,p/\pi]$, $B=\mathbf Z[\pi+p/\pi]$ and set
$$
 D=|\operatorname{disc}R|/\operatorname{disc}B,\qquad W=\sqrt D/p^3 .
$$

Let $L$ count ground-field isomorphism classes of principally polarized Deligne modules whose underlying lattice is an invertible $R$-ideal. Let $N$ count those that are geometrically nonhyperelliptic Jacobians. The [order calculation](INPUTS.md) gives
$$
 L\gg_\kappa p^{3-\kappa} W
$$
for every fixed $\kappa>0$. Each vertex has geometric endomorphism ring $R$, the smallest ring possible since every representative contains Frobenius and Verschiebung. The count is of **polarized** varieties. Several polarizations on the same underlying variety can contribute.

Every vertex is geometrically indecomposable by absolute simplicity, hence a smooth Jacobian geometrically by the dimension-three theorem of Oort and Ueno. Arithmetic Torelli descends the curve up to the central sign on the Jacobian. On the hyperelliptic locus the involution absorbs that sign, so each such vertex is a ground-field hyperelliptic Jacobian. On the other locus the descended canonical plane model gives the assertion since the sign preserves the geometric ring. See [the descent and references in #7915](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/README.md).

Fix $\theta=1/100$. Use primes $\ell\equiv1\bmod4$ up to $p^\theta$, omitting the bounded list of [low-order rotations](INPUTS.md#2-uniform-incidence-with-bounded-prime-deletions). A hit means that $F$ has a simple nonzero root $t$ modulo such a prime with $t^2\ne p\bmod\ell$.

* **Total count.** Let $H$ be the number of ground-field hyperelliptic curve classes at $F$, regardless of endomorphism ring. If $H<L/2$, then $N>L/2$.
* **Neighbor count.** If there is a hit, use the least eligible prime and its least such root. Put $P=(\ell,\pi-t)$, $J=P/\bar P$. At $\ell$ the two simple reciprocal factors give distinct $\mathbf Z_\ell$ summands, even if the other factors repeat. Thus $P$ is invertible and $J\bar J=R$. Tensoring by $J$ with unchanged polarization parameter permutes the $L$ vertices, with inverse given by $\bar J$. Multiplication by $\ell$ between the lattices gives multiplier $\ell^2$ and kernel elementary divisors $(1,\ell,\ell,\ell,\ell,\ell^2)$. Let $E$ count vertices with both source and image hyperelliptic. Since $E\ge L-2N$, a count $E<L/2$ gives $N>L/4$.

A pass means **either** test succeeds. This differs from asking for a small-prime hit for every passing orbit. In particular if no hit exists, the total count can still succeed. Failing both tests is not a proof that a plane Jacobian is absent.

## 2. Extremely low mass and hits

Take $\kappa=1/4000$ and $\beta=23/25$. The [negative moment and refined slice estimate](BOUNDARY.md) give
$$
 \#\{W\le p^{-\beta}\}
 \ll p^{3-11\beta/10}+p^{2-\beta/2}+p^{3/2}.
$$
The largest exponent here is $1.988$. The previous unsmoothed $O(p^2)$ rounding term would preclude the present conclusion.

For $W>p^{-\beta}$ and a hit, a failure costs at least $L/2\gg p^{3-\beta-\kappa}$ hyperelliptic sources with hyperelliptic image. At fixed $\ell$ distinct assigned polynomials have disjoint source sets. Ground-field polarized hyperelliptic Jacobians determine their curve classes by Torelli. The [incidence bound](INPUTS.md) limits the total to $O(\ell^6p^4)$ even allowing a geometric target. Summing over the chosen primes costs $O(p^{4+7\theta})$. Thus there are at most
$$
 O(p^{1+7\theta+\beta+\kappa})=O(p^{1.99025})
$$
such failures. This handles hits even in the thin region below.

**Independent fallback.** Apply the [variable-product box sieve](SIEVE.md) to the entire coefficient box with $Q=p$. It bounds all no-hit triples by $O(p^2\log p)$, irrespective of the polarized count. Together with the previous two estimates this proves the fixed-log result without any pencil argument. The log exponent does not depend on $\theta$.

## 3. No hits, separated by distance to the boundary

Set $\alpha=1/125$ and $t_0=p^{-\alpha/6}=p^{-1/750}$.

**Thin part.** For $W\le p^{-\alpha}=t_0^6$ use the [translated box cover](BOUNDARY.md). A close root pair or a root near an endpoint places the coefficients in one of $O(t_0^{-1})$ translated boxes with sides of orders $\sqrt p, pt_0,p^{3/2}t_0^2$. Their first and last scales multiply to the square of the middle one, preserving the determinant argument. The total number with no hit is at most
$$
 O(p^2t_0\log p)=O(p^{2-1/750}\log p).
$$

**Interior.** For $W>p^{-\alpha}$ we have $L\gg p^{3-\alpha-\kappa}$. If the total count also fails, at least $L/2$ hyperelliptic curve classes have this polynomial. None can have fully split regular Frobenius at any allowed prime in $[p^\theta/2,p^\theta]$, since that would give a hit. The [Morse pencil bound](PENCILS.md) gives $O(p^{5-\theta}\log p)$ such curve classes in all. Again different polynomials use disjoint classes. Division gives at most
$$
 O(p^{2-\theta+\alpha+\kappa}\log p)
 =O(p^{1.99825}\log p)
$$
interior failures.

Combining the estimates proves the slightly stronger $O(p^{2-1/750}\log p)$. Since $1/750-1/800=1/12000>0$, the advertised pure power follows. There is no fitted exponent or assertion of a useful numerical threshold. ∎

## 4. Scope and remaining limits

The full population has order $p^3$ by the [earlier denominator argument](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/README.md#denominator-and-two-prime-consequence). Hence the proportion failing these sufficient tests is $O(p^{-1-1/800})$. For any specified subset, in particular the orbits with prime values at both $1$ and $-1$, the same **absolute** bound applies. A relative statement in that subset requires a separate denominator estimate.

The fixed-trace moment meets a corner obstruction at gains beyond $1/9$. The global absolute Fourier estimate has a diagonal obstruction described in [SIEVE.md](SIEVE.md). In the pencil estimate the two-prime group-size cost forces $42\theta+1/2\le1-\theta$ to keep the stated saving. These are bottlenecks of the arguments, not limits on the truth of a stronger theorem. Improving the $1/750$ saving substantially would require more than changing the final logarithm absorption.

[CHECKS.md](CHECKS.md) gives commands, controls and limitations. The general proof is a mathematical argument awaiting review. The Rust outputs check finite ingredients and earlier regression data. [pcc:unverified]
