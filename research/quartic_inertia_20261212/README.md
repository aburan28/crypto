# The repeated-prime diagonal in genus three

[Weights and proper parents](WEIGHTS.md) · [Boundary surfaces](STRATA.md) · [Finite trace](TRACE.md) · [Angular estimate](ANGLES.md) · [Checks and review](CHECKS.md)

**Theorem for review.** For each unchanged list of all odd primes through $p^{1/100}$ or $p^{1/22}$, the number of ordinary absolutely simple genus-three Frobenius sign orbits over $\mathbf F_p$ left uncertified by [the test of #7949](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md) satisfies
$$
 \boxed{O\!\left(p^{2-59/462}\log p\,(\log\log p)^3\right)} .
$$
A passing orbit has a smooth plane-quartic Jacobian over the ground field with geometric endomorphism ring $\mathbf Z[\pi,p/\pi]$ for some sign. The bound includes trace zero, arbitrary coefficient parities and arbitrary conductors. Restricting to orbits for which both $F(1)$ and $F(-1)$ are prime gives the same **absolute** upper bound. No prescribed-sign or relative paired-prime conclusion is asserted. [pcc:unverified]

The class saving increases from $1/8$ to $59/462=1/8+5/1848$. The separate unweighted saving for missed hyperelliptic curves increases from $1/8$ to $3/22$. At repeated primes the fourth-power trace error now costs $q^7$ for an ordered pair of lines, down from $q^8$. This removes one gcd from the diagonal price. A second change sharpens the angular mean used on the smaller mass shells.

## Certificate

Write
$$
 F(X)=X^6+aX^5+bX^4+cX^3+pbX^2+p^2aX+p^3=X^3h(X+p/X).
$$
Choose the sign with $a>0$ or $a=0,c>0$, possible by ordinarity since $p\nmid c$. Write $\pi$ for a root, $R=\mathbf Z[\pi,p/\pi]$ and $L$ for the number of ground-field principally polarized Deligne classes on invertible fractional $R$-ideals. Let $N$ count those geometrically nonhyperelliptic.

* Pass if fewer than $L/2$ ground-field hyperelliptic curve classes across all orders have polynomial $F$. Then $N>L/2$.
* A hit is a simple nonzero root $t$ modulo a listed prime $\ell$, with $t^2\ne p$ modulo $\ell$. At the least such prime and least such root put $P=(\ell,\pi-t)$. Multiply the lattice by $P/\bar P$ preserving the trace parameter. Pass if fewer than $L/2$ hyperelliptic vertices have hyperelliptic image under this permutation. There are at least $L-2N$ such sources, so passage gives $N>L/4$.

We use the [order and descent inputs](CHECKS.md). Invertibility gives multiplier ring $R$. Ordinary absolute simplicity keeps the Frobenius field fixed under powers so the order is also geometric. Arithmetic Torelli gives descent up to sign, with the twist absorbed for hyperelliptic curves. A nonhyperelliptic vertex gives a smooth canonical plane quartic at one sign, and changing sign preserves the order. A failure leaves existence open.

## Counting the exceptions

For roots $\sqrt p\,x_i$ of $h$ put
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2},\qquad H=\log p .
$$
Use $\theta=1/100$ or $1/22$ and
$$
 \alpha=18/125,\quad \beta=173/200,\quad\eta=1/10000,\quad
 T=p^{-\alpha},\qquad U=p^{-2/231}.
$$
By the inherited effective comparison exclude $O(p^{3/2}+p^{1/10})$ polynomials and use $L\gg p^3 W/(\log H)^3$ elsewhere.

1. **Smallest masses.** At $W\le p^{-\beta}$ count all strict triples by [the trace-grid moment of #7944](https://github.com/isogeny-labs/crypto/blob/20d2f3625cb383554fe9a5b13502ea9c5e78c077/research/quartic_lefschetz_20261212/BOUNDARY.md). The powers $3-1.31\beta$, $5/2-1.108\beta$, $2-\beta/2$ and $3/2$ have maximum $1.86685<2-59/462$.
2. **Hits.** Charge failures in $p^{-\beta}<W\le T$ with a hit through $p^\eta$ and those in $W>T$ with any listed hit. The chosen least hit lies in the range charged. Each such failure uses at least $L/2$ incidence sources, disjoint across polynomials. The $O(\ell^6 p^4)$ estimate gives $O((\log H)^3(p^{1+7\eta+\beta}+p^{1+7\theta+\alpha}))$. The larger power is $1.8657$.
3. **No short hit.** Remaining failures at or below $T$ have no hit through $p^\eta$. The [two-center bound with the range check below](CHECKS.md) costs $O(p^2 T^{8/9}H^5)$. Its saving $16/125$ exceeds $59/462$ by $17/57750$.
4. **Larger masses.** Every remaining failure has no hit and supplies at least $L/2$ hyperelliptic curve classes with separable integral sextic. For $W>U$ divide [the unrestricted curve count](TRACE.md) by the mass lower bound at $U$. The saving is $3/22-2/231$.
5. **Intermediate masses.** For $T<W\le U$ use shells $\tau/2<W\le\tau$ with $\tau=2^{-j}U$, $j\ge0$, retaining only $W>T$. Every upper endpoint is at least $T$. Divide [the angular count](ANGLES.md) by $\gg p^3\tau/(\log H)^3$ and sum the residual $\tau^{5/16}$ geometrically. The two savings agree,
$$
 3/22-2/231=1/8+(5/16)(2/231)=59/462 .
$$
This proves the stated bound. ∎

**A separate calculation with the earlier angular kernel.** Take $U=p^{-1/120}$ and keep the other new parameters. In [#7949](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md) the minimum exponent of the angular product after extending to $T$ becomes $1/8-(25/32)(18/125)=1/80>0$, with the same prime ceiling. The shell factor is still $\tau^{7/32}$. Thus one gets the weaker saving
$$
 \min\{3/22-1/120,\ 1/8+7/(32\cdot120)\}
 =1/8+7/3840>1/8+1/1000 .
$$
This route does not require the new angular estimate.

## Limits

At $Y=p^{3/22}$ the finite calculation is limited by the full-rank $p^{7/2}$ error. The smaller class exponent comes from dividing by mass and balancing the angular and unrestricted estimates. The new cohomology proof treats finite systems. Extending it to varying algebraic coefficients requires additional arguments for monodromy and weights. These are limits of these bounds, with no lower bound on actual exceptions implied. The finite checks do not certify the asymptotic claims.
