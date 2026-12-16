# Two evaluation centers for the genus-three exceptional set

[Tilted sieve](BOX.md) · [Root cover and obstruction](COVER.md) · [Input audit](AUDIT.md) · [Exact tests](CHECKS.md)

**Theorem for review.** As the prime $p$ tends to infinity, the number of ordinary absolutely simple genus-three Frobenius sign orbits failing the polarized count of [#7924](https://github.com/isogeny-labs/crypto/pull/7924) is
$$
 \boxed{O_\epsilon(p^{2-4/187+\epsilon})}
 \qquad\text{and hence}\qquad
 \boxed{O(p^{2-1/47})}.
$$
Each passing orbit admits a smooth plane-quartic Jacobian over $\mathbf F_p$ with geometric endomorphism order exactly $\mathbf Z[\pi,p/\pi]$. The argument is unconditional with ineffective constants. It includes trace zero, all parities and arbitrary conductors. It concerns a sign orbit and leaves the prescribed-sign question open. [pcc:unverified]

With the shorter list of [#7920](https://github.com/isogeny-labs/crypto/pull/7920) the corresponding bounds are $O_\epsilon(p^{2-2/425+\epsilon})$ and $O(p^{2-1/215})$. The gain here comes from using both cubic evaluations and a shorter trace interval in a single box. Both prime lists and both certification rules stay unchanged.

## Test and weights

Use the member of $\{F(T),F(-T)\}$ with $a>0$ or $a=0,c>0$, writing
$$
 F(T)=T^6+aT^5+bT^4+cT^3+pbT^2+p^2aT+p^3=T^3 h(T+p/T),
 \qquad h(X)=X^3+aX^2+(b-3p)X+c-2pa.
$$
Ordinarity excludes $c=0$. For a root $\pi$ let $R=\mathbf Z[\pi,p/\pi]$. Let $x_i$ be the real roots of $h$ divided by $\sqrt p$ and put
$$
 W=\prod_{i<j}|x_i-x_j|\prod_i\sqrt{4-x_i^2}.
$$

Let $L$ count principally polarized Deligne classes over the ground field with underlying lattice an invertible $R$-ideal. Let $N$ count the geometrically nonhyperelliptic Jacobians among them. For $\theta=1/22$ or $1/100$, use the primes $\ell\equiv1\bmod4$ up to $p^\theta$ with the same bounded rotation deletions as in the earlier proofs. A hit means a simple nonzero root $t$ of $F$ modulo such a prime with $t^2\ne p$.

* The total-count test passes if fewer than $L/2$ ground-field hyperelliptic curve classes, of all orders, have polynomial $F$. Then $N>L/2$.
* If there is a hit, take the least hitting prime and least such root. With $P=(\ell,\pi-t)$, multiplication of lattices by $P/\bar P$ preserves the polarization parameter and permutes the classes. The neighbor test passes if the number $E$ of hyperelliptic vertices with hyperelliptic image is less than $L/2$. Since $E\ge L-2N$ this gives $N>L/4$.

Either test suffices by [the order and descent argument](AUDIT.md). Failure leaves existence undecided. The count concerns polarized classes, allowing several polarizations on one variety.

## Proof of the bound

Fix $\beta=233/250$, $\eta=3/500$, $0<\kappa\le1/20000$ and $\alpha=9\theta/17$. The analytic cutoff $\eta$ is below both values of $\theta$. The estimates from earlier work are specified in [AUDIT.md](AUDIT.md).

1. **Very small mass.** Count all $W\le p^{-\beta}$. The fixed-trace estimate gives $O(p^{3-11\beta/10}+p^{2-\beta/2}+p^{3/2})$.
2. **Hits.** On $p^{-\beta}<W\le p^{-\alpha}$ charge failures with a hit through $p^\eta$. Such a hit ensures the selected least prime is within this range. On $W>p^{-\alpha}$ charge failures with any hit through $p^\theta$. Every charged failure costs at least $L/2\gg_\kappa p^{3-\kappa}W$ hyperelliptic sources with hyperelliptic image. Distinct polynomials use disjoint sources at each prime. Summing the incidence estimate $O(\ell^6p^4)$ gives
$$
 O_\kappa(p^{1+7\eta+\beta+\kappa}+p^{1+7\theta+\alpha+\kappa}).
$$
3. **Boundary with no short hit.** Count every remaining triple with $W\le p^{-\alpha}$, including any having a later hit. Apply the [new covering lemma](COVER.md) with $\tau=p^{-\alpha}$, valid since $\alpha<1/12$. The contribution is
$$
 O(p^{2-8\alpha/9}(\log p)^5).
$$
4. **Interior with no hit.** A remaining failure has at least $L/2\gg_\kappa p^{3-\alpha-\kappa}$ hyperelliptic curve classes. All miss the upper dyadic band of the prime list. By the projective-line estimate the entire population of such missed curve classes with separable polynomial is $O_\theta(p^{5-\theta}\log p)$. Distinct polynomials again use disjoint sets. Division gives
$$
 O_{\theta,\kappa}(p^{2-\theta+\alpha+\kappa}\log p).
$$

The first five exponents in steps 1 and 2 are at most $1.9748$. The last two savings before logs are $8\alpha/9=8\theta/17$ and $\theta-\alpha-\kappa=8\theta/17-\kappa$. Taking $\kappa$ smaller than $\epsilon$ and absorbing the logarithms proves the two epsilon bounds. At $\kappa=1/20000$ the smaller savings exceed $1/47$ and $1/215$ respectively, as checked by [the exact ledger](ledger.txt). This proves the two pure powers. ∎

## Scope of the improvement

The absolute bound restricts to any subset, including the orbits with $F(1)$ and $F(-1)$ both prime. A relative statement on that subset needs a denominator estimate. The constants here give no practical cutoff for finite $p$.

For the previous proof the savings from the boundary and the interior balanced at $\theta/3$. The new balance is $8\theta/17$. A cluster of three roots at one endpoint limits the continuous determinant-box argument to power $8/9$ in the mass threshold. This [volume calculation](COVER.md#4-an-obstruction-for-this-covering-method) limits a proof method only. The projective-line argument also still pays the full termwise degree cost on two-prime covers. Better exponents could come from arithmetic cancellation, a better family estimate, or a way to use the two counts jointly. The [native checks](CHECKS.md) verify finite ingredients and do not establish the theorem.
