# A box estimate with one logarithm

Use the shifted monic cubic $h(w)=w^3+a w^2+d w+e$ and $F(T)=T^3 h(T+p/T)$. The original coefficients obey $d=b-3p$, $e=c-2pa$. We count only separable $F$ in the original bounded Weil box. They have nonzero integral discriminant of size $p^{O(1)}$. All bounds below tolerate an arbitrary fixed number of deleted auxiliary primes, even if the deletion set depends on $p$. [pcc:unverified]

**Box lemma.** Fix $\eta>0$. Use primes $\ell\equiv1\bmod4$ through $p^\eta$, other than $p$ and the deleted primes. A hit means that $F$ has a simple nonzero root $t$ modulo $\ell$ with $t^2\ne p$. In any translate of a coefficient box for
$$
 h(X+j)=X^3+A X^2+B X+C,\qquad j\in\mathbf Z,
$$
of side lengths at most fixed constants times $L_1,L_2,L_3$, where
$$
 1\le L_1\le L_2=Q\le L_3,\qquad L_1 L_3=Q^2,\qquad p^{1/2}\le Q\le p,
$$
at most $O_\eta(Q^2\log p)$ triples have no hit. Constants also depend on the fixed side multipliers and deletion bound. The log exponent is independent of $\eta$.

## Enough moduli without excessive common factors

Choose a fixed $k\ge3$ with $2/k<\eta$. Put $\beta=1/(10k^2)$. Take $k-1$ distinct allowed primes in
$$
 [Q^{1/k-\beta},Q^{1/k+\beta}],
$$
write $m$ for their product and complete it with one more distinct allowed prime in $[Q/(20m), Q/(10m)]$. Let $\mathcal Q$ be the set of resulting squarefree products. For sufficiently large $p$ every factor lies between $Q^{1/(2k)}$ and $Q^{2/k}$, so no extension of the auxiliary cutoff is needed.

There are $\asymp_k Q/(m\log Q)$ choices of the final prime uniformly by the fixed-progression prime number theorem for a dyadic interval. Deleting the finitely many forbidden primes does not change this. The reciprocal sum over the initial interval stays between two positive constants depending on $k$, by partial summation of the same theorem. Repetition costs $o(1)$ in its fixed powers by the lower bound on a prime factor. Each product has at most $k!$ descriptions. Consequently
$$
 M=|\mathcal Q|\asymp_k Q/\log Q .
$$

For any proper divisor $D$ of a member of this list, let $n_D$ be the number of members divisible by $D$. We have
$$
 n_D\ll_k Q/(D\log Q).
$$
Indeed, leaving one factor of the quotient for last and summing reciprocals over the others proves this by the prime counting upper bound. The last prime must be at least $Q^{1/(2k)}$, so its logarithm is comparable to $\log Q$ whenever there is a choice. Also $\sum_D 1/D\ll_k1$ over these proper divisors by expanding fixed powers of the reciprocal sum over the entire factor band. Squarefreeness and exactly $k$ factors ensure that a divisor equal to a list member divides no other member. Therefore
$$
 \sum_{q\ne r\in\mathcal Q}\gcd(q,r)
 =\sum_D\varphi(D)n_D(n_D-1)
 \ll_k (Q/\log Q)^2 .
$$
One must remove the diagonal **before** using the proper-divisor estimate. The full diagonal alone has size $\asymp Q^2/\log Q$.

## Amplification and support

Set $T_\ell=\{t\ne0:t^2\ne p\}$ and $w_t=t+p/t-j$ in the residue field. Use
$$
 f_\ell=\sum_{t\in T_\ell}({\bf1}_{w_t^3+A w_t^2+B w_t+C=0}-1/\ell),\qquad
 S=\sum_{q\in\mathcal Q}\prod_{\ell\mid q} f_\ell.
$$
For an exceptional triple, every factor away from $\operatorname{disc}F$ equals $-|T_\ell|/\ell$. The discriminant has only $O_k(1)$ prime factors in the band, by its size. Each of those factors spoils at most $O_k(M Q^{-1/(2k)})$ products by the proper-divisor bound. The sextic gives $|f_\ell|\le7$, so $|S|\gg_k M$ on the exceptional set. This argument is made only on the original Weil triples. For the upper estimate we may sum over the whole translated box.

By additive orthogonality the nonzero local frequencies are
$$
 (u w_t^2,u w_t,u)/\ell,\qquad u\ne0,
$$
with coefficient $\ell^{-1}\exp(2\pi i u w_t^3/\ell)$ per term. The slope has at most two preimages. CRT hence gives coefficients of size $\le 2^k/q$ and support in the cone
$$
 \mathcal C_q=\{(x,y,z)/q\bmod1:xz=y^2\bmod q,\ (z,q)=1\}.
$$
The translation changes the slope but preserves this cone. The last coordinate identifies the denominator uniquely.

## Anisotropic clustering

Consider ordered pairs at respective distances at most $1/L_i$ modulo one. Put $g=(q,r)$ and $m=qr/g$. Write the centered difference as $(U,V,W)/m$. Reducing the numerator modulo $q/g$ and $r/g$ shows that $UW-V^2$ is divisible by $qr/g^2$. Its absolute value is at most $2m^2/Q^2<qr/g^2$ since $q,r\le Q/10$. Thus $UW=V^2$ in the integers. This is the step requiring $L_1L_3=Q^2$.

For $W=0$ the fractions force equal denominators and last residues. The middle coordinates then coincide since $q<Q$, and the first coordinates follow from the cone. Equal denominators also force $W=0$ since $L_3\ge Q$. This contributes at most $O(MQ^2)$ pairs.

Otherwise let $U_0=Q^2/(gL_1)$ and $W_0=Q^2/(gL_3)$. For $U\ne0$ the absolute values of $U,W$ have a common squarefree part. The number of possible triples is at most
$$
 4\sum_{s\le W_0}\sqrt{U_0/s}\sqrt{W_0/s}
 \ll (Q/g)\log(2Q).
$$
The $U=0$ contribution is $O(W_0)\le O(Q/g)$. Each possible difference lifts in at most $g^2$ ways, since each of the last two difference maps on cyclic groups has kernel size $g$ and the first residues are determined. Summing the resulting $O(Qg\log Q)$ per distinct denominator pair costs $O_k(Q M^2\log Q)$. This and the diagonal are both $O_k(Q^3/\log Q)$.

Majorize the box by a product of translated squared sinc functions at scales $L_i$, with a fixed sufficiently large dilation to cover the side multipliers. Its Fourier transform is supported in the distance window above and bounded by $O(L_1L_2L_3)=O(Q^3)$. Periodizing the triangular transforms as in [#7915](https://github.com/isogeny-labs/crypto/blob/18f1c4689577b8f14f7444e423b5d032502a44c3/research/quartic_density_20261212/SIEVE.md) yields
$$
 \sum_{\rm box}|S|^2\ll_k Q^3 Q^{-2}(Q^3/\log Q).
$$
Divide by $M^2$ to prove the lemma. ∎

## Why the global second moment stops here

For a single local factor the exact uniform mean square on the coefficient group is $2(\ell-1)|T_\ell|/\ell^2$ by orthogonality and the two-to-one projection. Relative to its squared missing-root value the cost is $2(\ell-1)/|T_\ell|\ge2$. The summands for distinct squarefree denominators are orthogonal on a common full period by reduced last coordinates. Even ignoring this local cost, for arbitrary weights normalized to response one on the ideal missing-root pattern, Cauchy gives diagonal cost at least $1/M$. The absolute-value majorant with volume $Q^3$ therefore already pays order $Q^2\log Q$ on this family. This is a limitation of this global diagonal estimate, not a lower bound on the exceptional set. The [main proof](README.md) applies the box lemma only on a shrinking region and handles the interior by another argument.
