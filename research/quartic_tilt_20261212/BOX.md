# Sieve with two integral shears

Start with the real cubic $h$ and the hit test in [the theorem](README.md). Write
$$
 h(X+j)=X^3+A X^2+B X+C,\qquad
 (A',B',C')=(A,B+aA,C+bA)
$$
for arbitrary integers $j,a,b$. This change of coordinates is integral affine with determinant one. It changes the test slopes and phases, so the frequency equation must be transformed too.

**Box lemma.** Fix $\eta>0$. Among separable sextics in the original Weil region, count those with no hit at eligible primes up to $p^\eta$, allowing any bounded number deleted. Take any translate of a box in $(A',B',C')$ with widths $O(L_i)$, $L_1\ge1$, $L_2,L_3\ge Q$, $p^{1/2}\le Q\le p$. If
$$
 Q^2\left(\frac1{L_1L_3}+\frac{|a|}{L_2L_3}
 +\frac{|b|}{L_3^2}+\frac1{L_2^2}\right)\le1,
$$
the count is
$$
 \boxed{O_\eta(L_1 L_2 L_3\,Q^{-1}\log p)}.
$$
Constants may also depend on the fixed width multipliers and deletion bound. The widths need not form a geometric progression. [pcc:unverified]

## Prime products and the transformed cone

Use the [variable-product construction of #7920](https://github.com/isogeny-labs/crypto/blob/bc966e44f991ceff5504cb4a8fadc78ff56439d7/research/quartic_sieve_20261212/SIEVE.md). For clarity, choose a fixed $k\ge3$ with $2/k<\eta$. Choose $k-1$ distinct allowed primes in the band $Q^{1/k\pm1/(10k^2)}$ and one more distinct allowed prime completing the product into $[Q/20,Q/10]$. All factors lie between $Q^{1/(2k)}$ and $Q^{2/k}$. The prime theorem for the fixed progression and partial summation give $M\asymp_k Q/\log Q$ distinct moduli, since the initial reciprocal sum is bounded above and below by positive constants, repeated primes have negligible weight and each product has bounded multiplicity.

For a proper divisor $d$ of any product, there are $O_k(Q/(d\log Q))$ multiples on the list by leaving one further prime for last. The reciprocals of all possible proper divisors sum to $O_k(1)$ by expanding powers of the reciprocal sum over the full band. Thus
$$
 \sum_{q\ne r}(q,r)\ll_k M^2
$$
by the divisor sum for gcd, excluding the diagonal before the estimate. Equal-sized sets of prime factors ensure that a whole modulus divides no different one.

At each prime sum the centered indicators of $h(t+p/t)=0$ over $t\ne0$, $t^2\ne p$. Subtract $1/\ell$ per indicator. Each local sum is bounded by seven. For a missed sextic, except at divisors of its nonzero discriminant, the result is the negative of the number of allowed $t$ divided by $\ell$. Only $O_k(1)$ discriminant divisors occur in the band by the Weil bound. Their products affect $o(M)$ moduli by the proper-divisor estimate. The sum $S$ of the $M$ products of local centered sums therefore satisfies $|S|\gg_k M$.

Writing $w=t+p/t-j$, a nonzero local additive frequency has coordinates
$$
 \frac{u}{\ell}(w^2-aw-b,w,1).
$$
Each slope has at most two preimages. Chinese remaindering gives coefficients of size at most $2^k/q$ with support in
$$
 (x,y,z)/q,\qquad (z,q)=1,\qquad (x+ay+bz)z\equiv y^2\pmod q.
$$
The first coordinate is uniquely determined by the other two. Different denominators have different reduced last fractions.

## Close pairs, including common prime factors

Consider two frequencies within $1/L_i$ in each coordinate modulo one. Set $d=(q,r)$ and $m=qr/d$. Their centered difference is $(U,V,W)/m$. Modulo $q/d$ this numerator is the first frequency numerator times $r/d$, and likewise modulo $r/d$ with sign reversed. These moduli are coprime. Thus
$$
 (U+aV+bW)W-V^2\equiv0\pmod{qr/d^2}.
$$
Its absolute value is at most $m^2/Q^2<qr/d^2$ by the box condition and $qr\le Q^2/100$. Hence it vanishes over the integers. This step uses the lifted integer $U'=U+aV+bW$, which need not be centered modulo $m$.

If $W=0$ then $q=r$ by reduction of the last fraction. Conversely $q=r$ forces $W=0$ and also $V=0$ since $q<L_2,L_3$. The modular equation then fixes the first residue. These pairs contribute $O(MQ^2)$.

For $q\ne r$ put
$$
 X=\frac{Q^2}{d}\left(\frac1{L_1}+\frac{|a|}{L_2}+\frac{|b|}{L_3}\right),
 \qquad Z=\frac{Q^2}{dL_3}.
$$
Then $|U'|\le X$, $0<|W|\le Z$, $\sqrt{XZ}\le Q/d$ and $Z\le Q/d$. If $U'=0$ then $V=0$ and there are $O(Z)$ choices. Otherwise $U'W=V^2$ forces $|U'|,|W|$ to have the same squarefree part. Summing over it gives at most
$$
 4\sum_{s\le Z}\sqrt{X/s}\sqrt{Z/s}\ll(Q/d)\log Q
$$
triples, since $U$ is recovered by subtraction. For each last or middle numerator the difference map on the two cyclic groups has kernel of size $d$. Hence there are at most $d^2$ lifts and the first residues are already fixed. Summing over distinct moduli costs $O_k(QM^2\log Q)$. Together with the diagonal the total is $O_k(Q^3/\log Q)$.

Majorize by a product of translated squared sinc functions with widths fixed multiples of $L_i$. Periodizing the triangular transforms gives Fourier support in the stated windows and height $O(L_1L_2L_3)$, with bounded overlap since all $L_i\ge1$. Thus the sum of $|S|^2$ over the entire box is at most a constant times
$$
 L_1L_2L_3 Q^{-2}(Q^3/\log Q).
$$
Divide by $M^2$ to prove the lemma. ∎

## Two choices of coordinates

**Endpoint shear.** At $j=0$, $h(\pm2\sqrt p)=C+4pA\pm2\sqrt p(B+4p)$. If both absolute values are at most $p^{3/2}D$, take $a=0,b=4p$ and widths $(\sqrt p,pD,p^{3/2}D)$. For $p^{-1/4}\le D\le1$ one can take $Q=c pD$ with a small absolute $c$, giving cost $O(p^2D\log p)$. The $4p/L_3^2$ term is essential. This simple choice wastes a narrower endpoint constraint when their sizes differ.

**Divided difference.** For centers $j,j+n$, $n\ne0$, take $a=n,b=0$. Then
$$
 B+nA=\frac{h(j+n)-h(j)}n-n^2.
$$
Thus one may start at the smaller value and use the larger bound divided by $|n|$ as the middle width. This retains the trace offset and the narrower evaluation simultaneously. [COVER.md](COVER.md) specifies the degree of localization needed.
