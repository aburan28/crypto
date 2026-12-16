# Trace audit and averaged dimensions

Take the [weighted distribution](PRODUCTS.md), angular dimension $D$, partition size plus one $N\le Y$, $l=\log Y$. The proposed averaged absolute dimensions including expansion are [pcc:unverified]
$$
 \begin{array}{c|c}
 \text{normalized compact weight}&\text{upper bound}\\ \hline
 7 & D N^3 Y^{10-z}H^{-\sigma_*/2+o(1)}\\
 8 & D N^3 Y^{28/5+o(1)}\\
 \le6 & D Y^{10+o(1)} .
 \end{array}
$$

## Which uniform estimates are used

Use [#8003's trace proof](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/TRACE.md) before its fixed-label averages. For a monomial in a pair $m,n$ let $e_q$ be its positive multiplicities, $M$ their radical and $A_0=\prod q^{5e_q}, B_0=\prod q^{4e_q-1}$. There are $s\le 2k+O(H/L_2)$ primes in the full pair, with reciprocal sum $o(1)$. Local expansion constants have product $C_0^s=Y^{o(1)}$ for each fixed $C_0>1$. On the cores alone this is $H^{o(1)}$. The distinction matters at seven.

* Eventually $P<p^{1/22}$, so every finite similitude group order is prime to $p$ by its order formula. The fixed five-adic comparison and cellular rank estimates apply without charging the product group order. The even transvection parameters surject independently by CRT, with Zariski dense finite kernel. Thus on each ordering twist take the exact independent coset mean in degree ten for the constant angular type and zero there otherwise. Use the same vanishing above weight eight outside that term as in [the normalized reduction](https://github.com/isogeny-labs/crypto/blob/e43341e71aec564b72ae77dd3e2da22efe3b4478/research/quartic_middle_20261212/TRACE.md).
* The even meridian cycle fractions are $O(1/q)$ independently, since local periods divide the distinct primes. Fixed-depth restriction, complementary orbits, boundary and support in the linked trace proof give costs $C_0^s D A_0/M$ and $C_0^s D B_0/\sqrt M$ at seven and eight. Restoring deletions increases these bounds. The full ratios are $(mn)^4 h$ and $(mn)^{5/2}h^{3/2}$ for $h=(m,n)$. By the first moment and $h\le Y$ their averages are at most $Y^{8+o(1)},Y^{11/2+o(1)}$ before angular dimension. Lower weights use the fixed cellular bound $O(D A_0)$ with $A_0\le Y^{10}$. At eight we may alternatively use $O(C_0^s D B_0)$ throughout by the cellular bound on the elliptic quotient. These cellular estimates require no restriction on $N$.
* At seven the single odd divisor uses the whole permutation system on the second block after level-four transfer. Summing first-block ranks with multiplicities reinstates that system before estimating cohomology. There is no decomposition constant per prime in this term. The [domain](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/DOMAIN.md), [evaluation](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/FIELD.md) and [two-lift bound](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/PRODUCTS.md) are unchanged. Truncation uses $4M\le4Y^2$ and $N\le Y$, even for an empty monomial. In common truncated Siegel charts the conjugating matrices and inverses have polynomial height in $Y$ since split coordinates are $O(\log Y)$ in logarithmic units and the unipotent coordinates are bounded. All returns at radius $O(\log Y)$ therefore have integral entries and fixed minors of polynomial height. Prime divisors in the core band of **each nonzero** such integer number $O(k)$, with $2^{O(k)}$ subset or sign choices. This argument is at the original center, before any enlargement of integrals.

## Tight terms at seven

Use [#8002's radius and level integral](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/RETURNS.md). For $U\le h<2U$ dyadic including $U=1$ put
$$
 C=1+\sqrt{(13+5\sqrt{17})/8},\quad v=Cz,\quad
 \lambda=5/4,\quad d_0=C\sigma_*/2,\qquad T=vl-\lambda\log U+d_0\log l .
$$
Use the same $T\asymp l$ for every deletion of this pair. Extract $DN^3 Y^{-z}l^{-\sigma_*/2}$ leaving the range factor $U^{\lambda/C}$ inside. The target is $Y^{10}H^{o(1)}$.

For a fixed return with $F_q$ fixed lines the absolute expansion sum at an auxiliary prime of full multiplicity $e$ is $(1+F_q)^e$. Repeated core primes allow one additional $F_q^2$. The latter cost $2^{O(k)}$. At identity $F_q=1+\cdots+q^5$, so the remaining ratio to $q^{5e}$ has product $\prod(1+O(1/q))=O(1)$. Average using $\mathbf E h^{\lambda/C}\le H^{o(1)}$.

A rational transvection fixes $1+\cdots+q^4$ lines except at identity primes, counting the stationary plane. If $a\mid m,b'\mid n$ collect the latter, the bound is $Y^8 ab'H^{o(1)}$. Retain the principal condition at $j=[a,b']$. The two-lift cutoff is $E_1\ll e^{T/v}T^{-d_0/v}\ll YU^{-\lambda/v}$. The line integral costs $O(E_1^2/j^2)$ by integrating the split density $e^{-4s}ds$ over $|i|e^{-2s}\le E_1$ and summing nonzero $i\in j\mathbf Z$. Dropping the other restrictions costs precisely the divisor majorant
$$
 \sum_{a\mid m,b'\mid n}\frac{ab'}{[a,b']^2}
 =2^{\omega(h)}\prod_{q\mid mn}(1+1/q).
$$
A shared prime gives $2+2/q$. Since all primes eventually exceed sixteen, $2^{\omega(h)}\le h^{1/4}$. The remaining decay $U^{-\lambda(2/v-1/C)}$ has exponent less than $-1/2$. The dyadic sum converges even without its probabilities. Charging $C_0^s$ here would lose the asserted log power.

## Strict ranks at seven

For these and the noncentral terms at eight discard auxiliary labels at their full cost $Y^{.010+o(1)}$ after the positive fixed-label majorization. This changes neither the radius nor the truncation. Use the [homogeneous rank estimates](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/RETURNS.md) and [signed estimates](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/RETURNS.md). Suppress $Y^{o(1)}$ throughout this section. The cores are independent with divisor probabilities $\le H^{O(1)}/e$ for **all** divisors $e$. When using those probabilities first bound any needed power of $h$ on its range, keep the indicated level conditions, then drop the range indicator at a fixed matrix. Exceptional divisors drawn from fixed nonzero minors have only $2^{O(k)}$ choices. Thus paying two such products by frequencies costs at most $H^{O(1)}$, even when the two cores share primes.

Put $E=e^{T/v}$, $J_2=e^{100T/151}$. Minus identity costs $Y^6$ before range weight. For rational rank at least two of $\gamma-I$ a nonzero second minor controls modular rank at most one. At low ranks pay these divisors as above and keep remaining identity factors at most $j^2$ with principal level $j$. The moving-plane bound uses the pairing divisor also at overlapping primes. It gives $Y^6 E^{7/2}\sum j^{-2}$. The unipotent plane and regular flag give respectively
$$
 Y^6 e^{(2+1/\sqrt2)T/2.1}\sum_{j\le Y^2}j^{-1},
 \qquad Y^6 e^{(\sqrt5+.1)T/2.1}\sum_{j\le Y^2}j^{-2}.
$$
All three rates exceed $1/C$.

At nonunipotent ranks three and four outside minus identity mark the core primes of modular rank at most two or scalar minus by $z_m$, rank at most one by $r_m$, and put $x_m=r_m a$ with $a$ the core identity divisor. The per-core bound is $Y^2 z_m x_m$. A third minor and entry of $\gamma+I$ control the choices. As in the linked estimates $W=[x_m,x_n]\ll E$ by trace divisibility at rank three and determinant divisibility at rank four with $\sqrt{J_2}\le E$. Keep $x_m x_n\le Wh^2\le4WU^2$ and pay $z_m,z_n$ by frequencies.

Every prime in $W$ occurs to exponent at most two. If $\operatorname{rad} W<Y^{.19}$ then $W<Y^{.38}\le Y^{.42}$. Otherwise keep the first subproduct $Q$ of distinct primes crossing $Y^{.19}$ in increasing order. Since $1.1/k\le.02$ eventually, $Q\le Y^{.21}$. Each prime has modular rank at most one. By CRT and symplectic transitivity, primitive vectors have stabilizer index $\prod_{q\mid Q}(q^4-1)$ and at least $\prod_{q\mid Q}(q^3-1)\gg Q^3$ such vectors are fixed, uniformly by convergence of $\sum q^{-3}$. Sum the periodized bound over vectors and divide by this lower bound to obtain $Q^{-3}e^{2T}+Qe^{1.7T}$ up to log powers. Summing over **all integers** in the indicated interval gives the three powers, including the small-radical case,
$$
 4.42+2v,\quad 5+2v-.38,\quad 5+1.7v+.42 .
$$
The remaining range exponent is at most $2+\lambda/C-\lambda\min(2,1.7+1/v)<0$. All six rank powers including the low ranks stay below $10-.100$ even after adding $.010$.

## Eight

Use $T=.400Cl$ and the old homogeneous field. For the global signs keep the full projected labels, bounded by $C_0^s(mn)^3 h$ including expansion. Their average is $\le Y^{6+o(1)}$. For other elements use the auxiliary charge above.

* For signed noncentral unipotents let $u,v'$ be the two cores, $g=(u,v')$, and $t$ the product of distinct scalar primes of its argument. The bound is $Y^4 g\, t(uv')t(g)$. A nonzero entry of the signed difference controls scalar choices. Prescribing $g$ and scalar parts $a,b'$ of the coprime residual quotients costs $\le H^{O(1)}/(g^2ab')$. Retain $j=t(g)$ with its principal condition up to the common sign. Summing $j^2/g$ for multiples of $j$ costs $O(j\log Y)$. Against the inverse level powers $j^{-2},j^{-3},j^{-4}$ this loses at most logs. The power is at most $4+(2+1/\sqrt2)(.400)C/2.1$.
* Otherwise nonzero second minors of both signed differences control rank-at-most-one products $z_u,z_{v'}$ for either sign. Use $Y^2 g z_u z_{v'} t(u)t(v')$. The signed trace-square or determinant bound gives $j=t(uv')\ll e^{T/v}$. Bound $g\le Y$, $t(u)t(v')\le j^2$ and pay both $z$ products as before. Each $j$ has at most $2^{2k}$ sign patterns. Differences in one pattern are principal. The original-center packing at radius $2.5\log j$ gives $Y^3 e^{2T}\sum_{j\ll e^{T/v}}j^{-1/2}$ up to $Y^{o(1)}$, hence power at most $3+2.2(.400)C$.

Both exponents plus $.010$ are below six. Evaluation saves $Y^{-.400}$, giving the stated result. ∎
