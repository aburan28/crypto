# The enlarged harmonic radius

Use the [#7978 setup](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md), with $C=1+\sqrt{(13+5\sqrt{17})/8}$, $\delta=1/C$, $m_*=2.1$, $l=\log Y$. Put
$$
 v=4049/2000,\qquad s=113/500,\qquad \eta=2v-4=0.049.
$$
For angular dimension $D$ and one plus partition size $N\le Y$, our proposed average costs at normalized compact weights seven and eight are respectively
$$
 O(DN^3Y^{10-v\delta}),\qquad O(DN^3Y^{6-4/25}l). \tag{1}
$$
Use the same fifteen-prime squarefree members $m,n\in[Y/2,Y]$ with band $[Y^{0.064},Y^{0.0685}]$, chosen independently and uniformly. Keep original probabilities in restricted sums. The bounds allow arbitrary deletion of occurrences. [pcc:unverified]

## Setup and low ranks

Write $h=(m,n)$. As [before](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md), there are $\asymp Y/l$ members. A prescribed divisor $d$ has frequency $O(1/d)$ if proper and $O(l/d)$ always. We have $\mathbf E h\ll l$ and $\mathbf E h^\delta\ll 1$. Keep $h=1$ at $U=1$ and otherwise split $U\le h<2U$ dyadically. At seven use
$$
 T=vl-\log U .
$$
The [point estimate](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/FIELD.md) and [common truncation](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md) apply unchanged as $T\asymp l$. Extract $DN^3Y^{-v\delta}$. What remains is the average of $U^\delta$ times the integrated fixed sheet counts of returns with $F\le2T$, plus the identity charged the same way. Our target is $O(Y^{10})$. The identity fits by the moment above. Other than the identity we allow fixed powers of $l$ via $\ll_*$ below, exhibiting strict power margins to absorb them.

At a prime $q$ the number of fixed lines on the direct sum of two stationary coordinates and the symplectic four-space is $O(q^{5-\min(2,r_q)})$ for $r_q=\operatorname{rank}_q(\gamma-I)$. This follows by counting projective eigenspaces. Use the bound per occurrence even if deleted. At rational rank one the matrix is unipotent by reciprocity. If $a,b$ are the products of rank-zero primes in the two members and $c=[a,b]$ their least common multiple, the charge is $O(Y^8 ab)$, $ab\le c^2$. Sum over boundedly many divisor pairs per member pair. The [line integral](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/UNIPOTENT.md) at $T/m_*$ and level $c$ gives
$$
 \ll_* Y^8 U^\delta e^{2T/m_*}
$$
with $2v/m_*<2$ and $\delta<2/m_*$.

At rational rank at least two, a nonzero two-row minor bounds the number of primes of rank at most one by a constant since all entries have polynomial height on the charts. Write $d_m,d_n$ for their products within each member. The charge is
$$
 \ll Y^6 d_m d_n ab.
$$
At each fixed matrix prescribe the exceptional prime subsets first. The frequencies cancel $d_m d_n$ up to $O(l^2)$, leaving the indicated $ab$ factor. When interchanging the positive level sum and integral we retain $\gamma\in\Gamma(c)$ and the bound on $ab$. The number of choices **per matrix** is bounded before this interchange. For higher unipotents take $ab\le c^2$ and the [plane and flag bounds](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/PACKING.md). This gives
$$
 \ll_*Y^6 U^\delta e^{(2+1/\sqrt2)T/m_*}\sum_{c\le Y^2}c^{-1}.
$$
The extra power is less than four and the $U$ exponent is negative.

## Nonunipotents with $c>1$

Here $ab=c(a,b)\le 2cU$. Relative to $Y^{10}$ we must absorb $Y^\eta$ from $Y^6e^{2vl}$, allowing for the factor $U^{1+\delta}$ before substituting $T$. Apply [the two principal bounds](COVERS.md). The following table gives the factors left after removing $Y^{10+\eta}$, up to fixed log powers.

| Range and count | Level sum or factor | Power of $U$ |
|---|---|---|
| $Y^{0.064}\le c\le Y^s$, constant term | $\sum_{c\ge Y^{0.064}} c^{-9}\ll Y^{-8(0.064)}$ | $\delta-1$ |
| same range, mixing error | $Y^{-v/4}\sum_{c\le Y^s}c\ll Y^{-v/4+2s}$ | $\delta-3/4$ |
| $c>Y^s$, packing | $\sum_{c>Y^s}c^{1-122/55}\ll Y^{-12s/55}$ | $\delta-1$ |

All $U$ powers are negative. The three savings are $0.512$, $0.054125$ and $0.04930909\ldots$, each strictly greater than $\eta$. The earlier exponent $2.1$ used alone would give only $0.0064$.

## Nonunipotents with $c=1$

At rational rank two the charge after averaging is $\ll_*Y^6$. Use [the vector cover](COVERS.md) with $Q\asymp Y^{1/10}$. Relative to $Y^{10+\eta}$ the two terms are
$$
 \ll_* Y^{-1/5}U^{\delta-2}
       +Y^{-v/4+1/5}U^{\delta-7/4}.
$$
Both savings exceed $\eta$. The single matrix $-I$ costs $O(Y^6)$ per pair before $U^\delta$, sufficient even with $U\le Y$.

Suppose now the rational rank is at least three and $\gamma\ne-I$. Outside a bounded set of band primes the modular rank is at least three and the reduction is not $-I$, by a nonzero third minor and a nonzero entry of $\gamma+I$. Call these primes good. Every eigenspace on the six-space then has dimension at most three. Indeed the one-eigenspace has this bound by rank, and an eigenspace for another eigenvalue of dimension four would make the four-space action scalar, necessarily $-I$. Hence each good occurrence costs $O(q^2)$, saving a power of $q$ from the rank-two majorant.

For each member separately bound the expected multiplier relative to $Y^3$, inserting the condition of no rank-zero prime in that member. There are two possibilities.

1. At least one good prime occurs. Use the proper-divisor probabilities to pay for $d_m$, retaining a saving $Y^{-0.064}$.
2. Every prime lies in the bounded exceptional set. Only boundedly many members are possible. The multiplier is at most $O(d_m)$ since there is no rank-zero prime. As in [#7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md), $d_m$ divides $\operatorname{tr}(\gamma-I)$ and $d_m^2$ divides $\det(\gamma-I)$ by reciprocity at rank one and determinant divisibility. At least one integer is nonzero. The exterior-power bounds give $d_m\ll e^{T/m_*}\le Y^{v/m_*}$, so the average multiplier is $\ll_* Y^{-1+v/m_*}$.

The same argument applies to $n$. At fixed $U$ and matrix we may drop the gcd indicator in the upper bound, keeping the two separate no-identity conditions. Independence then saves $2\min(0.064,1-v/m_*)>0.0719>\eta$ in the exponent. One such worst-case saving alone would not suffice. Use (1) of [COVERS.md](COVERS.md) at level one and $U^{\delta-2}$ to finish. This proves the seven estimate after summing ranges.

## Remaining weights and choices

At eight take $T=4Cl/25$. The [quotient-label calculation](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md) retains both scalar signs. For noncentral matrices and product $t(w)$ of the scalar primes in $w$, the charge is $O((mn)^2h^2t(mn))$. Prescribing the scalar primes outside $h$ costs two possible whole-member logarithms and gives $O(Y^4l^2\sum_{h\le Y}t(h))=O(Y^5l^2)$ by expansion over the bounded scalar set. The integrated return growth fits since $8C/25<1$. Both central terms together cost $O(Y^6l)$ before decay. The [nonharmonic terms](https://github.com/isogeny-labs/crypto/blob/30614b62f84006168ec268248b59fb2528650dcb/research/quartic_stress_20261212/RETURNS.md) of size $O(DY^8l)$ and $O(DY^{11/2}l)$ fit (1). Lower weights still use $O(DY^{10})$.

These radii leave strict power margins on the nonidentity terms at seven. There is no need to subtract a multiple of $\log l$ from $vl$. The split constraints $\eta<12s/55$ and $\eta<v/4-2s$ cannot both hold at $v=2.026$. This is a limitation of these estimates only. ∎
