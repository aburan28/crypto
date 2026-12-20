# Congruence returns for the new distance

Put $m_*=21/10$, $C=1+\sqrt{39}/3$, $\delta=1/C=(\sqrt{39}-3)/10$. Use the [averaged setup of #7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md). The two averaged dimension bounds there become
$$
 O(DN^3 Y^{10-2\delta}l^{5\delta/4}),\qquad
 O(DN^3 Y^{6-3/20}l)
 \tag{1}
$$
at normalized compact weights seven and eight respectively, with $l=\log Y$. Here $D$ denotes angular dimension, $N$ one plus angular partition size, $N\le Y$. The new saving at seven is about 0.3244998. [pcc:unverified]

## Pointwise evaluation to returns

Use the fixed base charts of #7972 truncated at simple root logs $O(l)$. In a sheet cover with $d_0$ sheets and fixed fraction $f_\gamma$, the interior harmonic term costs at most a constant times
$$
 DN^3 e^{-\delta T}\left(d_0+
   \int\sum_{\substack{\gamma\ne I\\F(x,\gamma x)\le 2T}} d_0 f_\gamma\,dx\right).
 \tag{2}
$$
Indeed [FLUX.md](FLUX.md) applies at each lift. In an $F$-ball of radius $T$, the multiplicity over any quotient point is bounded by the number of sheet stabilizers moving the center by at most $2T$, by comparing lifts to a single representative and using the triangle inequality. Squared point evaluation on an orthonormal family costs the operator bound times the target dimension, fifteen times the coefficient rank. Integrating on the truncated charts captures a fixed fraction of each global norm by [#7961's truncation](https://github.com/isogeny-labs/crypto/blob/ff4e4027fc29a687998943ec7eab71839613d490/research/quartic_angular_20261212/HARMONIC.md). The period divides $4M$ for the retained radical $M\le Y^2$ and the nonconstant-mode loss is polynomial in $MN$, so the same truncation works even for deleted factors and $M<N$. The constant-mode and derivative estimates are unchanged. Sum over algebraic constituents with multiplicities and enlarge to the full integral group as in #7972.

The nonharmonic terms from [#7970](https://github.com/isogeny-labs/crypto/blob/a262efd06179f52255c2a9f05816fde7ca60e1f0/research/quartic_endpoint_20261212/WEIGHT.md) still cost $O(DA/M)$ and $O(DB/\sqrt M)$ for the retained multiplicities, where $A=S^5P^{10}$, $B=S^3P^7$ for single and repeated products $S,P$. Their averages are $O(DY^8 l)$ and $O(DY^{11/2}l)$ by monotonicity, the gcd first moment and $h\le Y$. Both fit (1).

## Counting replacements

Here $T\asymp l$. The integrated count of all returns in (2) is
$$
 O(l^{5/2}e^{2T}).
$$
Use a unit net for $F$ and the [volume estimate](DISTANCE.md). Inside a unit ball differences move the original center by bounded Riemannian distance. The [local packing bound](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/RETURNS.md) cancels the chart density, costing $O(l^2)$ after integrating the two truncated logs. Bounded net-ball enlargements change the volume bound by a constant.

For nonunipotent returns congruent to $I$ modulo $c$, the integrated count is also
$$
 O(l^6 e^{2T} c^{-m_*}).
 \tag{3}
$$
Here is the radius check. Since $F\ge m_*d$, in the exterior power bounds the Riemannian radius parameter is at most $T/m_*$. Thus the trace difference and determinant of $\gamma-I$ are $O(e^{T/m_*})$ and $O(e^{\sqrt2 T/m_*})$ respectively. They are divisible by $c^2$ and $c^4$. For a nonunipotent at least one is nonzero by the reciprocal quartic, so $c\ll e^{T/(2m_*)}$. For large $c$ take $r=m_*\log c$ and a unit net in $F$-radius $2T-r+1$. Its $r$-balls cover the original ball by radial proportionality. Their number costs $O(l^{1/2} e^{2T}c^{-m_*})$. Inside each such ball differences lie at congruence $c$ and move the original point by Riemannian distance at most $2\log c$. The same divisibilities force unipotence there for sufficiently large $c$.

In detail, the [three unfolded estimates](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/UNIPOTENT.md) at Riemannian displacement at most $2R$ and level $c$ are, up to $O(l^4)$,
$$
 c^{-2} e^{2R},\quad c^{-3} e^{(2+1/\sqrt2)R},\quad
 c^{-4}e^{(\sqrt5+1/10)R}.
$$
These are respectively the line, plane and regular flag terms. At $R=\log c$ all are bounded up to logs. As in [#7972](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/PACKING.md), the chart integral of this same small-return count plus the identity is multiplied by the net size. No displaced cusp cutoff occurs. This proves (3), using the all-return bound for bounded $c$.

## Seven, including overlaps

Take two uniform independent fifteen-prime products $m,n$ in $[Y/2,Y]$ with prime exponents in $[0.064,0.069]$ in base $Y$. Write $h=(m,n)$. Separate $h=1$ with $U=1$ and otherwise take $U\le h<2U$ dyadically. Retain the original probabilities in each sum. Take
$$
 T_0=2l-\tfrac54\log l,\qquad T=T_0-\log U .
$$
Then $e^{-\delta T_0}=Y^{-2\delta}l^{5\delta/4}$. Extract this common factor and $DN^3$. The remaining multiplier from evaluation is $U^\delta$, while $e^{2T}=Y^4 l^{-5/2}U^{-2}$. The identity costs $O(Y^{10})$ by the bounded moment $\mathbf E h^\delta$ for $\delta<1$.

For the other terms apply [#7972's full-label averaging](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md) with the following checks.

* A prime at rank $j$ of $\gamma-I$ costs $O(q^{5-\min(j,2)})$ per occurrence, also dominating deletion. At rational rank one, the fixed count is $O(Y^8 ab)$ for the products $a,b$ of identity primes in the two members. Since $ab\le c^2$ for $c=[a,b]$, the line estimate after summing the bounded divisor choices per pair costs at most $O(Y^8 l^4 U^\delta e^{2T/m_*})$. This has strict slack since $4/m_*<2$ and $\delta<2/m_*$.
* At rational rank at least two a nonzero minor of order two restricts rank-at-most-one primes to a bounded set on the polynomial-height charts. Prescribe their products in each member. Their extra first powers cancel with divisor probabilities up to a cost $O(l^2)$, leaving $O(Y^6 l^2 ab)$. For nonunipotents the logs disappear. Each product divides the trace difference and its square divides the determinant, so it is $O(e^{T/m_*})=o(Y)$ and the proper divisor estimate applies. For unipotents sum the rank-two and regular terms with $ab\le c^2$. The cost is at most
$$
 O\left(Y^6 l^6 U^\delta e^{(2+1/\sqrt2)T/m_*}\sum_{c\le Y^2}c^{-1}\right).
$$
The added power of $Y$ is less than four and the net power of $U$ is negative.
* For nonunipotents at $c=1$ use the all-return bound without log enlargement, giving $O(Y^{10}U^{\delta-2})$. For $c>1$ retain $ab=c(a,b)\le2cU$ in (3). The total per range is at most
$$
 O\left(Y^{10} l^6 U^{\delta-1}\sum_{c\ge Y^{0.064}} c^{1-m_*}\right).
$$
The tail saves a fixed power since $m_*>2$. Both geometric sums converge. This retains the contribution from coincident identity primes.

## Eight and the logarithm

Take $T=3Cl/20$. Use [the quotient-label estimate](https://github.com/isogeny-labs/crypto/blob/2d9abb2c1ed1486553eeac17e6487b3fc78fdecf/research/quartic_average_20261212/AVERAGE.md) on all noncentral matrices. Here scalar primes of either sign lie in a bounded set by one nonzero entry difference or off-diagonal entry. With $t(v)$ their product in $v$, the sheet cost is $O((mn)^2 h^2 t(mn))$ including deletions. For fixed $h$ the extra scalar primes in the two quotients cost at most the reciprocals gained from divisibility up to two logs. Summing gives $O(Y^4l^2\sum_{h\le Y}t(h))=O(Y^5l^2)$ by divisor expansion. This fits with strict slack because $2T/l=3C/10<1$. Both global signs cost $O(Y^6 l)$ before decay. This completes (1).

The correction $-(5/4)\log l$ in $T_0$ is needed to match the identity and the all-return bound at $U=1$ in this calculation. With a larger leading radius the upper bound from $e^{(2-\delta)T}$ grows while the identity decreases. The calculation makes no lower-bound claim about actual harmonic dimensions. ∎
