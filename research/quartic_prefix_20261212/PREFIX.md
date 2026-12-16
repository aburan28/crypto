# Two savings in the higher-rank return estimate

Use [the stated parameters](README.md). Throughout put $G=gL$, $P=e^G$, $l=\log Y\asymp H$, and allow a factor $\mathcal E=\exp(O(H/G))$ in each upper bound. A fixed product of such factors, including any fixed power of $H$, is admissible. The constants are uniform on the stated compact range of $g$. We work at normalized weight seven on the original truncated charts of [#8007](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md). [pcc:unverified]

## Eligible exceptional levels

Fix $a$ in $[.19,.21]$. The set $\mathcal Q$ of squarefree products of primes in $[e^{-7}P,P]$ in the interval $[Y^a,P Y^a]$ satisfies
$$
 |\mathcal Q|\le \mathcal E Y^{a(1-u)}.
$$
Indeed a product of $j$ primes has
$$
 a l/G\le j\le (a l+G)/(G-7)=a l/G+O(H/G^2+1).
$$
By the effective prime bound the number $N$ of eligible primes is $O(P/G)$. For each feasible length use $\binom Nj\le(eN/j)^j$. Here $j\asymp H/G$, so $\log(eN/j)\le G-L+O(1)$. Multiplication gives $a l(1-u)+O(H/G)$ since $G=O(H/G)$. Summing over lengths preserves the bound. In particular
$$
 \sum_{Q\in\mathcal Q}Q^{-3}\le\mathcal E Y^{-(2+u)a},
 \qquad \sum_{Q\in\mathcal Q}Q\le\mathcal E Y^{(2-u)a}.
$$
The overshoot by one prime costs at most $P$, also absorbed by $\mathcal E$. No ordering factor is charged for a level once selected.

## Sharper integral for the same subgroups

Let $X\ge Z\ge0$ be the two doubled Cartan log singular values, using $Z$ here to avoid the sieve scale. The [two-lift inclusion](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/PRODUCTS.md) puts the relative return at the original center in the ball $F_0\le2T$ for the [homogeneous metric](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/DOMAIN.md). This follows from containment of each lift in $F_0\le T$ and the triangle inequality for $F_0$. The nonhomogeneous exhaustion need not be a metric.

In [the periodized count](https://github.com/isogeny-labs/crypto/blob/df203d4f4d6e0b00dc7105d3201dcd1ca2880f8c/research/quartic_mixing_20261212/COVERS.md) for a subgroup of index $D$, integrate the right-compact mass-one bump pairing on this homogeneous region with a bounded enlargement for both bump endpoints. Indeed $F_0\le3d_{\rm Riem}$ permits enlargement by six for unit bumps. Alternatively each of the two linear constraints below is a positive combination of the top log singular value and the top exterior-square log norm, so each increases by at most a constant under multiplication by the two bumps. It suffices to integrate over their joint enlarged region. Both constraints hold before enlargement,
$$
 2X+Z\le F_0,\qquad 2.33X+.48Z\le F_0.
$$
The first follows from the supporting term with Euclidean correction in $F_0$ by Cauchy. The Haar density is $O(e^{2X+Z})$, giving constant projection cost at most a fixed polynomial in $1+T$ times $e^{2T}/D$ with unnormalized quotient measure.

On the orthogonal complement of constants the [rotation estimate](https://github.com/isogeny-labs/crypto/blob/df203d4f4d6e0b00dc7105d3201dcd1ca2880f8c/research/quartic_mixing_20261212/MIXING.md) contributes a polynomial times $e^{-(X+Z)/4}$ times the squared bump norm. Uniformity in the subgroup uses the full-group displacement-two majorant for that norm, whose integral on the original charts costs only powers of $l$. The resulting density exponent is
$$
 \frac74X+\frac34 Z
 =c(2X+Z)+d(2.33X+.48Z),\qquad
 d=\frac{1}{4(2.33-.96)},\quad c=\frac34-.48d>0.
$$
Thus the nonconstant integral costs at most a fixed log power times $e^{rT}$ with
$$
 r=2(c+d)=\frac32+\frac{26}{137}=\frac{463}{274}.
$$
The enlarged region has polynomial flat area and the bounded enlargements cost constants. Both linear constraints are tight on $Z/X=33/52$ in this relaxed region. We have used the same spherical input as before, and no assertion of sharpness for the actual integral is needed. The resulting subgroup estimate, up to fixed log powers, is
$$
 I_D(T)\ll e^{2T}/D+e^{rT}.
$$

## When a level can be fixed

Use the [original square and trace reduction](COUNT.md). For independent products $m,n$ with $h=(m,n)$ take $U\le h<2U$ dyadic, including $U=1$. Put
$$
 \lambda=5/4,\qquad
 T=v l-\lambda\log U+(C\sigma_*/2)\log l
$$
with [the earlier endpoint constant](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/DOMAIN.md). After evaluation extract $D_0 N_0^3Y^{-z}l^{-\sigma_*/2}$ for angular dimension $D_0$ and one plus partition size $N_0\le Y$. The budget is $\mathcal E Y^{10}$ including $U^{\lambda/C}$. Keep this common radius for all deletions in a pair.

Fix a return $\gamma$ on the chart, with $A=\gamma-I$ of rational rank three or four, outside the unipotent terms and minus identity. As in [#8010](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/COUNT.md), in $m$ let $z_m$ collect modular rank at most two or scalar minus, $r_m$ collect rank at most one, and $a_m$ collect identity primes. Put $x_m=r_m a_m$ and similarly on $n$. The two label bounds multiply to at most $\mathcal E Y^4 z_m z_n x_m x_n$. Write $J=[x_m,x_n]$.

A nonzero third minor of $A$ and a nonzero entry of $\gamma+I$ together have only $O(H/G)$ band prime divisors by polynomial height. All choices of exceptional sets at this fixed return cost $\mathcal E$. The [trace and determinant divisibilities](https://github.com/isogeny-labs/crypto/blob/c44860c2c7a7e98209fa4a08d048b37c5f39e3f5/research/quartic_shortlist_20261212/RETURNS.md) give $J\ll e^{T/v}$ by nonzero trace difference at rank three and nonzero determinant at rank four. Before dropping the range use
$$
 x_m x_n=J(x_m,x_n)\le Jh^2\le4JU^2.
$$
If $\operatorname{rad}J<Y^a$ then $J<Y^{2a}$ since each exponent is at most two. Otherwise retain the increasing prefix of distinct primes of $J$ first reaching $Y^a$. Its product $Q$ belongs to $\mathcal Q$. The matrix has modular rank at most one for $A$ at every prime of $Q$.

Here is the precise order of the majorization.

1. At fixed $U$ use the preceding bound for $x_mx_n$. In the small case replace $J$ by $Y^{2a}$, in the large case by $O(e^{T/v})$. In the large case partition by the chosen prefix $Q$. Keep its matrix condition and membership in $\mathcal Q$.
2. For each fixed admissible pair of exceptional divisors $e=z_m,f=z_n$ discard the gcd restriction and any remaining exact-choice constraints except $e\mid m,f\mid n$. By independence the weighted probability is at most $\mathcal E Y^{2u}/(ef)$. This cancels $ef$ even when $e,f$ overlap. Sum the $\mathcal E$ choices at the fixed matrix. No independence conditional on $h$ or the selected prefix is used.
3. Enlarge to all $Q\in\mathcal Q$ with the surviving rank condition. This sum is now over distinct integer levels, independent of product orderings. Exchange it with the nonnegative integrated count. The previous polynomial-height restriction was used only on the original truncated charts.

The small case costs at most $\mathcal E Y^{4+2u+2a}U^{2+\lambda/C}e^{2T}$ by index one. For a large-case level at least $\prod_{q\mid Q}(q^3-1)\gg Q^3$ primitive vectors modulo $Q$ are fixed. The full group acts transitively by CRT, with stabilizer index $\prod_{q\mid Q}(q^4-1)$. Sum the subgroup estimate over those vector stabilizers and divide by the lower bound for fixed vectors. This allows **every** stabilizer its nonconstant term. Hence the large case costs at most
$$
 \mathcal E Y^{4+2u}U^{2+\lambda/C}e^{T/v}
 \sum_{Q\in\mathcal Q}(Q^{-3}e^{2T}+Qe^{rT}).
$$

## Exact balance

The remaining $U$ powers are at most $2+\lambda/C-\lambda\min(2,r+1/v)<0$. After inserting the sparse sums the three powers of $Y$ are
$$
 4+2u+2a+2v,\qquad
 5+2u+2v-(2+u)a,\qquad
 5+2u+rv+(2-u)a .
$$
The second decreases in $a$ and the third increases. They meet at $a=(2-r)v/4=.20388594\ldots$, with the first strictly below ten even using $2a\le.42$. The last two are at most ten exactly when
$$
 g\ge g_*=\frac{2-a}{5-2v+2a}.
$$
The denominator is positive. Equality is admissible because the allowed $\mathcal E$ includes log powers, the rounding and the whole overshoot. Below this crossover no prefix choice fits both of **these** majorants.

For a separate route at $14\le g\le15$, keep $r=1.7$ and take its own balancing $a=.075v$. At 14 the dense count loses the budget by about $.006378$ while sparse counting leaves about $.007707$. This older exponent with the sparse sum still exceeds the budget at 13. See [the exact comparisons](metric.txt). ∎
