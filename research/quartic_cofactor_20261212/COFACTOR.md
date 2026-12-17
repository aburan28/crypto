# A primitive vector controls the exceptional products

Work on the original weight-seven charts of [#8012](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/PREFIX.md). Use [the stated notation](README.md), $G=gL$, $l=\log Y\asymp H$ and $\mathcal E=\exp(O(H/G))$ for admissible losses. Let
$$
 C=1+\sqrt{(13+5\sqrt{17})/8},\quad v=Cz,\quad r=463/274,\quad \lambda=3/2.
$$
For independent members $m,n$ and $U\le h=(m,n)<2U$ dyadic take the common radius
$$
 T=v l-\lambda\log U+(C\sigma_*/2)\log l
$$
with [the earlier shift constant](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/DOMAIN.md). Since $v>\lambda$, $T\asymp l$. After extracting the usual angular factor $D_0 N^3Y^{-z}l^{-\sigma_*/2}$ we have a budget $\mathcal E Y^{10}$ including $U^{\lambda/C}$. We address nonunipotent rational ranks three and four of $A=\gamma-I$ on the moving four-space, excluding minus identity. [pcc:unverified]

## Divisibility and scaling

Let $\Omega$ be the standard integral symplectic matrix, orthogonal in the chosen Euclidean frame. The [two-lift containment](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/PRODUCTS.md) and [homogeneous faces](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/DOMAIN.md) at the chart point $bK$ give
$$
 \|b^{-1}\gamma b\|\le E=e^{T/v},\qquad
 \|\wedge^2(b^{-1}\gamma b)\|\le J_2=e^{100T/151}.
$$
The third exterior norm equals the first by symplectic reciprocity. All norms of minors of fixed order below allow absolute constants.

For each member $m$ let $z_m$ be the product of its primes with modular rank at most two for $A$ or with $\gamma$ scalar minus. Let $r_m$ mark rank at most one, $a_m$ rank zero, $x_m=r_ma_m$. Use the same definitions on $n$. Put $J=[x_m,x_n]$ for the least common multiple. The [label estimates](https://github.com/isogeny-labs/crypto/blob/a69e4a48e8f29b1fe32931eb8ff1cd2342fc2fd7/research/quartic_layers_20261212/COUNT.md) give
$$
 \mathcal E Y^4 z_m z_n x_m x_n,\qquad x_m x_n\le Jh^2\le4JU^2 .
$$
At rank four, $J^2\mid\det A$ by the local rank divisibilities. A rank at most one gives at least three factors of the prime and rank zero at least four. The exterior expansion of the determinant thus gives $J\ll\sqrt{J_2}$. At rank three the trace difference $\operatorname{tr}\gamma-4$ is nonzero by reciprocity and exclusion of unipotents. It is divisible by $J$ since modular rank one implies all eigenvalues are one, and at rank zero expansion of $\det(I+A)=1$ supplies the second prime factor. Thus $J\ll E$.

Now let the rational rank be three and take $w$ a primitive integral generator of $\ker A$. The row $w^\top\Omega$ is a primitive left null vector by symplecticity. The columns and rows of the nonzero adjugate lie in the corresponding kernels, whence
$$
 \operatorname{adj} A=c w w^\top\Omega,\qquad
 |c|=\gcd\{\text{all third minors of } A\}.
$$
Indeed the primitive factors each have content one. Their outer product also has content one by Bézout, so the proportionality constant is a nonzero integer. Scalar minus is impossible at every selected prime since $w$ stays nonzero and the primes are odd. A prime at which $A$ has rank $i\le2$ divides every third minor to order at least $3-i$, by row and column operations over the local integers. Accordingly
$$
 [z_m,z_n]\,J\mid c,\qquad z_m z_n J\le |c|h .
$$
The exponents at ranks two, one and zero are respectively one, two and three. Local rank is a property of the single matrix on both sides, so taking the two least common multiples respects these exponents. The shared factor in $z_m z_n$ is essential.

The adjugate commutes with conjugation. Using $b^\top\Omega b=\Omega$ and the rank-one operator norm gives
$$
 |c|\|b^{-1}w\|^2=\|\operatorname{adj}(b^{-1}Ab)\|\ll 1+E+J_2\ll J_2.
$$
The first inequality follows by expanding third minors of $b^{-1}\gamma b-I$. It retains the second exterior norm. Ordinary entry bounds cubed would be too weak.

## Separating the short-vector region

Call a center thin if $b^{-1}\mathbf Z^4$ has a nonzero vector of length below $Y^{-1/5}$. On each [original Siegel chart](https://github.com/isogeny-labs/crypto/blob/12518584035422c982cd13371a59e8ba2e3a9382/research/quartic_siegel_20261212/RETURNS.md) write $b=\gamma_0 n_0 a k_0$ with fixed integral translate, bounded unipotent coordinate and diagonal logs $s,t,-s,-t$ in the appropriate order. The simple logs $s-t,2t$ are bounded below. Thus $\|b\|\ll e^s$. The existence of such a vector forces $s\ge l/5-O(1)$. The chart volume on this subregion is bounded by
$$
 O\left(\int_{s\ge l/5-O(1)}e^{-4s}\,ds\int_{t\ge-O(1)}e^{-2t}\,dt\right)=O(Y^{-4/5}).
$$
The number of translated charts is fixed. This subregion depends only on the center.

In [the periodization proof](https://github.com/isogeny-labs/crypto/blob/df203d4f4d6e0b00dc7105d3201dcd1ca2880f8c/research/quartic_mixing_20261212/COVERS.md) with [the improved angular integral](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/PREFIX.md), the constant projection of a mass-one bump is proportional to $1/D$ in squared norm for index $D$, independently of the center. Its integral on thin centers therefore has this volume gain. For the orthogonal term use the entire chart bound for the bump norm, since its local bound $O(e^{4s+2t})$ cancels the chart density. Thus we have, up to $\mathcal E$,
$$
 I_D\ll e^{2T}/D+e^{rT},\qquad
 I_D^{\rm thin}\ll Y^{-4/5}e^{2T}/D+e^{rT}.
$$
There is no displaced-center cutoff or volume saving asserted on the second term.

## Prescribing exceptional products

For any possible squarefree divisor $e$ of a member, the [slot bound](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/SLOTS.md) gives
$$
 \Pr(e\mid m)\le(C_1 H)^{\omega(e)}/e\le\mathcal E e^{-1+u}.
$$
Indeed $q^u\ge \exp(-7u)H$ for every selected prime $q\ge\exp(-7)P$. There are $O(H/G)$ factors. This retains the size of the actual divisor.

Fix a center, return and dyadic range. After using the bound for $x_m x_n$, prescribe $z_m,z_n$ and all exceptional sets. They are supported on the primes of a nonzero third minor and a nonzero entry of $\gamma+I$ on the polynomial-height charts, giving $\mathcal E$ choices. Retain any required level condition below. Apply the inequalities using $h<2U$ **before** dropping the gcd and exact-choice restrictions for the probability bound. The two independent prescribed-divisor probabilities cancel $z_m z_n$ up to $\mathcal E(z_m z_n)^u$. In particular the joint factor that remains, apart from $Y^4 U^{2+\lambda/C}$ and allowed losses, obeys
$$
 J(z_m z_n)^u\ll
 \begin{cases}
 E^{1-u}(J_2Y^{2/5} U)^u &\text{rank three outside thin centers},\\
 Y^{2u}\sqrt{J_2} &\text{rank four everywhere},\\
 Y^{1+2u}\mathcal E &\text{rank three on thin centers}.
 \end{cases}
$$
The first line uses $|c|\ll J_2Y^{2/5}$ and the common factor $h$. This bound works on every gcd range without a separate threshold on $J$.

## Summing levels

For rank three outside the thin region and rank four take $a=.204$. For rank three on thin centers take $a=.17$. If $\operatorname{rad}J<Y^a$ then $J\le Y^{2a}\le Y^{.42}$ and the index-one estimate with $(z_m z_n)^u\le Y^{2u}$ costs power $4.42+2v+2u<10$.

Otherwise retain the prefix of distinct primes first reaching $Y^a$ in increasing order. Its product $Q$ lies in $[Y^a,PY^a]$. The retained matrix condition is rank at most one at every such prime. Only after the prescriptions at the fixed matrix enlarge to all attainable levels and exchange the positive sum with integration. By [the sparse prefix estimate](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/PREFIX.md) their number is at most $\mathcal E Y^{(1-u)a}$, since they are unordered products of distinct primes in the slot band. The primitive vector stabilizers have index $\prod_{q\mid Q}(q^4-1)$ and at least $\prod_{q\mid Q}(q^3-1)\gg Q^3$ vectors are fixed. Summing over stabilizers and dividing by the fixed count gives $Q^{-3}e^{2T}+Qe^{rT}$ up to $\mathcal E$, with the first term additionally multiplied by $Y^{-.8}$ on the thin rank-three part. The overshoot by $P$ is absorbed in $\mathcal E$.

Put $d_2=100v/151$. The resulting two powers in each row are
$$
 F+2v-(2+u)a-\theta,\qquad F+rv+(2-u)a .
$$

| Region | $F$ | $a$ | $\theta$ |
|---|---|---|---|
| Rank three outside thin centers | $5-u+u(d_2+.4)$ | .204 | 0 |
| Rank four | $4+d_2/2+2u$ | .204 | 0 |
| Rank three on thin centers | $5+2u$ | .17 | .8 |

In the first row the remaining $U$ exponent is at most $2+u+\lambda/C-\lambda(r+(1-u)/v)<0$ by retaining the $E$ decay. In all other rows $2+\lambda/C-\lambda r<0$ suffices. The [exact checks](ledger.txt) give a margin of at least $.03468$ below ten in these six terms for $1/12\le u\le1/10$. The old $\lambda=5/4$ does not give the latter range inequality when bounding $J$ by $\mathcal E Y$ on thin centers. ∎
