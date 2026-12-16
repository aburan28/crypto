# Uniform count and audit of the higher weights

Use [the original test](README.md), $1/10\le u\le10/87$, $G=gL$, $P=H^g$, $Y=p^y$ for $1/70000\le y\le1$ and $\mathcal E=\exp(O(H/G))$. We give the changes to [#8014](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/COUNT.md), retaining its geometric and harmonic inputs. [pcc:unverified]

## Sampling and weights

Take the [ordered slots](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/SLOTS.md) with $\lceil\log Y/(G-3)\rceil$ factors in $[e^{-7}P,P]$. The conditional bound $O(G/q)$ for each fresh prime is uniform here. Indeed the rounding shift is $O(G^2/\log Y)=o(1)$, and excluding $O(H/G)$ used primes is negligible in the fixed-ratio intervals since $P\ge H^{8.7}$. Summing over injections gives
$$
 \Pr(e\mid m)\le (C_1 H)^{\omega(e)}/e\le\mathcal E e^{-1+u}
$$
for squarefree products in the band, using $q^u\gg H$. In particular $\sum_m\nu_m^2\ll\mathcal E Y^{-1+u}$ for the member probabilities. For independent $m,n$ write $h=(m,n)$. The product bound $\prod_{q\mid m}(1+C_1H q^{v_0-1})$ on the conditional $v_0$ moment is $\ll\mathcal E Y^u$ at one and $1+o(1)$ through $1/2$ since $H^2 P^{-1/2}=o(1)$. For $O(H/G)$ bad primes the count $j_0$ selected has $\mathbf E(7^{j_0}-1)=o(1)$ by $H^2/P=o(1)$.

Use the [same square](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/COUNT.md) with multiplicative stable-line counts $X$ and $s_q=1-X_q$,
$$
 \sum_I X_I^2\left(\sum_{I\mid m}\nu_m s_{m/I}\right)^2.
$$
On a miss any selected prime with a stable line divides the nonzero sextic discriminant. Thus the expansion of one using $X_q+s_q$ and Cauchy give domination up to $\mathcal E$ since at most $O(H/G)$ primes are exceptional. This covers all separable curve misses. The [trace comparison](https://github.com/isogeny-labs/crypto/blob/c72a5ea7423585fec2fa1742c72a4dddde737fca/research/quartic_cyclic_20261212/TRACE.md) applies on each ordering twist since $P<p^{1/22}$ eventually. Take the exact top term before absolute bounds. Independent multiplier cosets, centered singletons and the first two line moments one and three give $5^{\lceil\log Y/(G-3)\rceil}\sum\nu_m^2$ for the constant angular type. Other angular types have zero top term by the dense kernel. All fixed per-prime costs, deletion sums and log powers fit $\mathcal E$.

Write $D$ for angular dimension and $N$ for one plus partition size. Through $N\le Y$ the three absolute dimension bounds, up to $\mathcal E$, are
$$
 DN^3Y^{5.590+u}\ (8),\qquad DN^3Y^{10-z}\ (7),\qquad DY^{10}\ (\le6).
$$
Without the restriction use $DY^{6+u}$ at eight and $DY^{10}$ below. The [cellular and boundary arguments](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md) are unchanged. Restoring deletions gives the boundary ratios $(mn)^4h$ and $(mn)^{5/2}h^{3/2}$ at seven and eight, averaging at most $\mathcal E Y^{8+u}$ and $\mathcal E Y^{5.5+u}$. Both fit the new powers. Periods still divide four times the radical of the full pair. The full projected label bound $(mn)^3 h$ gives the unrestricted eight.

### Weight eight

Set $C=1+\sqrt{(13+5\sqrt{17})/8}$, $v=Cz$, $T=.410 C\log Y$. This changes the evaluation gain to $Y^{-.410}$. Global signs use $(mn)^3 h$ before evaluation. Check the other [signed returns](https://github.com/isogeny-labs/crypto/blob/cd65937373ca854e17b34294647069f8dbbf64ff/research/quartic_slots_20261212/RANKS.md) at this radius.

* For signed noncentral unipotents retain the common signed scalar level $j$ inside $h$. Prescribe $h a,h b'$ on the two members for the scalar parts $a,b'$ of the disjoint residuals. Independent frequencies cost at most $\mathcal E Y^{2u}/(h^2ab')$. The label factor after removing $Y^4$ is $h ab'j^2$. A nonzero signed entry controls the scalar choices. Summing $j^2/h$ over multiples of $j$ costs $O(j\log Y)$ against the inverse powers $j^{-2},j^{-3},j^{-4}$ in the integrated bounds.
* Otherwise the two nonzero signed second minors control the two exceptional products, each paid once. After $h\le Y$ the remaining cost is bounded by $\mathcal E Y^{3+2u}j^2$ at scalar union level $j\ll e^{T/v}$. Same-pattern differences are principal. Retain that condition and use the [original-center packing](https://github.com/isogeny-labs/crypto/blob/8454e154b4802ee05c5fe3d9c1e4549f131ee6a0/research/quartic_axis_20261212/PACKING.md) at $2.5\log j$, giving $\mathcal E Y^{3+2u}e^{2T}\sum_{j\ll e^{T/v}}j^{-1/2}$, including the sign patterns.

Thus the two exponents before evaluation are at most
$$
 4+(2+1/\sqrt2)(.410)C/2.1+2u,\qquad
 3+2.2(.410)C+2u,
$$
both below six by more than $.019$. The old coefficient $.400$ would fail the new near-shell comparison at $u=10/87$.

### Weight seven

Use [the cofactor calculation](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/COFACTOR.md) with $U\le h<2U$, $\lambda=3/2$, radius $v\log Y-\lambda\log U$ plus the same logarithmic shift. The paid range weight is $U^{\lambda/C}$. Identity fits by $\lambda/C<1/2$, minus identity by $6+\lambda/C<10$, transvections by $\lambda(2/v-1/C)>1/2$ and the same line integral. The moving plane and two unipotent bounds keep the level sums with powers $-2,-1,-2$. Their powers including the divisor cost are
$$
 9.5+2u,\quad 6+(2+1/\sqrt2)v/2.1+2u,\quad 6+(\sqrt5+.1)v/2.1+2u.
$$
All are below ten and the return rates exceed $1/C$.

For nonunipotent ranks three and four put $E=e^{T/v}$, $J_2=e^{100T/151}$ at this weight's radius. Use $J$ for the least common multiple of the rank-at-most-one products with rank zero counted twice, and $z_m,z_n$ for the rank-at-most-two or scalar-minus products. At rank four $J^2\mid\det(\gamma_0-I)$ for the return matrix $\gamma_0$ and $J\ll\sqrt{J_2}$. At rank three $J\ll E$ by the trace difference. With a primitive fixed vector $w_0$, the adjugate is $c w_0 w_0^\top\Omega$ for the symplectic form $\Omega$, with content $|c|$ by primitivity. Scalar minus is impossible at odd primes. The local third minors have valuations at least $3-i$ at rank $i\le2$, giving $[z_m,z_n]J\mid c$ and $z_m z_n J\le |c|h$. Conjugating the adjugate at the original center $bK$ gives $|c|\|b^{-1}w_0\|^2\ll J_2$ by expansion through exterior degree three and reciprocity.

Use $h<2U$ before enlarging the exceptional prescriptions at a fixed matrix. Their two probabilities cancel $z_m z_n$ up to $\mathcal E(z_m z_n)^u$. Outside the region with a nonzero vector shorter than $Y^{-1/5}$ we get $J(z_m z_n)^u\ll E^{1-u}(J_2Y^{2/5}U)^u$. On the thin region use $\mathcal E Y^{1+2u}$. The chart integral there gains $Y^{-.8}$ only on the constant projection since the larger diagonal log is at least $(\log Y)/5-O(1)$ and the density is $e^{-4s-2t}$ with $t$ bounded below. The full bump norm still pays for the orthogonal term.

Keep the [sparse prefix](https://github.com/isogeny-labs/crypto/blob/543cf53693c4abd5a9c63a0dcc697300a3e9ee44/research/quartic_prefix_20261212/PREFIX.md) reaching $Y^a$ before exchanging the sum with integration. The overshoot is at most $P$, absorbed by $\mathcal E$. The unordered prefix count is $\ll\mathcal E Y^{(1-u)a}$, and the primitive-vector stabilizer sum divided by at least a constant times the cube of the level in fixed vectors gives level powers $-3,1$. For smaller radicals use $J\le Y^{2a}\le Y^{.42}$ and $4.42+2v+2u<10$. For the prefix range write $d_2=100v/151$ and $r=463/274$. The powers to compare with ten are
$$
 F+2v-(2+u)a-\epsilon,\qquad F+rv+(2-u)a,
$$
with $(F,a,\epsilon)$ equal to
$$
 (5-u+u(d_2+.4),.204,0),\quad (4+d_2/2+2u,.204,0),\quad
 (5+2u,.17,.8)
$$
for rank three outside, rank four everywhere and rank three inside respectively. The remaining range exponents are bounded by $2+u+\lambda/C-\lambda(r+(1-u)/v)$ in the first case and $2+\lambda/C-\lambda r$ otherwise, both negative. All six margins exceed $.00733$.

## From the trace to the counts

As in [the effective division](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/COUNT.md), discard $O(p^{3/2}+p^{1/10})$ exceptional polynomials for the sign-orbit bound. Otherwise $V\gg p^3W/L^3$. A failure without a hit supplies at least $V/2$ distinct hyperelliptic sources, disjoint across representatives. On a halving shell with upper mass $p^{-t}$ divide the curve bound by $\gg p^{3-t}/L^3$. Clip at the stated cuts. Include all $W>1$ at the top.

For $0\le t\le.0182$ put $y=\beta-4t/3$. Use the [sharp majorant](https://github.com/isogeny-labs/crypto/blob/3c88c0301311117b0377e8a6aa12b8217edcdb55/research/quartic_extreme_20261212/ANGLES.md) with mean $O(p^{-7t/3})$, dimension exponent $49t/9$ and dimension times $N^3$ exponent $22t/3$ by the separate core and strip bounds. Here $N\ll p^{7t/9}<Y$ eventually. Use the constant one at zero. In order of mean, eight, seven and lower, the savings after division are
$$
 B+4ut/3,\quad 1-(5.590+u)y-25t/3,\quad
 B+(4(10-z)/3-25/3)t,\quad 2-10y-58t/9 .
$$
Indeed $B=(1-u)\beta=3/2-(10-z)\beta$. At zero the same calculation before division gives the full separable curve bound, with no restriction on ordinary type, simplicity or stable lines.

For $.0182\le t\le.04$ put $y=1/7-10t/9$. Use unrestricted eight and relax seven to $DN^6Y^{19/2}$ with $N<Y$ eventually. The dimension times $N^6$ exponent is $28t/3$. The mean and eight coincide, giving the three savings
$$
 1/7+2t/9-uy,\qquad 3/2-19y/2-31t/3,\qquad 2-10y-58t/9.
$$
Through $\alpha$ from $.04$ use $r_0=\min(t,.16665)$, $y=(1-6r_0)/7$ and the [strip bound](https://github.com/isogeny-labs/crypto/blob/89df5f36dde68c901e4eec0f2d4a162281f2a31e/research/quartic_strips_20261212/ANGLES.md) with exponents $(2r_0,4r_0)$.

In general for unrestricted weights and angular exponents $(\eta,\xi)$ use $y=(1-\eta-\xi)/7$ separately for each majorant. The three curve costs are
$$
 \mathcal E\left(p^{5-\eta-(1-u)y}+p^{4+\xi+(6+u)y}+p^{7/2+\xi+10y}\right).
$$
For division at depth $d$ the two distinct savings are $\eta+(1-u)y-d$ and $3/2-\xi-10y-d$. Here $d=t$ on the capped strip schedule. Below mass $p^{-\alpha}$ take the five rows of [ANGLES.md](ANGLES.md) at their stated division depths. Every $y$ is at least $1/70000$. The remaining sets are exactly covered by the three direct bounds in [MESH.md](MESH.md).

## Hits and interval checks

For a listed hit use [the incidence argument](https://github.com/isogeny-labs/crypto/blob/03d4aa1ae924fa171fd3a5738bb71dffeb03d295/research/quartic_cofactor_20261212/COUNT.md) after taking the actual least hitting prime and least qualifying root. At least $V/2$ hyperelliptic vertices have hyperelliptic image in a failure. Every listed prime is eventually below $p^{1/1000}$. With $e=.862$, $f=.84$ the powers to compare to $2-B$ remain
$$
 1+\alpha+.007,\quad 3-4e/3,\quad 5/2-277f/250,\quad 2-f/2,\quad 3/2,
$$
$$
 1+f+.007,\quad 3-29f/20+(21/40)(3/50),\quad
 1+e+.007-.02,\quad 1/2+e+.013,\quad e+.025 .
$$
This uses the weaker rounding bounds at $f$ also below mass $p^{-e}$ and the original localized incidence count with $\lfloor p^{1/50}\rfloor$ moves in the intermediate clusters.

Write $h_0=11-z$ and $b_0=(3/2)/h_0$. By the [root enclosure](https://github.com/isogeny-labs/crypto/blob/6968d7fb8383aef2556cd94d3de712014b86c716/research/quartic_sublevels_20261212/endpoint.txt),
$$
 B=b_0-\frac{b_0(1-1/h_0)u}{1-u/h_0}\le.147958-.1344u,
 \qquad \beta=b_0+\frac{b_0u}{h_0-u}\le.147958+.01478u .
$$
Use the lower endpoint for the first slope magnitude and the upper for the second. In the near eight term use the maximum upper bound for $\beta$ in $u\beta$ and the affine one elsewhere. The strict shell comparisons are then affine in each variable separately, taking $t=\alpha$ on the capped part where both savings decrease. The leading equalities at zero have nonnegative slopes in $t$. For the three mesh savings the differences from the affine bound on $B$ decrease with $u$ since $\delta'\ge2/3$, $k,\theta,\gamma\le.2298$ and $.133(1+\delta)+.1344<(2/3)(1-.2298)$. The remaining comparisons are affine or bounded by their stated worst endpoints.

The [exact ledger](ledger.rs) checks the outward endpoints including $.861982568<z<.861982569$, $C<3.049864$, $1/C<.327884$ and $v<2.628930$ as inputs. The smallest strict shell or mesh margin exceeds $.00012$. Fixed log powers and dyadic sums fit $\mathcal E$. This gives both proposed exponents uniformly. ∎
