# Prime counting on a curved region

We prove (1) and (2) of the [main statement](README.md), with $P=R^{1/3}$ and $D=\log R$. All geometric constants below are fixed. [pcc:unverified]

## 1. Exact order map

For even $a>0$, put $U=p^2+1$, $B=p^3+1$, $Q=4(p+1)$ and
$$
 x=(p+1)b+c,\quad y=(p+1)b-c,\qquad
 r=B+aU+x,\quad t=B-aU+y.
$$
The absolute determinant from $(b,c)$ to $(x,y)$ is $2(p+1)$. Both offsets $B\pm aU$ are even. For odd prime orders the exact rule for the required lattice is
$$
 x+y\equiv0\bmod Q,\qquad b=\frac{x+y}{2(p+1)},\qquad c=\frac{x-y}2 .
$$
Indeed $x,y$ are odd, and $4\mid x+y$ forces $c$ odd. Conversely every even $b$ and odd $c$ gives this congruence. Candidate prime orders near $p^3$ exceed $Q$ for large $p$. The matching residue for $r\equiv u\bmod Q$ is $t\equiv2B-u\bmod Q$, a permutation of the units since $p+1\mid B$. A rectangle in the two orders therefore has an exact prime-pair count given by a dot product of two lists of single-prime counts.

As an independent normalization check, the lattice for fixed $a$ has index $2\cdot2\cdot2(p+1)=8(p+1)$ in the order plane. Exactly $Q/2$ of the $Q^2$ residue pairs satisfy the congruence and oddness, giving the same reciprocal index. Exactly $\varphi(Q)$ pairs match among the $\varphi(Q)^2$ unit pairs. The resulting mean divisor is $\varphi(Q)$, which equals $4\varphi(p+1)$, including the full power of two.

## 2. Inner and outer meshes

Choose $m=\lceil D^k\rceil$ with $k>0$ fixed, and $w=\lfloor p^{3/2}/m\rfloor$. Tile normalized coefficient space with $A_0>0$ by taking each slab
$$
 (a-2)/\sqrt p<A_0\le a/\sqrt p
$$
for an even positive $a$. Independently tile the real $(x,y)$ plane by squares $[iw,(i+1)w)\times[jw,(j+1)w)$ for $i,j\in\mathbf Z$. Pull them back by the linear map in §1 with $b=pB_0$ and $c=p^{3/2} C_0$. Throughout a slab use its representative $a$ to translate the prime intervals. There is only one even coefficient in the slab.

A resulting prism has normalized volume
$$
 \frac{2}{\sqrt p}\cdot \frac{w^2}{2(p+1)p^{5/2}}
 =\frac{w^2}{(p+1)p^3}
$$
and diameter $O(p^{-1/2}+1/m)=O(1/m)$. Use prisms contained in $\mathcal W$ for the inner count, and all meeting it for the outer count. A prism in their difference lies in the $O(1/m)$ boundary neighborhood by convexity of the prism. Thus for either collection $\mathcal C_p$ the [boundary estimate](README.md#the-coefficient-volume) gives
$$
 \sum_{\mathcal C_p} w^2=(p+1)p^3(V+O(1/m)),\qquad
 |\mathcal C_p|\ll Pm^2. \tag{3}
$$
A half-open square contains exactly $w$ integer positions per side. Every qualifying triple before the $p\nmid c$ restriction occurs in one outer square at its own $a$. Every matched prime pair in an inner square yields a qualifying triple before that restriction. Distinct squares at one $a$ are disjoint. Different $a$ count separate polynomials even if an order is reused. The mesh handles coefficients arbitrarily close to a repeated root or a real endpoint without assigning a root-separation margin.

## 3. The single-prime input and repeated projections

Use the [short-piece estimate from #7849](https://github.com/isogeny-labs/crypto/blob/71e637d1ef644361391c07677342d926e98af4c8/research/quartic_strip_20261211/AUDIT.md), which derives the following consequence of [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, v2, Theorem 1.1(ii)](https://arxiv.org/abs/2411.05770v2). For a scale $X\asymp R$, intervals $I\subset[1.1X,1.9X]$ of length $O(X^{1/2})$ at distance $O(P^{5/2})$ from $p^3$, with $O(1)$ starts per length $X^{1/2}$ at each $p$, have
$$
 \sum_{p,I}\sum_{u\bmod Q}^{*}
 \left|\sum_{\substack{n\in I\ {\rm prime}\\ n\equiv u\bmod Q}}\log n
      -\frac{|I|}{\varphi(Q)}\right|^2\ll_N P^4D^{-N}
$$
for every fixed $N>0$. The star means reduced residues. The outside theorem supplies the maximal Fourier estimate on almost all windows. The cited derivation supplies the moving-modulus step and the change to prime weights. Here the modulus is exactly $4(p+1)$ and the field parameters are distinct integers.

We verify the hypotheses for both projections **with repetitions**.

* Outer prisms stay in a bounded normalized region. Consequently $a=O(\sqrt P)$, $|x|,|y|=O(P^2)$, $|x-y|=O(P^{3/2})$, and both intervals have the required lengths and distances. Split at $p^3=1.5R$, using $X=0.85R$ below and $X=1.2R$ above. The respective interior ranges are $[0.935R,1.615R]$ and $[1.32R,2.28R]$. They contain all translated intervals for large $R$, even when $p^3$ is at a block endpoint.
* Fix $p$. In a segment of length $O(P^{3/2})$, first-order starts have $B+aU$ within $O(P^2)$ of the segment. Only $O(1)$ distinct $a$ qualify since the shifts are spaced by $2U$. For each such $a$ there are $O(m)$ distinct $x$ starts in the segment. For one $x$ start there are only $O(m)$ possible $y$ starts by the bound on $|x-y|$. The same argument holds with $-aU$ on the other side. Thus either projection has $O(m^2)$ starts per such segment, counting identical intervals separately.
* Sort starts for each $p$ and assign them greedily to lists, avoiding lists with a start within $X^{1/2}$. The preceding count ensures $O(m^2)$ lists suffice. Combine lists with the same index across fields and apply the estimate to each. Do this separately for each projection and enclosure. No correspondence between the two list colorings is needed.

## 4. Summing the errors

Index by field, square with its slab, and reduced residue. Let $f,g$ denote the two log-prime sums in the matched classes, and $\lambda=w/\varphi(Q)$. For one enclosure put
$$
 E_0=\sum((f-\lambda)^2+(g-\lambda)^2)\ll_N m^2P^4D^{-N},
 \qquad W=\sum\lambda^2=\sum_p\sum_{\mathcal C_p}\frac{w^2}{\varphi(Q)}
 \ll P^4 D .
$$
The first bound uses §3. The second follows from (3) and $Q/\varphi(Q)\ll D$ by Mertens. Expanding, then using Cauchy and $2|ab|\le a^2+b^2$, gives
$$
 \sum|fg-\lambda^2|\le\sqrt{2WE_0}+E_0/2.
$$
This controls the sum of absolute field errors. Choose $k>A+3$ and $N>2(A+k)+6$ for a target $O_A(P^4D^{-A})$. Even when the two lists of primes have correlations this deterministic estimate applies.

Each square has $O(w(1+w/Q))$ congruent integer pairs and $w/Q\to\infty$, so each enclosure has $O(P^3)$ such pairs per field by (3). On it $\log r,\log t=3\log p+O(P^{-1/2})$. Dividing by $(3\log p)^2$ to remove weights costs $O(P^{5/2})$ per field. Both unweighted main terms at $p$ are therefore given by
$$
 \frac{(p+1)p^3}{9\log^2p\,\varphi(Q)}(V+O(1/m))
 =M_p+O(P^3/m).
$$
Finally $p\mid c$ affects $O(\sqrt P)$ possible $a$, $O(P)$ possible $b$ and $O(\sqrt P)$ possible multiples of $p$ per coefficient pair. Its total cost per field is $O(P^2)$. Squeezing between the two enclosures and summing all the errors proves (1).

## 5. Field average and order endpoints

For completeness, expand $L_p=\sum_{d\mid p+1}\mu^2(d)/\varphi(d)$ and cut at $Z=D^{A+6}$. Even summed over integers in the field interval, the tail costs
$$
 \ll\sum_{Z<d\le 2P+1}\frac{P/d+1}{\varphi(d)}
 \ll P\log(2Z)/Z+D^2 .
$$
Multiply this by $O(P^3/D^2)$. Below $Z$ use Siegel–Walfisz for primes $p\equiv-1\bmod d$ with error $O_A(P D^{-A-8})$ uniformly at endpoints throughout $[P,2P]$. Its hypotheses hold since $d\le(\log P)^{A+8}$ eventually and the residue is a unit. Partial summation against $s^3/\log^2s$ costs $O(P^3/D^2)$ times the counting error. The outer weights sum to $O(\log^2(2Z))$. The main term picks up a second $1/\varphi(d)$ and the missing tail of $\mathfrak S$ is $O(\log^2(2Z)/Z)$ by Mertens. This proves (2) using (1) and $(\log(Pt))^{-3}=27D^{-3}(1+O(D^{-1}))$ for $1\le t\le2^{1/3}$.

For the full order cut every contributing field has $p\asymp P$ by $(\sqrt p-1)^6\le r,t\le(\sqrt p+1)^6$. For $R\le p^3<2R$ both orders are inside except possibly within $O(P^{5/2})$ of a block edge in the cube variable. There are $O(\sqrt P)$ such fields even counting all integers. Losses cost at most $O(P^{7/2})$. For $p^3$ outside the range, the midpoint $(r+t)/2=p^3+1+(p+1)b$ must itself be inside, so the cube is within $O(P^2)$ of an edge. There are only $O(1)$ such fields, with gains $O(P^3)$. Both errors fit every fixed inverse logarithm saving in (2). This proves the dyadic assertion without extending the marginal estimate to sparse edge fields.
