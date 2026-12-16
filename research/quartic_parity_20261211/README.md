# Two prime orders in all four parity classes

[Protocol](MODEL.md) · [Absolute simplicity](SIMPLE.md) · [Branch-point proof and witnesses](GEOMETRY.md) · [Native checks](CHECKS.md)

**Result.** Relative to [#7853](https://github.com/isogeny-labs/crypto/pull/7853) on the same block, the leading constant is **four times as large** for all ordinary absolutely simple two-prime sign orbits. The subset certified to give smooth plane quartics by the branch-point obstruction has **twice the earlier constant**. The new exclusion is $\Phi_3^3$. Two explicit hyperelliptic curves demonstrate the limitation of a test using the mod-two polynomial alone. These are counts of isogeny classes up to sign, with no conclusion about computational speed. [pcc:unverified]

## The family

At an odd prime $p$ write
$$
 F(T)=T^6+aT^5+bT^4+cT^3+pbT^2+p^2aT+p^3,\qquad
 h(z)=z^3+az^2+(b-3p)z+c-2pa .
$$
Use all integer coefficients with three simple roots of $h$ in $(-2\sqrt p,2\sqrt p)$, $p\nmid c$, and both $r=F(1)$ and $t=F(-1)$ prime. These orders are odd for large $p$, forcing $c$ odd. The finite tests use odd $c$ explicitly. The identity $F(T)=T^3h(T+p/T)$ gives six nonreal Weil roots. Conversely the relevant Weil polynomials with prime orders have no repeated or endpoint roots by [irreducibility](SIMPLE.md).

Identify $F(T)$ and $F(-T)$, i.e. $(a,b,c)$ and $(-a,b,-c)$. Use $a>0$ or $a=0,c>0$. Exactly one sign survives since $c$ is odd. This is a sign convention on polynomials, without choosing which Jacobian descends. For $i,j\in\{0,1\}$ let $N_{ij}(p)$ count the **absolutely simple** orbits with $a\equiv i$, $b\equiv j\bmod 2$. [The degree-drop argument](SIMPLE.md) proves that one must subtract exactly the cubic and seventh-cyclotomic cases. [The geometry argument](GEOMETRY.md) shows that every orbit with $j=0$ gives at least one smooth plane-quartic Jacobian class of prime order over $\mathbf F_p$.

## Theorem and common exceptional fields

Write $P=R^{1/3}$, $D=\log R$, and
$$
 V=\frac{512}{45},\qquad L_p=\frac{p+1}{\varphi(p+1)},\qquad
 M_p=\frac{Vp^3 L_p}{36\log^2p},\qquad
 \mathfrak S=\prod_{\ell\ {\rm prime}}\left(1+\frac1{(\ell-1)^2}\right).
$$
For any fixed $1\le u<v\le 2^{1/3}$, and every fixed $A>0$, we have
$$
 \sum_{uP\le p<vP}\ \sum_{i,j=0}^1 |N_{ij}(p)-M_p|\ll_A P^4 D^{-A}. \tag{1}
$$
Here and below the fields in sums are prime. For any fixed $B,E>0$, **one** set of $O_{B,E}(PD^{-E})$ exceptional fields suffices for all four relative errors to be at most $D^{-B}$ elsewhere. A failure of even one estimate costs $\gg P^3D^{-2-B}$ in (1), so choose $A>E+B+2$.

For a subset of $k$ parity labels, summing its counts on this field interval gives
$$
 \frac{k V\mathfrak S}{36}\int_{uP}^{vP}\frac{s^3}{\log^3s}\,ds+O_A(P^4D^{-A})
 =\frac{32 k}{15}(v^4-u^4)\mathfrak S\frac{R^{4/3}}{\log^3 R}
  +O\left(\frac{R^{4/3}}{\log^4 R}\right). \tag{2}
$$
The expansion uses $A\ge4$. The **full dyadic count** over all fields with $R\le r,t<2R$ satisfies the same formula at $u=1,v=2^{1/3}$. In particular the coefficient of $R^{4/3}/\log^3R$ is $(128/15)(2^{4/3}-1)\mathfrak S$ for all four and $(64/15)(2^{4/3}-1)\mathfrak S$ for the two certified labels. At $u=(5/4)^{1/3}$, $v=(7/4)^{1/3}$ the same comparison holds on the earlier interior block. Closing the right endpoint costs $O(P^3)$. The powers of log in the integral estimate are arbitrary fixed ones, with potentially ineffective constants.

These formulas are unconditional mathematical arguments using the outside results as cited. They are submitted for review and have no machine-checked proof. The fourfold statement is an asymptotic for the sign orbits, the twofold statement an asymptotic for the certified subset and hence a lower bound for distinct realized field and plane-quartic Jacobian-polynomial pairs. They say nothing about the number of equations per class.

## Proof of the parity estimates

### Volume and trace zero

Normalize by $(a/\sqrt p,b/p,c/p^{3/2})$. From ordered roots $-2<x_1<x_2<x_3<2$ the normalized coefficients are $A_0=-\sum x_i$, $B_0=3+\sum_{i<j}x_ix_j$, $C_0=2A_0-x_1x_2x_3$. Their absolute determinant is $\prod_{i<j}(x_j-x_i)$. Reflection halves the volume for $A_0>0$. Integrating first over the middle root at extreme spacing $s$ gives
$$
 V=\frac12\int_0^4(4-s)\frac{s^4}{6}\,ds=\frac{512}{45}.
$$
The independent [grid check](check.rs) recovers the determinant by unit differences. Summing it over $0\le x_1<x_2<x_3<n$ gives a polynomial of degree at most six by successive summation, with sixth difference 4. Scaling three coordinates and the degree-three determinant gives $4^6(4/6!)/2$ again. The boundary of the normalized region has an $O(\epsilon)$-volume $\epsilon$-neighborhood. Indeed it is contained in the Lipschitz images of finitely many plane faces of the compact ordered-root simplex cut by the trace plane, since the determinant is nonzero inside. Cover each face by $O(\epsilon^{-2})$ squares of side $\epsilon$.

Per field, coefficients satisfy $|a|\le6\sqrt p$, $|b|\le15p$, $|c|\le20p^{3/2}$. Trace zero contributes $O(P^{5/2})$ even before primality, so first count $a>0$. Add the canonical trace-zero representatives at this error scale. The exact finite counts include them. Removing multiples of $p$ in $c$ costs $O(P^2)$ per field. Cubic exceptions are confined to $a=b=0$ and cost $O(P^{3/2})$. The seventh-power family costs $O(1)$ by the quadratic norm calculation. All these changes sum to $O(P^{7/2})$ or less.

### Shifted congruence and disjoint cells

Put $B_0'=p^3+1$, $U=p^2+1$, $Q=4(p+1)$. For a fixed $a$,
$$
 x=(p+1)b+c,\quad y=(p+1)b-c,\quad
 r=B_0'+aU+x,\quad t=B_0'-aU+y .
$$
Both offsets are even irrespective of $i$. For odd orders the exact lattice constraint is
$$
 x+y\equiv2j(p+1)\bmod Q,\qquad t\equiv 2B_0'+2j(p+1)-r\bmod Q .
$$
Indeed this recovers $b=(x+y)/(2(p+1))$ with the prescribed parity. Since $p+1$ is even, $4\mid x+y$ and $c=(x-y)/2$ is odd. The converse is substitution. Every prime factor of $Q$ divides the residue sum because $p+1\mid p^3+1$. Each of the two shifts therefore permutes the units. The determinant from $(b,c)$ to $(x,y)$ is $2(p+1)$, giving lattice index $8(p+1)$ for the two prescribed parities. Directly, exactly $Q/2$ odd pairs modulo $Q$ meet each constraint, giving the same index. Among unit pairs precisely $\varphi(Q)$ match. Here $\varphi(Q)=4\varphi(p+1)$.

Use $m=\lceil D^k\rceil$ for a fixed large $k$ (a mesh parameter independent of the number of labels in (2)), $w=\lfloor p^{3/2}/m\rfloor$. For even $a>0$ tile the positive first axis with $(a-2,a]/\sqrt p$. For **odd** $a>0$ use $(a-1,a+1]/\sqrt p$. These two separate partitions both start at zero, have full width $2/\sqrt p$ and each slab owns exactly one admissible integer of its parity. Translate orders using that integer. Pull the half-open grid of squares of side $w$ in $(x,y)$ back to the two remaining normalized coordinates. Each prism has volume
$$
 \frac{2}{\sqrt p}\frac{w^2}{2(p+1)p^{5/2}}=\frac{w^2}{(p+1)p^3}
$$
and diameter $O(1/m)$. For either inner prisms contained in the region or outer prisms meeting it, the boundary estimate yields
$$
 \sum_{\rm prisms} w^2=(p+1)p^3(V+O(1/m)).
$$
Each side of a square holds exactly $w$ integer positions. Different slabs preserve different coefficients even when the projected orders overlap.

### Marginal prime sums

Apply the [moving-modulus estimate](https://github.com/isogeny-labs/crypto/blob/71e637d1ef644361391c07677342d926e98af4c8/research/quartic_strip_20261211/AUDIT.md), derived there from [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, Theorem 1.1(ii), v2](https://arxiv.org/abs/2411.05770v2). Its squared log-prime error summed over reduced residues and intervals is $O_N(P^4D^{-N})$ for each collection with bounded starts per window of length $X^{1/2}$ at each $p$. It uses $X\asymp R$, intervals of length $O(X^{1/2})$ in $[1.1X,1.9X]$ within $O(P^{5/2})$ of $p^3$, and modulus $4(p+1)$.

Here all intervals satisfy the length and distance conditions. Split at $p^3=1.5R$ using $X=0.85R$ below and $X=1.2R$ above. This leaves fixed margins even at the endpoints. At a fixed field any segment of length $O(P^{3/2})$ sees only $O(1)$ possible $a$ since $x,y=O(P^2)$ and adjacent shifts within a parity differ by $2U$. It sees $O(m)$ starts per such coefficient on that axis, each repeated at most $O(m)$ times since $|x-y|=O(P^{3/2})$. Thus greedily separating starts closer than or equal to $X^{1/2}$ into different lists costs $O(m^2)$ lists on each side. Combine equal list indices across fields. This is the [L11 packing argument](https://github.com/isogeny-labs/crypto/blob/a6d498f7837e1e649930b151bd6eebdc625fee60/research/quartic_weil_body_20261211/COUNT.md), with identical spacing for odd and even slabs.

For a fixed enclosure and parity, index by field, prism and matched unit. Let $f,g$ be log-prime sums in the matched classes and $\lambda=w/\varphi(Q)$. Then
$$
 E_0=\sum((f-\lambda)^2+(g-\lambda)^2)\ll_N m^2P^4D^{-N},\quad
 W=\sum\lambda^2\ll P^4D,\quad
 \sum|fg-\lambda^2|\le\sqrt{2WE_0}+E_0/2.
$$
The second bound follows from the area and $Q/\varphi(Q)\ll D$, the last by Cauchy. Each product counts all matching pairs in the rectangle exactly with weight $\log r\log t$. This bounds the sum of absolute field errors without a prime-pair independence assumption. Pick $k>A+3$ and $N>2(A+k)+6$. There are $O(P^3)$ congruent pairs per field even in the outer mesh by summing $O(w(1+w/Q))$ per square. Each log is $3\log p+O(P^{-1/2})$, so removal of the weights after division by $9\log^2p$ costs $O(P^{5/2})$ per field. Both enclosures have unweighted main term
$$
 \frac{(p+1)p^3(V+O(1/m))}{9\log^2p\,\varphi(Q)}
 =M_p+O(P^3/m).
$$
Squeeze, apply the exclusions above and sum the four estimates to prove (1).

### Averaging, order cuts and multiplicities

For clarity the averaging step uses $L_p=\sum_{d\mid p+1}\mu^2(d)/\varphi(d)$. Above $Z=D^{A+6}$ the omitted local weights summed even over integers are $O(P\log(2Z)/Z+D^2)$ by $1/\varphi(d)\ll\log(2d)/d$. Multiply this by $O(P^3/D^2)$. Below $Z$ apply Siegel–Walfisz to $p\equiv-1\bmod d$ with error $O_A(PD^{-A-8})$ uniformly for endpoints comparable to $P$, valid since $d\le(\log P)^{A+8}$ eventually. Partial summation by $s^3/\log^2s$ costs $O(P^3/D^2)$ times the counting error and the outer weights sum to $O(\log^2(2Z))$. The extra $1/\varphi(d)$ gives $\mathfrak S$ upon extension with tail $O(\log^2(2Z)/Z)$. This proves (2), using $\log(Pt)=D/3+O(1)$ for the expansion.

Both orders lie in $[(\sqrt p-1)^6,(\sqrt p+1)^6]$. At $R\le p^3<2R$, only $O(\sqrt P)$ fields within $O(P^{5/2})$ of a cube endpoint can lose pairs to the order cut. Outside, the midpoint $p^3+1+(p+1)b$ must be in the block, leaving only $O(1)$ fields. Each costs $O(P^3)$, proving the dyadic formula.

At fixed $p$, the sum of the orders fixes $b$ and the difference fixes $aU+c$. For $\sqrt p>40$ the width $40p^{3/2}$ of the $c$ range is less than $U$, so even across all parities at most one triple gives an ordered pair. At all sizes the count uses coefficients. A single order of either sign restricts $p$ to $O(\sqrt P)$ choices by Weil, then $a$ to $O(1)$, $b$ to $O(\sqrt P)$, and fixes $c$. The common $O(R^{11/12})$ exceptional set in [#7841](https://github.com/isogeny-labs/crypto/blob/081330d80600fe92021db9722835f6e230e4fcda/research/quartic_prime_blocks_20261211/README.md) therefore costs at most $O(R^{5/4})$ orbits across **both** signs and all parities. This preserves (2) with every fixed logarithmic saving and gives exceptional mass $O(R^{-1/12}\log^3R)$ under uniform orbit sampling, including on the certified subset. Use of that restricted result retains [all its model conditions](https://github.com/isogeny-labs/crypto/blob/db87ce7f48e95cb4d5586da5991858e5ac89cf70/research/quartic_two_prime_20261211/README.md#5-scope-of-the-lower-bound). No algorithmic recovery claim follows.
