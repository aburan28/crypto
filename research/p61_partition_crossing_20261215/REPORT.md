# An integer partition crossing without factorial division

15 December 2026 · [PR #8375](https://github.com/isogeny-labs/crypto/pull/8375) · [Integral check](integral.csv) · [Grid](grid.csv) · [Widths](width.csv) · [Schedule](schedule.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed result.** Two equality tests across a square can be expanded into terms that factor by rows or by columns. We give a version using integer partitions that works directly over every commutative ring with identity. Its scale factor is **one**. This permits exact counting modulo a power of two and preserves the leading width of the scaled construction. [pcc:unverified]

With the independent affine sets of [#8371](../p61_affine_slots_20261215/REPORT.md), this gives a proposed expected bit cost on the supplied prime-order family of

$$2^{O(n/(\log_2 n)^{1/4})},\qquad n=\lceil\log_2 p\rceil.$$

The exact count subroutine can use polynomial workspace. The collection and matrix stages have separate storage costs. **At 61 bits the schedule still enumerates.** No measured P-61 solve or speed comparison follows. [pcc:unverified]

![Combined message widths divided by the original block length. Lower is narrower. The counts include zero terms of the displayed factorizations.](widths.png)

[Vector chart](widths.svg) · [Integer calculation](width.cpp)

### Scope and sources

[Anthropic, Appendix B, (47)–(56)](https://github.com/anthropics/formal-math/blob/16a5ce41304fcdaea4e0be7c132e1c361dc26da5/eth/paper.pdf) supplies the partition method with scale $h!$ and the same leading width. [Kaarelson v2, §7](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) already gives the rate exponent under its engine and network assumptions. The [integral binary construction](../../docs/leads/2026-11-18/novel-decomposition-oracle/EXACT.md) uses different messages. We derive the unscaled factors directly, then charge short blocks and repeated table construction in the #8371 model. This is a paper argument and finite test, with no novelty or formal verification claim. [pcc:unverified]

## Four corners and a formal series

Use four $L$-bit inputs in reading order $x,y,u,v$ on a square. We need $[x=v][y=u]$. For a row factorization each term is a sum of products $A(x,y)B(u,v)$ over a shared message. The column version uses $C(x,u)D(y,v)$ instead. Only the complete sum over terms must reproduce the test. An overall multiplier $h!$ cannot in general be canceled in a ring of even characteristic. [pcc:unverified]

Write $P(t)$ for the number of integer partitions of $t$, with $P(0)=1$ and $P(t)=0$ for negative $t$. Take $h$ least with $P(h)\ge2^L$. Label the inputs by the first $2^L$ partitions of $h$ in increasing lexicographic order, writing each partition in nonincreasing order. Construct the identity for **all** partitions at that weight before restricting inputs. [pcc:unverified]

### A family of integral operators

Use independent formal variables $H_1,H_2,\ldots$ of weights $1,2,\ldots$, with $H_0=1$. Write $H(t)=\sum_{j\ge0}H_jt^j$ and $H_\mu=\prod_i H_{\mu_i}$. The weight-$a$ space has basis $H_\mu$ indexed by partitions of $a$. With $U=(U_i)$ define

$$K(U_i,z,t)=1+\frac{U_i t}{(z+U_i)(z-t)},\quad
T_{U,z}H(t)=H(t)\prod_i K(U_i,z,t).$$

Extend $T$ multiplicatively on the generators by taking coefficients of $t$. Put

$$F(U,z)f=\left(\prod_i\frac{H(z+U_i)}{H(z)}\right)T_{U,z}f.$$

Expand in the auxiliary variables at zero. The only series inverted have unit constant term after taking out powers of $z$. Truncate by output weight when extracting coefficients. The translation $T$ can only lower weight and the preceding multiplication can only raise it. Thus fixed matrix entries exist over the integers. [pcc:unverified]

For a vector $\alpha$ of nonnegative integers let $F_\alpha$ be the matrix of $[U^\alpha]F(U,z)$ after stripping the power of $z$ from each entry. From input weight $a$ to output weight $b$ that power is $z^{b-a-|\alpha|}$. This follows by expanding each factor, with $|\alpha|=\sum_i\alpha_i$. For example $[U^j]K(U,z,t)=(-1)^{j-1}\sum_{k\ge1}t^k z^{-j-k}$ for $j>0$. The order of the parts in $\alpha$ does not matter. [pcc:unverified]

## Why the two products agree

Use a second list $V=(V_j)$ and variable $w$. Write $d=z-w$. In $F(U,z)F(V,w)$ the outer translation acts on the inner multiplication factor. For each pair it contributes

$$\frac{K(U_i,z,w+V_j)}{K(U_i,z,w)}
=1+\frac{U_i V_j}{(d+U_i)(d-V_j)}.$$

All other factors already agree in the two orders. The multiplication factors commute, and the translations commute since each scales $H(t)$ by a scalar series. Interchanging $(U,z)$ and $(V,w)$ preserves the displayed rational function. Its two formal expansions use opposite orders of $z,w$, so one must first clear the poles. [pcc:unverified]

For partitions $x,v$ of $h$, let $x'$ be conjugate to $x$, with $x'_i$ counting its parts of size at least $i$. Consider the operator

$$d^h [U^{x'}V^v]\ F\left(\left(\frac{dU_i}{1-U_i}\right)_i,z\right)F(V,w).$$

After substitution each interaction becomes $1+U_iV_j/(d-V_j)$. A total $V$-degree of $h$ therefore has pole order at most $h$. The outside power clears every such pole. For fixed input and output states, what remains is a Laurent polynomial in $z,w$ since the two translations act on the input before either multiplication. Both orders give the same polynomial, so their coefficients agree. [pcc:unverified]

### What remains at equal arguments

Set $z=w=1$ in the cleared polynomial. Only products taking all $h$ units of $V$-degree from interactions can survive. The other factors reduce to the identity at $d=0$ and remaining $V$-degree zero. Each selected interaction contributes one $U_i$, so $|x'|=h$ forces exactly $h$ selected pairs with one $V_j$ each. Thus the result is $G_{xv}$ times the identity, where $G_{xv}$ counts binary matrices with row sums $x'$ and column sums $v$. [pcc:unverified]

The first $k$ columns contain at most $\sum_i\min(k,x'_i)=\sum_{j\le k}x_j$ ones. It follows that $v$ is lexicographically at most $x$. Equality in all prefix bounds forces each row to start with all its ones, yielding exactly one matrix for $v=x$. Hence $G$ is unit lower triangular. In ascending order subtract $G_{xj}$ times each **already corrected** row $j<x$ from row $x$. This produces the identity over every working ring. The same correction acts on the factor containing $x$ on either cut, without increasing message width. [pcc:unverified]

## Reading off the two messages

Take the matrix entry from state $H_y$ to $H_u$ in the cleared expression. Both states have weight $h$, so the powers are $z^s w^{-s}$. Define $B_v=F_v$. Before triangular correction put

$$A_{xi}=\sum_{1\le\alpha_j\le x'_j}
 \left(\prod_j\binom{x'_j-1}{\alpha_j-1}\right)
 (-1)^i\binom{h+|\alpha|}{i} F_\alpha,\quad 0\le i\le2h.$$

Indeed extracting the $U$ powers supplies $d^{|\alpha|}$ and the first binomials. Then expand $d^{h+|\alpha|}$ by the exponent $i$ of $w$. Apply the row correction above to each $A_{\cdot i}$, keeping the same notation. For a matrix $M$ let $M[b,a]$ denote the coefficient of $H_b$ in $MH_a$. [pcc:unverified]

Reading the two orders through the intermediate state $H_\sigma$, the coefficient of $z^s w^{-s}$ now has the two equal expressions

$$\sum_{i=0}^{2h}\sum_{|\sigma|=s+i}
 A_{xi}[\sigma,y] B_v[u,\sigma]
\ =\ \sum_{i=0}^{2h}\sum_{|\sigma|=2h-s-i}
 A_{xi}[u,\sigma] B_v[\sigma,y].$$

In the first order the $z$ exponent is $|\sigma|-h-|\alpha|+h+|\alpha|-i=|\sigma|-i$. In the second it is $2h-|\sigma|-i$. Either the first or the second sum is empty outside $-2h\le s\le2h$. This justifies clipping the intermediate weights to $4h$ **after** proving equality. Summing over $s$ evaluates the Laurent polynomial at $(1,1)$ and yields exactly $[x=v][y=u]$. [pcc:unverified]

### Cost of one block

Let $\Delta=\sum_{t=0}^{4h}P(t)$. All matrices above can be constructed in $\Delta^{O(1)}$ ring operations. Compute $[U^j]H(z+U)/H(z)$ by graded inversion and the translation by multiplying series on the input parts, keeping degrees through $4h$. After stripping $z$ call the multiplication and translation matrices $C_j,T_j$. Build $F_{(a,\alpha)}=\sum_{j=0}^a C_j F_\alpha T_{a-j}$ from $F_\emptyset=I$. Translations act first, so clipping the states is safe. Aggregate the sum over $\alpha$ by appending one part at a time, sorting it into a partition and adding coefficients for identical states. A direct formula for $G$ avoids enumerating binary matrices. [pcc:unverified]

Before correction $G_{xv}=A_{x0}[\emptyset,v]$. At output weight zero only constant multiplication factors survive. With $z=1$, substitution changes $K$ to $1+U_i t/(1-t)$. Equal total degrees again force the binary margins. After correction the empty output gives $[x=v]$. Likewise $B_v[u,\emptyset]=[u=v]$ since each creation factor must use its minimum weight. This explains the deleted-message test below. [pcc:unverified]

## From messages to a smaller grid

The message is a pair $(i,\sigma)$. Let $c_s=\lceil\log_2\sum_{i=0}^{2h}P(s+i)\rceil$. The two cuts take $c_s,c_{-s}$ bits, setting invalid indices to zero. Use the actual integer

$$b_L=\max\{2L,\ \max_{|s|\le2h}(c_s+c_{-s})\}.$$

The Hardy–Ramanujan partition estimate, as used in Appendix B (46), gives $\log_2 P(t)=a\sqrt t+O(\log(2t))$ for $t\ge1$, $a=\pi\sqrt{2/3}/\ln 2$. Minimality of $h$ gives $a\sqrt h=L+O(\log(2L))$ and $\Delta=2^{O(L)}$. Bound each sum by $(2h+1)P(2h\pm s)$ and use $\sqrt{2h+s}+\sqrt{2h-s}\le2\sqrt{2h}$. Hence $b_L\le 2\sqrt2 L+O(\log(2L))$. [pcc:unverified]

### One reduction at capacity $H$

As in [#8371](../p61_affine_slots_20261215/REPORT.md#what-one-grid-reduction-preserves), capacity bounds the total incident bits, counting each edge twice. Group into $K=g^2$ vertices with at most $2H/K$ old incident bits per group and $(1+\eta)H/K^2$ bits per pair. Pin unused bits to zero so each pair has $\lambda=LB$ bits, with

$$B=\left\lceil(1+\eta)H/(LK^2)\right\rceil,\qquad W=Bb_L.$$

Place the clique in a square. Every pair of diagonal edges of a rectangle gives $B$ crossings. Expand all independently, choosing an index $s$ per block per rectangle. For each **whole** choice use the orientation of smaller total width. In a row contraction, horizontal edges are internal, vertical edges stay shared and the row factors attach to their respective lines. Column contraction exchanges the roles. Add the branch counts directly. [pcc:unverified]

The cheaper orientation costs at most the average, so its total incident width $U'$ satisfies

$$U'\le g^2(g-1)\lambda+\binom g2^2 W\le H'=\frac{K^2W}{4}.$$

A pair of lines shares at most $g\lambda+\binom g2 W\le2H'/g^2$. Both inequalities use $W\ge2\lambda$. Each line thus sees at most $2H'/g$ bits. These bounds still work if one individual cut exceeds $2L$ bits. [pcc:unverified]

## Choosing the block size and the number of levels

Use a Boolean network with one shared bit string per edge. Require polynomial-time description generation and polynomial-time evaluation of every original local predicate in $n$. Assume total incident bits at most $H_D=2^{19}mn$ and maximum incident bits $O(mn^{3/4})$. Use the [#8371 grouping schedule and proof](../p61_affine_slots_20261215/REPORT.md#one-schedule-for-all-lengths). With binary logarithms let $K_0=2$ and

$$s_j=2^{10+\lceil\log(1+\log K_{j-1})\rceil+4\lceil\log(j+1)\rceil},\quad
g_j=K_{j-1}s_j,\quad K_j=g_j^2.$$

Choose $D$ largest with $K_D^{64}\le n$. If unavailable or zero use the finite branch below. At positive depth set

$$m=\max(7,\lfloor 2^{D/4}\rfloor),\qquad
L=2^{\lfloor\log((\log n)/32)\rfloor}.$$

Thus $L=\Theta(\log n)$ and all block matrices take polynomial work and space to construct. For exact Boolean counts use the ring modulo $2^{1+U/2}$ where $U$ is the original total incidence. The count is at most $2^{U/2}$, so its final residue recovers it uniquely. All formal subtractions and message arithmetic are valid in this ring. [pcc:unverified]

### Charging the grouping

Start with $G=1024K_D^6$ bins and require the largest vertex to fit $H_D/G$. This holds eventually as $G=O(n^{3/32})$. Greedy packing gives bin mass at most $2H_D/G$. Use the [top coloring](../p61_fixed_exponent_20261215/REPORT.md#grouping-into-a-clique) with $\eta_D=1/22$. After each grid, the line and pair bounds just proved give the same hypotheses for the [balanced regrouping](../p61_affine_slots_20261215/REPORT.md#top-grouping-and-subsequent-balanced-partitions) into $K_{j-1}$ groups, with $\eta_{j-1}=(j+1)^{-2}$. A deterministic search over all top colorings and then permutations costs $O(n^{3/32}\log n)$ log work per node. At the bottom one may simply enumerate the final graph without regrouping. [pcc:unverified]

### Total capacity

Put $\rho=1/\sqrt2$. The actual width bound gives

$$H_{j-1}\le (\rho+O(\log L/L))(1+\eta_j)H_j+O(K_j^2 L).$$

Here $2^j\le\log K_j<55\cdot2^j$ as in #8371. Thus $2^D=\Theta(\log n)$, $D=O(\log\log n)$, and the cumulative relative loss is bounded since $\sum\eta_j=O(1)$ and $D\log L/L=o(1)$. Expanding the recurrence with the geometric discount gives $H_j=O(\rho^{D-j}mn+n^{1/32}L)$ and $\sum_j H_j=O(mn)$. [pcc:unverified]

## Paying for branches, table lookups and recovery

At level $j$ write $B_j,\lambda_j$ for the chosen block count and padded width. The bit count to enumerate all displacement vectors along a path is at most

$$\sum_{j=1}^D\binom{g_j}2^2 B_j\lceil\log(4h+1)\rceil
=O((mn/L+Dn^{1/32})\log L)=o(n/m).$$

This charges all $(4h+1)$ choices for every block. Since $m=\Theta((\log n)^{1/4})$, even the first term divided by $n/m$ is $O(\log\log n/\sqrt{\log n})$. Searching for groupings at every node and storing its polynomial-length description fits the same overall exponential time bound. [pcc:unverified]

### Polynomial workspace for an exact count

Keep one path and compute each requested table entry afresh. A grouped entry can enumerate its old settings in at most $2^{2H_j/K_j}$ trials. A line can enumerate its old endpoint settings in at most $2^{g_j^3\lambda_j}$ trials, as there are $g_j$ vertices each incident to at most $g_j^2\lambda_j$ bits. Enforce straight edges, pin padding and evaluate all local factors. A trial calls at most polynomially many earlier entries. The initial greedy bins cost an additional exponent $O(H_D/G)$. Thus the log costs of nested calls **add**, including recomputation. With the final enumeration they contribute at most [pcc:unverified]

$$O\left(H_0+H_D/G+\sum_{j=1}^D
 (H_j/K_j+H_j/g_j+g_j^3 L)+D\log n\right)=O(n/m).$$

Indeed $\sum_{j\ge1}\rho^{-j}/g_j$ converges, $g_j^3\le n^{3/128}$ and $\rho^D mn=\Theta(n/m)$. Loop counters, block matrices, branch data and the modular accumulators on a depth-$O(D+1)$ stack use polynomial space. This gives $2^{O(n/m)}$ bit time for a count, including zeros and pins. [pcc:unverified]

### Applying the result to the family

Use [#8371's affine positions](../p61_affine_slots_20261215/REPORT.md#coverage-with-one-map-per-position) over a nonsingular short Weierstrass curve in characteristic $p>3$ over the prime field, with supplied odd prime group order $r$. Its $m$ positions have $\lceil p^{1/m}\rceil$ labels each. This quantity still dominates every fixed power of $m$. The independent-seed acceptance tends to one and the expected inverse fraction of covered draws stays bounded by that report's raw second-moment proof. Its $7m-4$ identities obey the incident bounds above, with a unique extension per legal word. These are dependencies of the argument. The Dickson-root predicate is different. [pcc:unverified]

## End-to-end accounting and the P-61 exception

Under the [collection and verification rules of #8371](../p61_affine_slots_20261215/REPORT.md#collection-dependency-and-verification), let $N$ be one more than the number of lifting labels. The expected setup cost is polynomial in $n$ times $O(m\lceil p^{1/m}\rceil)$, including seed rejection, label tests and lifts. A block collects $N\le1+m\lceil p^{1/m}\rceil$ rows. Charge an exact count on each affine draw, including misses, and $O(n)$ child counts per hit. Check the signed labels, chords, total and assembled row. Expected draws per block are $O(m\lceil p^{1/m}\rceil)$ by the coverage bound. [pcc:unverified]

Dense elimination takes $O(N^3)$ field operations including a direct dependency check. With the hidden coefficients of [#8357](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost), keep selection independent of the coefficients given the drawn points. Denominator failure then costs an expected block multiplier $r/(r-1)$. Include random sampling, scalar arithmetic and verification on the original curve. Since $N\le2^{O(n/m)}$, these costs, the complete sequence of calls and even sequential scans of the full live storage fit $2^{O(n/m)}$ expected bit work. Stored labels and matrices may take $2^{O(n/m)}$ space. This argument gives $p^{o(1)}$, eventually within $O(p^{1/3})$. It assumes the cited coverage, network and collection proofs. [pcc:unverified]

### How early can this schedule start?

Here $n$ is the field bit length and the logarithm is binary. The following [capacity checks](schedule.csv) apply at the minimum lengths from the depth rule alone. Each ratio is rounded up relative to $H_D$. Branch bits bound the logarithm of the number of leaves. These two columns omit the other costs proved above. [pcc:unverified]

| Depth | Min. log n | Block bits | Capacity ratio | Branch bit ratio |
|:---|---:|---:|---:|---:|
| 1 | 2,048 | 64 | 0.812678 | 0.044921 |
| 2 | 7,168 | 128 | 0.653410 | 0.048665 |
| 3 | 17,536 | 512 | 0.462021 | 0.020645 |
| 4 | 39,040 | 1,024 | 0.335174 | 0.013369 |

For zero depth or failed size or coverage guards use the [finite branch of #8371](../p61_affine_slots_20261215/REPORT.md#finite-accounting-at-p-61), including its finite direct group fallback. All such exceptions are bounded. For public P-61, $p=2^{61}-1$, supplied $r=2305843010027268529$, this still uses seven affine positions with 421 labels each. The earlier direct scan bounds are about $3.16\times10^{21}$ to $1.17\times10^{23}$ expected lifted-word visits. The 61-bit row of the width check is illustrative. The actual P-61 schedule uses **no grid**. [pcc:unverified]

## Reproducing the integer checks

Run **sha256sum -c SHA256SUMS** and **./replay.sh** here with Bash, GNU utilities, a recent 64-bit C++20 compiler (g++) and GMP development headers. Optimized and checked builds reproduce all four CSV files, using the freshly generated width table for the schedule. Each run has a 90-second limit and 1 GiB address-space cap. No object store, group data or external services are needed. To regenerate the PDF and chart use **./render.sh** with Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Correctness and a deliberate fault

- [Integral coefficients](integral.cpp) test all partitions at weights one through four. Direct binary-margin enumeration checks the pairing. The two cuts agree in all 11,827 piece entries. Their sums pass 723 equality tests and 2,892 residue checks modulo 2, 4, 6 and 256. Removing the $s=i=0$ row message with empty intermediate partition changes 39 parities. [pcc:unverified]
- [The grid](grid.cpp) compares line sums with direct enumeration of all six edges, including the four straight edges. For one-bit and two-bit edges it exercises both orientations over the integers and modulo 2, 4 and 257. All twelve cases agree. On mixed predicates the exact counts are 7 and 578. Removing that message subtracts precisely the count with the alternate wiring $[x=y][u=v]$, here 8 and 599. The fault changes eight integer totals and five parities. Both pinned diagonal misses change from zero to $-1$. [pcc:unverified]

### Widths and thresholds

- [Width computation](width.cpp) uses Euler's partition recurrence. An independent allowed-part recurrence checks every value through 21,484. Separate divisor-sum identities check sixteen larger or selected milestones. Explicit enumeration covers partitions through weight 48, both signed windows through six bits and four-symbol words through eight bits. [pcc:unverified]
- The binary comparison uses $A_j=\sum_{k=j}^L\binom Lk3^{L-k}$ and the maximum of $\lceil\log A_j\rceil+\lceil\log A_{L-j}\rceil$. The first strict reduction in the combined partition width against this maximum occurs at 24 bits. At 61 bits the maxima are 190 and 214. The partition formula uses 1,533 terms at that length and a single cut can reach 137 bits. These are message counts before any rank optimization. [pcc:unverified]
- [Schedule arithmetic](schedule.cpp) checks 512 levels of the size and arity recurrence. The arity first reaches eight at depth twelve. It checks the padded capacities and branch bounds for the first four threshold inputs. Neither a full grid at those sizes nor an elliptic-curve implementation ran. Independent review of the whole argument remains open. [pcc:unverified]
