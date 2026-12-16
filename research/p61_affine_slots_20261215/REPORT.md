# How far can the number of summands grow?

15 December 2026 · [PR #8371](https://github.com/isogeny-labs/crypto/pull/8371) · [Schedule](schedule.csv) · [Small groups](tiny.csv) · [Balanced partitions](balanced.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed result for independent review.** On nonsingular short Weierstrass curves over prime fields $p>3$ with supplied odd prime group order, the argument below gives a single randomized index-calculus procedure with verification and expected bit work

$$2^{O(n/(\log_2 n)^\alpha)},\qquad
n=\lceil\log_2 p\rceil,\qquad \alpha=\tfrac12\log_2(12/11)\approx0.062765.$$

This is $p^{o(1)}$, eventually within $O(p^{1/3})$. The proof uses independent affine coordinate sets and tracks the cost of a growing number of grid reductions. It is a paper argument with finite controls. No formal certificate or practical speed claim is attached. [pcc:unverified]

![Two example signed words. Columns two and five each use one label, even when its sign changes. The other columns use two.](slots.png)

[Vector diagram](slots.svg) · [Raw moment check](tiny.rs) · [Balanced grouping check](balanced.rs) · [Exact arithmetic](schedule.cpp)

| Question | Result under the proposed proof |
|:---|:---|
| What changes for seven summands? | 45 congruences per full query network, compared with 129 in #8366. The number of base columns changes too. |
| Does the recursion run at P-61? | No. The first nontrivial grid requires at least $2^{2048}$ input bits in the field size. The schedule still enumerates at 61 bits. |
| Do these bounds apply to the original Dickson base? | No. The affine sets have a different predicate. The serial Dickson construction still exceeds the proved budget. |
| Is there an end-to-end speed comparison? | No. The 61-bit numbers below are expectations and bounds in explicitly stated units. |

## Sources and scope

[Kaarelson v2, §7, Theorem 7](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) gives the same rate exponent for the three-bit construction, conditionally on the engine and uniform network inputs (E) and (N), over a wider class of groups. This note attempts a direct proof in the supplied prime-order setting. It builds on the Rudich–Rousseau crossing and grid identities as restated with sources in [#8369](../p61_fixed_exponent_20261215/REPORT.md). We use the explicit identities there and reprice every stage here. A theorem for each fixed exponent would not by itself justify varying the parameters. [pcc:unverified]

## Coverage with one map per position

Take $m\ge2$ and $h=\lceil p^{1/m}\rceil$. Position $i$ uses labels $0\le x<h$ with abscissa $F_i(x)=A_i x+B_i$ in the field. Draw all $2m$ coefficients independently uniformly, including zero slopes. With prime group order $r$, each abscissa has either two opposite lifts or none. Let $b_i$ be the number of lifting labels in position $i$. Before any rejection, count all signed words, including repeated coordinates, illegal chords and the identity. Put

$$W=\prod_i 2b_i,\qquad N_y=\#\{\text{words of sum }y\},\qquad
V=r\sum_y N_y^2-W^2.$$

Two distinct evaluations of one affine map are independent uniform, by invertibility of the two-by-two evaluation matrix. Each pair of words uses at most two per position. With $\beta=(r-1)/p$,

$$\mathbb E W^2=[2h\beta+h(h-1)\beta^2]^m,\qquad
\mathbb E V=(r-1)\left[\frac{h(r-2)}p+\frac{h(h-1)}{p^2}\right]^m.$$

**Proof.** For a nontrivial complex character $\chi$ of the group, a label contributes zero or $\chi(P)+\chi(-P)$. Summing over the field, its mean is $-1/p$ and its mean squared magnitude is $(r-2)/p$. Indeed each point except the identity occurs once in the first sum. The second adds two for each lifting abscissa plus the character sum at doubles of nonzero points, which is $-1$. Thus each slot contributes the bracket in the second formula. The Fourier coefficient of the raw counts is the product of the slot sums. Use independence and character orthogonality over the $r-1$ nontrivial characters. For the trivial character the single-label moments are $\beta$ and $2\beta$, giving the first formula. [pcc:unverified]

### Accepted seeds and legal support

Require all $mh$ abscissae distinct and $b_i\ge b_0=\lceil (1-1/(2m))h/2\rceil$ in every position. Put $\theta=\beta/2$, $\mu=h\theta$, $v=h\theta(1-\theta)$ and $d=\mu-b_0+1$. For $d>0$ the acceptance probability is at least

$$a=\left(\frac{d^2}{d^2+v}\right)^m-\Delta,\qquad
\Delta=\binom{mh}2/p.$$

The mean and variance of $b_i$ use only pairwise independence. Apply the one-sided Chebyshev inequality to each slot, multiply by independence and subtract the duplicate bound. For the growing schedule below, Hasse gives $d\sim h/(4m)$, and $1-a=O(m^3/h+(mh)^2/p)=o(1)$. Use these estimates when $a>0$. [pcc:unverified]

A legal word adds each point by an affine chord. Its next point must avoid both signs of the running sum. The second label is automatically legal. Later steps allow at least $2b_i-2$ choices. In fact pair each legal prefix with the one obtained by flipping its final sign. The resulting sums $R+P,R-P$ are distinct up to sign, since $R,P$ are nonzero and the order is odd. Each next label is forbidden for at most one of these prefixes. This improves the factor to $\max(b_i,2b_i-2)$ and keeps it positive even at $b_i=1$. No reordering across slots is allowed. [pcc:unverified]

In our estimates $b_0\ge2$. Write $L=(2b_1)(2b_2)\prod_{i=3}^m(2b_i-2)$ and let $S$ count nonzero targets with legal words. At least $L$ legal words contribute to the raw counts on these targets. Hence

$$L^2\le S\sum_yN_y^2,\qquad \frac rS\le (W/L)^2+V/L^2.$$

Here $W/L\le(b_0/(b_0-1))^{m-2}=O(1)$ and $L=\Omega(h^m)$ uniformly since $m/h=o(1)$. Hasse and the exact moment imply $\mathbb E V=O(rh^m)$, since $(1+O(p^{-1/2}+h/p))^m=O(1)$. Acceptance increases this upper bound by at most $1/a$, and $h^m\ge p$. Thus $\mathbb E_{\rm acc}(r/S)=O(1)$. This uses the raw second moment without assuming that deleting illegal words decreases centered variance. [pcc:unverified]

## The counting network

A Boolean network has a polynomial number of vertices and a shared bit string per edge. Its value sums the product of local predicates over all edge settings. Write $U$ for the sum of incident widths, counting each edge twice, and $P$ for the largest incident width at any vertex. Use the digit, transform and carry construction in [#8366](../p61_polynomial_labels_20261215/REPORT.md#exact-witness-equations) with the [explicit size bounds of #8369](../p61_fixed_exponent_20261215/REPORT.md#an-explicit-incident-budget). Only the abscissa equation changes. Each position uses one affine congruence and two curve congruences. Each of the $m-1$ chords uses four, including an inverse requiring different abscissae. There are $7m-4$ identities. [pcc:unverified]

Pin the final running sum to the target. The input prefix specifies leading bits of the ordered string of labels and signs, each label taking $\lceil\log_2 h\rceil$ bits. Require legal ranges and use the upper half of the field to define the sign. Supply every private digit on its own edge from an all-ones leaf. Each digit source checks all outgoing copies. As in the cited construction, each signed word has a unique extension when valid, including all quotient, transform, comparison and carry wires. Thus the value counts exactly all legal words extending the prefix, with zero on a miss. [pcc:unverified]

Each identity uses at most $2048s^2$ wire bits before doubling with $s\le4\sqrt n$. Its transform vertices each see $O(n^{3/4})$ bits. Even allowing every source digit to feed all identities gives

$$U\le H_D=2^{19}mn,\qquad P=O(mn^{3/4}).$$

The network description, local checks and coefficients have polynomial cost in $m,n$ with uniform degree. They use the affine coefficients directly, without storing an exponentially long selector in the network. [pcc:unverified]

### What one grid reduction preserves

We use the [integer factorization and two orientations](../p61_fixed_exponent_20261215/REPORT.md#two-crossed-equalities) from #8369. For clarity the cost parameters are restated. Group a network of capacity $H\ge U$ into $K$ colors. Require total old incident width at most $2H/K$ per color and at most $(1+\delta)H/K^2$ shared bits per color pair. Sum all internal wires within each color and concatenate each pair of external messages, padding unused bits with forced zeros to common width

$$\lambda=3\left\lceil\frac{(1+\delta)H}{3K^2}\right\rceil.$$

This gives a clique of $K$ integer tables with the same sum. Table construction costs $2^{O(H/K+K)}$ times a polynomial, including initialization of every padded entry. [pcc:unverified]

For $K=g^2$ place these tables on a square grid. Replace the two diagonal tests per rectangle by the coefficient expansion of #8369. For $t=\lambda/3$ each index $i=0,\ldots,t$ gives row and column message widths $4t+3i$ and $7t-3i$. For each entire vector of indices use one global orientation of smaller total width. Sum the signed branch values, then divide exactly by $2^{t\binom g2^2}$. There are $(t+1)^{\binom g2^2}$ branches. In either orientation a pair of lines shares at most $g\lambda+\binom g2(7\lambda/3)$ bits. Using the mean of the two orientations for the total gives, for $\rho=11/12$,

$$U'\le g^2(g-1)\lambda+(11/3)\binom g2^2\lambda\le H'=\rho K^2\lambda,
\quad P'\le2H'/g,\quad w'_{ab}\le2H'/g^2.$$

The pair bound is crucial for the next grouping. Per branch a line table sums over at most $g^3\lambda$ old bits with at most $(7/6)g^3\lambda$ new ones, costing $2^{O(H/g+g^3)}$ times a polynomial. [pcc:unverified]

## One schedule for all lengths

All logarithms below are binary unless marked otherwise. Set $K_0=2$, $\ell_j=\log K_j$. For $j\ge1$ put

$$s_j=2^{10+\lceil\log(1+\ell_{j-1})\rceil+4\lceil\log(j+1)\rceil},
\quad g_j=K_{j-1}s_j,\quad K_j=g_j^2,\quad \delta_j=(j+1)^{-2}.$$

For $n<64$ there is no available level. Use the finite branch below with $m=7$. Otherwise take the largest $D$ with $K_D^{64}\le n$ and choose
$$m=\max(7,\lfloor\rho^{-D/2}\rfloor).$$

If $D=0$, use the finite branch as well. These are exact integer comparisons. Compute logarithms of the powers of two first. By induction $2^j\le\ell_j<55\cdot2^j$. Indeed $\ell_j=2\ell_{j-1}+2\log s_j$, and under the induction hypothesis the last term is at most $34+10j$. Summing the resulting geometric series after division by $2^j$ proves the bound. Hence $2^D=\Theta(\log n)$, $m=\Theta((\log n)^\alpha)$ and $\rho^D mn=\Theta(n/m)$. Here $h$ dominates every fixed power of $m$. [pcc:unverified]

### Top grouping and subsequent balanced partitions

At the top use the [Chebyshev argument](../p61_fixed_exponent_20261215/REPORT.md#grouping-into-a-clique) with $G=1024K_D^6$ initial bins, $K_D$ colors and slack $1/22$. Its guard $P\le H_D/G$ holds eventually since $G=O(n^{3/32})$. Collapsing greedy initial bins costs $2^{O(H_D/G)}$ times a polynomial. Use the finite branch if the guard fails. The graph after each grid has the stronger pair bound above. [pcc:unverified]

At grid $j$ the new graph has $g=g_j$ lines. Write $K=K_{j-1}$, $s=s_j=g/K$, $\delta=\delta_j$ and $H=H'$ for its capacity. Partition a uniform random permutation into $K$ groups of $s$ vertices. Each group has mass at most $2H/K$. For a fixed pair of groups let $X$ be their shared width. Sampling without replacement gives

$$\mathbb E X=\frac{U's^2}{g(g-1)}\le\frac{H}{K^2}\left(1+\frac1{g-1}\right)
\le(1+\delta/2)H/K^2.$$

Expose the $2s$ positions of these groups one at a time. Completions for two next choices correspond by a transposition. At most $2s$ old pair edges disappear and at most $2s$ new ones enter. Nonnegativity and the pair bound limit the absolute change to $4H/(gK)$. Each conditional-mean increment is thus bounded by that amount. The one-sided Azuma–Hoeffding inequality gives

$$\Pr[X>(1+\delta)H/K^2]\le \exp(-\delta^2 s/256).$$

Indeed the deviation is at least $\delta H/(2K^2)$ and the sum of squared increment bounds at most $2s(4H/(gK))^2$. Since $s\ge1024(1+\log K)/\delta^2$, the union bound over pairs is below one. A deterministic search over permutations therefore suffices. The probability argument does not assume a free coloring oracle. [pcc:unverified]

## End to end with variable arity

Let $H_j$ denote the capacity immediately before forming the $K_j$ clique. The slack there is $\eta_D=1/22$ at the top and $\eta_j=\delta_{j+1}$ for $j<D$. The width formula gives

$$H_{j-1}\le \rho(1+\eta_j)H_j+3\rho K_j^2,\qquad
H_j=O(\rho^{D-j}mn+n^{1/32}).$$

The second bound follows by expanding the recurrence. Products of the slack factors are bounded by $\exp(1/22+\sum_{j\ge1}(j+1)^{-2})$, and the additive terms sum with geometric discounts. In particular $\sum H_j=O(mn)$. [pcc:unverified]

### Cost of a complete count

- Each construction exponent $O(H_j/K_j+K_j)$ or $O(H_j/g_j+g_j^3)$ is $O(\rho^D mn+n^{1/32})$. Indeed $\rho^{-j}/K_j$ and, for $j\ge1$, $\rho^{-j}/g_j$ are bounded. The bottom two-vertex enumeration has exponent $O(H_0+1)$. [pcc:unverified]
- Enumerating all top colorings costs at most $K_D^G$ trials. Later searches use at most $g_j!$ trials each. Their log costs per node are $O(n^{3/32}\log n)$. The log of the number of nodes in the whole recursion is $O((D+1)n^{1/32}\log n)$ by the coefficient-vector count. Both are $o(n/m)$. [pcc:unverified]
- Track the sum over current tables of the logs of their maximum absolute entries, replacing zero maxima by one. In a collapse each old table contributes to one new table and summing the internal wires adds at most $U$ bits. In a grid branch each old table again contributes once, message factors have magnitude at most one and summing old settings adds $O(K_j^2\lambda)$ bits. Thus partial products and entries need $O(mn)$ bits. The accumulated branch sums add at most the log branch counts per level. The power-of-two divisors also fit since $t\binom{g_j}2^2=O(K_j^2\lambda)$. All indices and arithmetic have polynomial bit cost per elementary operation. [pcc:unverified]

Consequently each count takes $2^{O(n/m)}$ bit work including construction, arithmetic, refusals and every search. The constants in this bound are absolute. [pcc:unverified]

### Collection, dependency and verification

For a nonidentity generator and a public curve point, use the [uniform draw and hidden-coefficient argument of #8357](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost). Keep one column per lifting label and require $N=1+\sum_i b_i\le1+mh$ hits. Use fresh independent draws and choose the witness by prefix counts using only the drawn point. Verify the labels, signs, every chord and the total. Charge a root call on every affine draw and at most $m(\lceil\log h\rceil+1)=O(n)$ children per hit. By coverage, the expected number of draws per block is $O(mh)$. [pcc:unverified]

For this growing regime even dense elimination on the rectangular matrix costs $O((mh+1)^3)$ field operations, within $2^{O(n/m)}$. Verify a nonzero left dependency directly. The hidden coefficients stay independent uniform given the selected points and rows. The denominator fails with probability $1/r$, so fresh blocks on the same seed cost a factor $r/(r-1)$. Include scalar arithmetic, final verification, setup rejection, duplicate tests, lifts and random sampling. All field operations and expected random generation per field element cost polynomial work in $n$. This proves the proposed expectation. Sequential memory scans preserve the rate as well. Live storage is bounded deterministically by $2^{O(n/m)}$ with buffers reused on retries. Charge this bound per access before taking expectations. [pcc:unverified]

## Finite accounting at P-61

Use [the public test fixture](../p61_interval_m7_20261215/REPORT.md) with $p=2^{61}-1$, $A=-3$, $B=$ 0x54aa66b458b77ec and supplied $r=2305843010027268529$. Here $m=7,h=421,b_0=196$, $a>0.078615$. For exceptional lengths without a grid, enumerate the lifted words directly. If the acceptance or size conditions $d>0,a>0,b_0\ge2,h\le p$ fail, use direct finite group enumeration instead. All of these exceptional ranges are bounded. The first grid needs $n\ge 2^{2048}$ because $\ell_1=32$, and the first arity above seven needs $D=48$. These cutoffs are specific to this sufficient schedule. [pcc:unverified]

Let $N_0,L_0,W_0$ be the values of $N,L,W$ at $b_i=b_0$ for all $i$, and $R=(W_0/L_0)^2$. Put $\gamma=r/(r-1)$. The expected rows and misses per block are at most

$$B=[1+m(\mu+v/d)](a+\Delta)/a,\qquad
J=(R-1)B+N_0\mathbb E V/(aL_0^2).$$

Indeed conditioning a slot on passing the threshold raises its mean by at most $\sqrt{v(1-t)/t}\le v/d$ by Cauchy–Schwarz, where $t$ is its pass probability. The slots remain independent until duplicate rejection, which inflates nonnegative expectations by at most $(a+\Delta)/a$. For misses apply the coverage inequality to $N(r/S-1)$. Both $N/L^2$ and $NW/L^2$ decrease in each $b_i$ by their product formulas. [pcc:unverified]

| Expected resource including retries | Ceiling |
|:---|---:|
| Setup trials and label tests | 13 and 37,487 |
| Rows and misses | 1,523 and 49,191 |
| Draws | 50,713 |
| Child counts and total calls under the prefix interface | 106,543 and 157,255 |

The last ceiling uses $\gamma(71B+J)$. Alternatively scan all $W$ lifted words per affine draw, retaining the first valid witness during counting. The expected candidate visits for this policy obey

$$N_0(r-1)\le\mathbb E[\text{visits}]\le
\frac{\gamma(r-1)}{ra}\left(R\mathbb E[NW]+\frac{N_0W_0\mathbb E V}{L_0^2}\right).$$

Conditional on a seed the first block takes $N(r-1)/S$ affine draws in expectation and $S\le W$. For the upper bound use the same coverage inequality, with $\mathbb E[NW]=(h\beta)^m[1+m(\mu+1-\theta)]$ from the independent first two slot moments. The interval is about $3.16\times10^{21}$ to $1.17\times10^{23}$ visits, with no conversion to seconds. No matching rho run was made. [pcc:unverified]

### Boundary and checks

The [original Dickson predicate](../p61_dickson_m7_20261127/PROOF_NOTE.md) at $h=2^k$ uses $k$ successive squarings in its direct recurrence. For $2^k$ on the scale of $p^{1/m}$ a serial chain with full-width states transmits $\Theta(nk)$ bits per position. At fixed arity this is $\Theta(n^2)$ per position. At the growing arity it is $\Theta(n^2/m)$ per position, still $\Theta(n^2)$ overall. Both exceed the respective $O(mn)$ budgets. No impossibility result for other representations follows. [pcc:unverified]

Run **sha256sum -c SHA256SUMS** and **./replay.sh** with Bash, GNU utilities, recent Rust, g++ and GMP development headers. Both builds check the same three CSVs. The cyclic models exhaust 1,894,012 independent seeds and 268 shared-map controls. All eight independent raw moments agree. Sharing a map fails both formulas in every model. The sign-pair bound covers all 1,440 accepted cases where the simpler product was zero. The grouping checks exhaust 122,424 permutations and 3,408,624 swaps. In a unit four-vertex graph every balanced split has pair mass four while $H/K^2=3$. The schedule arithmetic checks through level 512. These are finite controls on a proposed proof, with no formal certification. [pcc:unverified]
