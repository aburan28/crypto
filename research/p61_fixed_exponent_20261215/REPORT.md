# A fixed counting exponent and its cost at P-61

15 December 2026 · [PR #8369](https://github.com/isogeny-labs/crypto/pull/8369) · [Schedule and costs](budget.csv) · [Checks](replay.sh) · [Hashes](SHA256SUMS)

**Proposed result for review.** The polynomial-label construction in [#8366](../p61_polynomial_labels_20261215/REPORT.md) needs only a fixed positive exponent for exact counts. Below we derive the required bound from integer identities and elementary probability. In particular we can dispense with the general engine hypothesis (E) in that proposal. Combining this with the coverage and sparse dependency arguments gives expected $O(p^{2/7}\operatorname{polylog}p)$ bit work on the stated family with indexed memory and polynomial cost for addressing. There is no formal certificate for the combined argument. [pcc:unverified]

**At 61 bits** the explicit schedule takes its enumeration branch. With 1,003 labels, even retaining a witness in the first scan gives at least $6.698\times10^{26}$ expected candidate visits per target under that rule. This is a count of loop iterations. No P-61 solution or elapsed time was measured. [pcc:unverified]

![Analytic bounds for two complete-scan policies on the public P-61 fixture. Neither interval predicts the cost of a different counter.](visits.png)

[Vector chart](visits.svg) · [Arithmetic](budget.cpp) · [Groupings](grouping.csv) · [Crossings](crossing.csv)

## Scope and provenance

The family consists of nonsingular short Weierstrass curves over prime fields with $p>3$, a supplied odd prime group order $r$, nonidentity generator and a public group point. Use $n=\lceil\log_2 p\rceil$ and $h=\Theta(p^{1/7})$ labels. For example use $h=\lfloor1003\lfloor p^{1/7}\rfloor/420\rfloor$ for sufficiently large fields and P-61. The benchmark is the public fixture from [#8357](../p61_interval_m7_20261215/REPORT.md), with $p=2^{61}-1$, $A=-3$, $B=$ 0x54aa66b458b77ec and $r=2305843010027268529$. Its supplied order is trusted. This uses polynomial labels, leaving the original [Dickson selector](../p61_dickson_m7_20261127/PROOF_NOTE.md) open. [pcc:unverified]

The method follows [Kaarelson v2, §§2–4 and 8](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) and the engine work credited there, especially the Rudich–Rousseau development vendored at that revision. Specific sources are [Cross](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Cross.lean), [Pieces](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Pieces.lean), [Level](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/Level.lean) and [EngineGroup](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/lean/vendor/rudich-factoring/FactoringAux/EngineGroup.lean). These are source references. We did not build Lean or import its interval theorem for the changed predicate. The exponent and crossing method have prior art. Our purpose is to make the needed specialization and its costs independently checkable. [pcc:unverified]

## A sufficient counting statement

Consider a loopless graph of polynomial size with nonnegative integer edge widths. An edge of width $w$ carries one shared string of $w$ bits. Parallel edges are allowed. At each vertex a Boolean function on its incident strings can be evaluated in polynomial time. The size parameter $n$ is available. Description generation and local evaluation are uniform polynomial-time algorithms. The value is the sum over all edge settings of the product of all vertex functions, including isolated vertices. Write $d_v$ for the sum of widths at $v$, $U=\sum_v d_v$, $P=\max_v d_v$. [pcc:unverified]

**Lemma.** If $U\le Cn$ for a fixed integer upper coefficient $C\ge1$ and $P=o(n)$ uniformly, then for each fixed rational $\epsilon>0$ there is a deterministic exact evaluator in $2^{\epsilon n}\operatorname{poly}(n)$ bit work. We use indexed memory, charging polynomial time for operations on polynomial-length addresses and integers. The construction pays for every table. Its constants and polynomial degree may depend on $C,\epsilon$. [pcc:unverified]

### Grouping into a clique

Use a positive capacity $H\ge U$. Fix $K\ge2$, $\delta=1/22$ and $g(K)=1024 K^6$. First suppose there are $g=g(K)$ vertices with $P\le 2H/g$. Give each an independent uniform color among $K$. The mass of one color, the sum of the original degrees assigned to it, has mean $U/K$ and variance at most $\sum d_v^2\le UP$. The total edge width between two particular different colors has mean $U/K^2$. Its variance is also at most $UP$. Disjoint edges give independent indicators, and bounding every remaining covariance by one costs at most $\sum_{e=uv} w_e(d_u+d_v)=\sum_v d_v^2$. [pcc:unverified]

Chebyshev and a union bound show that the probability of any mass exceeding $2H/K$ or any pair width exceeding $(1+\delta)H/K^2$ is at most

$$2K^3/g+K^6/(g\delta^2)<1.$$

Thus exhaustive search over $K^g$ colorings suffices. Both parameters are constants at any fixed stage. Collapse each color, summing the internal wires once and multiplying its local functions. Concatenate the wires for each pair into one edge of common width

$$\lambda=3\left\lceil\frac{(1+\delta)H}{3K^2}\right\rceil.$$

Pin every unused bit to zero. This includes dummy edges between empty groups. Collapsing preserves the sum by distributivity. Each old color touches at most $2H/K$ bits, so its table can be accumulated with at most $2^{2H/K}$ local settings plus initialization of at most $2^{(K-1)\lambda}$ entries. Both are at most $2^{2H/K+O_K(1)}$ up to polynomial factors. [pcc:unverified]

For the initial graph take $H=Cn$ and require $P\le H/g$. Greedily place each vertex in a bin of least mass. Its new mass is at most $H/g+P$. Collapse the $g$ bins, summing all internal settings as above. This costs at most $2^{2H/g}\operatorname{poly}(n)$ and gives the required input bounds. The guard holds eventually. For exceptional inputs use direct enumeration. [pcc:unverified]

### Two crossed equalities

All operations in the sign exponent below are in $\mathbb F_2$. For three-bit blocks write

$$\phi(a,b)=\sum_{i\le j}a_i b_j+b_1 a_2 a_3+a_1 b_2 a_3+a_1 a_2 b_3,\qquad
\psi_k(a,b)=[a+b=k](-1)^{\phi(a,b)}.$$

For the four corners $x,y,u,v$ in reading order set
$$R=\sum_k\psi_k(x,y)\psi_k(v,u),\qquad
C'=\sum_k\psi_k(x,u)\psi_k(v,y).$$

Then $R+C'=2[x=v][y=u]$. Both vanish unless $x+y+u+v=0$. When that sum is zero put $z=x+v=y+u$. The sign difference modulo two is the sum of $\phi$ at $(x,y),(x+z,y+z),(x,y+z),(x+z,y)$. Expansion cancels all mixed terms containing $x$ or $y$, leaving $\sum z_i+\sum_{i<j}z_i z_j+z_1z_2z_3=1+\prod(1+z_i)$. Nonzero $z$ gives cancellation. At zero both signs are positive. [pcc:unverified]

For $\lambda=3t$ split each string into $t$ blocks. Let $A_i$ be the coefficient of $T^i$ in $\prod_{s=1}^t (R_s+T C'_s)$. Their sum is $2^t$ times the two equality tests. Each $A_i$ can itself be written as a sum over a shared message of a product of two local functions, either by rows or by columns. The respective widths are

$$c_R=4t+3i,\qquad c_C=7t-3i,\qquad c_R+c_C=11\lambda/3.$$

Use a $t$-bit mask of weight $i$ for the positions using $C'$. Wrong weights contribute zero. By rows each $R$ needs three bits for $k$, and each $C'$ needs six to send the first pair of blocks, testing that copy at the sender. By columns the roles reverse. Each local factor takes polynomial time and has magnitude at most one. This uses the uncapped widths, with no ceiling loss. [pcc:unverified]

### One reduction step

Suppose the clique has $K=g^2$ vertices. Arrange them on a $g$ by $g$ grid. Give each endpoint its own copy of each incident edge and enforce equality across the two endpoints. Every edge outside a row or column is a diagonal of a unique rectangle. Pair its test with the other diagonal of that rectangle. There are $m=\binom g2^2$ rectangles. Expand the product of their coefficient sums. This yields $(t+1)^m$ terms. **Sum the signed values before dividing by $2^{tm}$**. Individual terms need not be divisible. [pcc:unverified]

For each entire vector of coefficient indices choose one orientation. To group by rows, enforce horizontal equalities inside each row. Use one shared string per vertical edge and one row message per rectangle. At each row sum over the old endpoint settings, testing copies against the shared strings and multiplying old table entries and local message factors. This produces an integer table on the new incident wires. The other orientation exchanges rows and columns. Both have the same value for that term. Different rectangles need not prefer the same direction. We compare the two **total** widths. [pcc:unverified]

The smaller total is at most their mean, which includes the remaining straight edges. For $\rho=11/12$ this gives

$$U'\le g^2(g-1)\lambda+(11/3)m\lambda\le\rho g^4\lambda=H'.$$

The last inequality follows by expansion. A line is incident to $g(g-1)$ external straight edges and $(g-1)\binom g2$ rectangle messages each of width at most $7\lambda/3$. Thus
$$P'\le g(g-1)\lambda+(7/6)g(g-1)^2\lambda
\le (7/6)g^3\lambda \le 2H'/g.$$

A line originally held at most $g^3\lambda$ endpoint bits. Enumerating them and all new incident bits costs at most $2^{(13/6)g^3\lambda}\operatorname{poly}(n)$ per term. Since $K=g^2$, the exponent is at most $3H/g+O_g(1)$. The new capacity satisfies
$$H'=\rho K^2\lambda\le (23/24)H+(11/4)K^2.$$

### Choosing fixed constants

Choose $K_0\ge\max(2,64C/\epsilon)$ integral. Take $D$ with $(23/24)^D C\le\epsilon/4$ and put $K_j=g(K_{j-1})^2$ for $1\le j\le D$. Start with $g(K_D)$ bins and group to $K_D$ colors. At each step the new network has exactly $g(K_{j-1})$ vertices with $P'\le2H'/g(K_{j-1})$. Apply the grouping argument directly to reach $K_{j-1}$. Stop after forming the $K_0$ clique. [pcc:unverified]

At step $i$ from the top, $H\le(23/24)^i Cn+O_{C,\epsilon}(1)$. The construction exponents are bounded by $3Cn/K_0+O_{C,\epsilon}(1)$. At the bottom enumerate all $\binom{K_0}2\lambda$ edge bits, at most $(1+\delta)\epsilon n/8+O_{C,\epsilon}(1)$. All exponents fit the lemma. The number of subproblems is polynomial in $n$ since $D$ and each grid size are fixed. A branch starts with Boolean tables. Initial partial sums have $O(n)$ bits. Each further table entry adds at most exponentially many products of a constant number of such entries with unit or zero factors. Induction over fixed depth keeps $O_{C,\epsilon}(n)$ bits, including the signed partial sums and divisors. Table addresses also have this size. This proves the lemma in the stated bit model. No table or coloring is supplied as advice. [pcc:unverified]

## Applying the lemma to polynomial labels

Use the [129 identities and two-stage transform](../p61_polynomial_labels_20261215/REPORT.md#exact-witness-equations) of #8366. Here are the size and encoding details for applying this particular lemma. For seven labels there are 91 Horner steps, 14 curve tests and 24 chord checks. Use canonical residues, label bounds, prefix comparisons and a fixed final affine sum. Each congruence $E=0\bmod p$ uses the unique quotient in $E+4p^2=qp$, $0\le q<8p$. A valid ordered string has one setting of all auxiliaries because the chord denominator is nonzero and the upper-half sign chooses the lift. Invalid strings have none. This covers the empty prefix and every child, including misses. [pcc:unverified]

Each freely chosen digit gets a wire to a distinct leaf accepting every setting. A vertex checks its local predicate and equality of all outgoing messages to the values computed from its inputs. Each received message is the same edge string. This preserves multiplicity, including when two private choices have identical outgoing messages. Comparison chains and carry chains have fixed initial states, deterministic updates and checked final states. Use only canonical bit encodings, with unused or redundant codes rejected. This is a Boolean equality network. [pcc:unverified]

### An explicit incident budget

For $n\ge25$ take $d=\lceil\sqrt n\rceil$, $s$ the smallest power of two at least $d+4$, and radix $2^d$ with $s$ digits. Then $s\le4\sqrt n$ and $sd\ge n+3$. Each identity has at most 16 terms of at most two factors with signed coefficients of magnitude at most four. This includes $4p^2$ as the term $4\cdot p\cdot p$ and treats field coefficients as operands. Its digit polynomial has degree below $2s$ and each coefficient has magnitude below $64s2^{2d}$. [pcc:unverified]

Use modulus $2^{8s}+1$ and root $2^8$ of order $2s$. Its $s$-th power is $-1$. For a nonzero frequency $k<2s$ a shift by $s/\gcd(k,2s)$ negates the geometric sum, and two is invertible. Hence the transform is invertible. The coefficient bound is below half the modulus, so signed recovery is exact. Starting with zero carry, add each coefficient, require divisibility by $2^d$, and pass the quotient. Final zero is equivalent to the original integer identity. The carry magnitude stays below $64s2^{2d}/(2^d-1)$, so $8s+1$ bits suffice. [pcc:unverified]

Split $2s$ into two power-of-two radices of comparable size as in the linked transform. For each factor the first stage passes $2s$ words to the middle stage. The middle stage combines them pointwise and starts the inverse transform on that result. There are $2s$ words each for this inverse pass, the recovered coefficients and the carry chain. All these words fit $8s+1$ bits. A transform vertex sees $O(\sqrt{s})$ words since the 32 factor slots are a constant. [pcc:unverified]

| Per identity, before counting both ends | Bit allowance |
|:---|---:|
| Up to 32 digit arrays and their copies to first stages | $64s^2$ |
| Up to four comparisons per operand, digit and two state bits | $128s(d+2)$ |
| 32 forward arrays plus the last three arrays | $35\cdot 2s(8s+1)$ |

Use a separate source vertex per digit, with copies to each consuming slice. Assign the free digit and range checks to one occurrence of a shared variable. Prefix bits can be fixed locally and the sign uses one comparison. At most 129 identities touch any one source, so even with copies $P=O(s^{3/2})=o(n)$. The table sums to less than $2048s^2$. Thus $U\le2\cdot129\cdot2048\cdot16n\le2^{24}n$. All local arithmetic and descriptions take polynomial time. [pcc:unverified]

### From counts to total work

Take $\epsilon=1/7$. Each count, including network construction and refusals, costs $O(p^{1/7}\operatorname{polylog}p)$ uniformly. This statement uses the ordinary label-prefix contract. It does not require the weighted extension in #8367. The argument combines the following previous steps. [pcc:unverified]

- [Coverage and selection](../p61_polynomial_labels_20261215/REPORT.md#the-model-and-the-exact-collision-identity) use 14 independent polynomial evaluations at any 14 distinct labels. In the raw second moment of the signed seven-subset sum multiplicities, identical signed subsets contribute $O(h^7)$. All other sign patterns together cost $O(h^{14}/r)$, since averaging the free signs leaves at least one nonzero coefficient of a uniform nonidentity point. The accepted law has bounded density and forces injectivity and $b=\Omega(h)$ lifting labels by the clipping cutoff. At most $O(h^6)$ signed subsets sum to zero by fixing six points. Every remaining subset admits a legal ordering. Cauchy–Schwarz thus bounds the expected reciprocal of support by $O(h^{-7}+1/r)$. [pcc:unverified]
- The expected setup cost is $O(h\operatorname{polylog}p)$ including rejected seeds, sorting and lifts. A block needs $b+1$ hits, so uniform draws cost $O(h)$ in expectation since $r=\Theta(p)$. Charge an empty-prefix count on every affine draw, and one child count per bit on hits. Decode, check the chords and sum, and assemble the sparse row. This is $O(h\log p)$ expected counts. [pcc:unverified]
- The [sparse dependency argument](../p61_interval_m7_20261215/REPORT.md#a-sparse-dependency-without-a-full-rank-hypothesis) gives expected $O(h^2)$ field operations, including retries and direct verification on the original matrix. It uses $r\ge4(b+1)+1$ eventually. Choices depend on the points and independent coins, with the generating coefficients hidden. A zero denominator has probability $1/r$ even after selection, giving a block multiplier $r/(r-1)$. Include random generation, field operations, row handling and a final check on the original curve. Small exceptional fields can be handled by finite enumeration. [pcc:unverified]

With polynomial-cost indexed memory the resulting expectation is $O(p^{2/7}\operatorname{polylog}p)$, within $O(p^{1/3})$ since the exponent gap is $1/21$. No constant computed below makes this a practical running-time estimate. [pcc:unverified]

## Which branch actually runs at P-61?

Fix $C=2^{24}$, $K_0=2^{33}$ and the least $D$ above. The [exact schedule](budget.csv) gives $D=470$ and $\lfloor\log_2\log_2 K_D\rfloor=1690$ by the recurrence $\log_2 K_j=20+12\log_2 K_{j-1}$. The guard $g(K_D)P\le Cn$ fails at 61 bits already from $g(K_0)=2^{208}$, $P\ge1$ and $Cn=1,023,410,176$. Compare with saturation at $Cn+1$ to avoid creating enormous integers. This is a sufficient schedule and says nothing about other parameter choices. [pcc:unverified]

For this finite exception specify a full scan of all $W=(2h)^7$ ordered signed words, rejecting bad lifts, chords, prefixes and sums. At $h=1003$, $W=130712313323533837463936$. One policy saves the first witness during the count. The second uses a count-only interface, always rescanning the full domain for each of 77 child calls on a hit. Both charge an initial full count on every affine draw. Neither scans on the identity. [pcc:unverified]

The [#8366 ledger](../p61_polynomial_labels_20261215/bounds.csv) bounds expected rows, draws and total prefix-interface calls by 510, 6,886 and 46,105 separately, including retries. In a first block the support $S$ is at most $\binom{2b+6}7$, since each signed multiset has only one sum, even with repeats. Expected affine draws conditional on the seed are at least

$$\frac{(r-1)(b+1)}{S}\ge f(b)=\frac{(r-1)(b+1)}{\binom{2b+6}7}
=2520(r-1)\prod_{0\le j\le6,\ j\ne2}(2b+j)^{-1}.$$

The product is decreasing and convex by differentiation. Jensen gives $\mathbb E f(b)\ge f(509)>5124$ because $\mathbb E b\le509$. The second policy costs at least $f(b)+77(b+1)$ scans in conditional expectation. The clipping rule requires $464\le b\le1003$. The minimum over those integers occurs at 491. The [integer verifier](budget.cpp) checks the entire range without assuming that a minimizing seed exists. Multiplying by $W$ gives the outward-rounded intervals in the chart. These are bounds on the two specified loops only. [pcc:unverified]

## Reproduction and limits

Run **sha256sum -c SHA256SUMS** and **./replay.sh** here with Bash, GNU utilities, recent Rust, g++ and GMP development headers. The script checks the three CSVs in optimized and checked builds. The budget verifier recomputes the three #8366 ceilings from the signed-subset moment and acceptance bounds. No S3 access is needed. [pcc:unverified]

- [Grouping](grouping.rs) checks all 433 colorings of five tiny multigraphs with two and three colors. The 1,218,916 padded assignments cover signed and zero values, isolated vertices, internal sums and exact first and second moments. [pcc:unverified]
- [Crossing](crossing.rs) checks all 4,096 block tuples and all 16,777,216 two-block inputs using separately summed payloads, with 64 direct two-block scans. The 4,096 signed two-by-two grids compare the combined result to direct summation. Dividing branches separately fails in 381 grids. [pcc:unverified]
- The schedule verifier checks the line and total bounds at grid sizes 2 through 4,096. These tests exercise identities. They do not instantiate the large recursion or prove its asymptotic rate. [pcc:unverified]

The combined proof is proposed for review. A cold comparison still requires the same public target, hardware and resources for both methods, with preprocessing, online work, failures and verification measured separately. We have no matched Pollard rho run, speed ratio or new PCC claim. [pcc:unverified]
