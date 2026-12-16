# How much can early stopping save at P-61?

15 December 2026 · [PR #8374](https://github.com/isogeny-labs/crypto/pull/8374) · [Bounds](bounds.csv) · [Missing columns](absent.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Question.** With $b$ labels, $b+1$ successful lookups guarantee linearly dependent rows. How much earlier could the first dependency occur if we could recognize it for free, even revising which row to take for each hit?

**Proposed result.** Minimized over catalogs of signed rows of norm at most seven fixed before sampling, the expected setup plus sampling cost is $\Theta(r^{7/13})$ items. Charge one item for each entry and each independent uniform draw, including misses. Each entry covers at most two of the $r$ draws and at most one row is credited per draw. The proof allows arbitrary dimension and multiple choices per key. The lower bound excludes a cube-root cost in this model, leaving implicit methods outside its scope. [pcc:unverified]

![Bounds on the expected number of hits saved in one block, for three full catalogs under the support-weighted seed law. Endpoints are rounded outwards.](savings.png)

[Vector chart](savings.svg) · [Catalog and seed law](../p61_seven_table_20261215/REPORT.md) · [Three-run index](../p61_exact_replay_20261215/REPORT.md)

| Labels | Formal entries | Expected hits at least | Expected draws at least |
|:---|---:|---:|---:|
| 42 | 2,974,096,502 | 42.7561 | 16,574,615,677 |
| 43 | 3,504,090,081 | 43.7548 | 14,396,303,363 |
| 47 | 6,515,057,421 | 47.7496 | 8,449,900,665 |

These finite bounds use the full catalogs on the public synthetic P-61 fixture, $p=2^{61}-1$. At 42 labels, with one mandatory full replay, even free detection can reduce the previous expected item count by less than **0.419%**. A dependency can fail the subsequent recovery check. These are analytic bounds. No P-61 solution, wall time or matched speedup is claimed. [pcc:unverified]

## Counting tuples that can contain a dependency

Let $r>14$ be prime. A catalog entry is a nonzero integer row of $\ell_1$ norm at most seven, identified with its negative. Each row has a single associated key covering at most two of the $r$ possible draws. Several distinct rows may cover the same key. Deduplicate identical rows up to sign. The catalog has $M\ge1$ entries and is fixed before the independent uniform draws. At most one row may be credited per draw. The dimension and the key assignment are arbitrary. [pcc:unverified]

Even if all choices are postponed, a dependence over $\mathbb F_r$ has a nonempty subset whose relation coefficients are all nonzero. Every coordinate present in that subset occurs in at least two different row positions. Otherwise its lone nonzero integer in $[-7,7]$ survives modulo $r$ and cannot cancel. Repeated selections of the same row in different draws are allowed. Call a tuple **covered** if every coordinate it uses occurs in at least two row positions of that tuple. A dependent sequence contains a covered subtuple. The whole sequence may have singleton coordinates. A covered tuple can be independent. [pcc:unverified]

### A bound by reading the rows in both directions

Write $C_k$ for the number of ordered covered $k$-tuples drawn from the catalog, including repeats. Then

$$C_k\le\big[\sqrt M\,(56k)^{7/2}\big]^k.$$

**Proof.** Fix a representative of each row. In increasing coordinate order, emit a signed coordinate index once per unit of its coefficient magnitude and pad on the right with zeros to seven symbols. This encoding is injective. Use a predictor that mixes two probability distributions equally at every symbol. [pcc:unverified]

1. Use the conditional law of a uniformly selected catalog row given the symbols so far in this row. On impossible prefixes any distribution will do. Write $p$ for the actual symbol's probability under this rule. The product over the seven positions of a catalog row is $1/M$.
2. Use the uniform law on the padding symbol and both signs of every coordinate present in earlier **complete rows**. The alphabet has at most $14(k-1)+1\le14k$ symbols.

Write $Q(w)$ for the resulting probability of the string of a tuple $w$. Reverse the order of the rows only, keeping all seven symbols inside every row in their original order. For a covered tuple each token is available to the second rule in at least one direction. Use its probability $\ge1/(28k)$ in that direction and $\ge p/2$ from the first rule in the other direction. Padding is always available. Multiplying these inequalities gives [pcc:unverified]

$$Q(w)Q(w^{\rm rev})\ge[M(56k)^7]^{-k}.$$

By arithmetic–geometric mean, the sum of the square roots of these products over the covered tuples is at most one, since reversal permutes the set and the probability mass of all encoded strings is at most one. This proves the count. It requires no independent-coordinate model for a row. [pcc:unverified]

## The item exponent with retrospective choices

Let $T$ be the earliest draw at which any choice of at most one eligible row per draw could have produced a dependency, including any subset of the hits. A hit is a draw covered by a catalog key. There is no charge here for discovering the best choices. Giving that ability away strengthens a lower bound. [pcc:unverified]

Set $h=M^{1/7}$, $K=\lceil h/64\rceil$ and $n=\lfloor r/(2048h^6)\rfloor$. The expected number of hits among $n$ draws is at most $2nM/r$. By Markov's inequality the probability of $K$ or more hits is at most $1/16$. [pcc:unverified]

For a dependency using $2\le k<K$ draw positions, select those positions and a covered tuple in their chronological order. For every fixed tuple, simultaneous compatibility has probability at most $(2/r)^k$ by independence of draws, including when keys repeat. The union bound at this size is at most

$$\binom nk C_k(2/r)^k\le
\left[\frac{2\mathrm e n\sqrt M\,56^{7/2} k^{5/2}}r\right]^k
\le (1/6)^k.$$

Indeed $k<h/64$, so the bracket is at most $2\mathrm e\,56^{7/2}/(2048\cdot64^{5/2})<1/6$. The sum starting at two is at most $1/30$. A single nonzero row cannot give a dependence. Thus [pcc:unverified]

$$\Pr(T\le n)\le1/16+1/30<1/10,\qquad
\mathbb E T\ge(n+1)\Pr(T>n)>\frac{9r}{20480 M^{6/7}}.$$

This also covers $n=0$ or $K\le2$. A catalog charged at least one item per entry and one per draw therefore costs $\Omega(r^{7/13})$ in expectation. If $M\ge r^{7/13}$ setup alone suffices. Otherwise the draw bound suffices. The proof holds conditional on any fixed catalog, hence also for randomized setup independent of the subsequent draws. [pcc:unverified]

### Sharpness in this model

The [full-table upper bound of #8370](../p61_seven_table_20261215/REPORT.md#remaining-costs-and-limits) takes $b=\Theta(r^{1/13})$ labels and $M=\Theta(b^7)$ signed classes. Requiring $b+1$ hits is already sufficient for a dependence, and the support-weighted acceptance law gives expected $O(M+br/M)$ visits including restarts. This is $O(r^{7/13})$. The lower and upper bounds agree in these units. Since $r=\Theta(p)$ on the supplied prime-order family, the exponent is strictly larger than $1/3$. [pcc:unverified]

This argument does not apply to a newly generated catalog after seeing the draw, more than one row from the same draw, dependent samples, or an implicit counting method with no per-entry charge. It does not prove a general lower bound on index calculus. [pcc:unverified]

## A stronger finite bound for irrevocable choices

At P-61 use $r=2305843010027268529$ as supplied. For this section each of $s$ distinct keys covers exactly two draws and key pairs are disjoint. Exclude pure sevenfold rows, as in [#8370](../p61_seven_table_20261215/REPORT.md#counting-possible-table-entries). Choose an eligible row at its hit, without revising it later. A rule may also skip a hit forever. We now count hits whether used or skipped. [pcc:unverified]

After $d$ hits without a dependency the retained span has dimension at most $d$. Project onto independent pivot columns of this span and pad with zeros to length $d$ if necessary. Projection is injective on it, and hence on the nonzero classes modulo global sign. The representatives in the projected coordinates still have integer norm at most seven, since reduction modulo $r>14$ does not confuse two entries in $[-7,7]$. Projection can change parity. There are at most

$$V(d)=\sum_{i=1}^{\min(7,d)}2^{i-1}\binom di\binom7i-d$$

possible classes. Choose $i$ nonzero positions, choose positive magnitudes of sum at most seven by partial sums in $1,\ldots,7$, and choose relative signs. Subtract the $d$ pure sevens. Any row projecting to a pure seven would already have all its mass on that coordinate. [pcc:unverified]

The next key is uniform on $s$ possibilities. At most $V(d)$ can supply a row in the retained span, since a row identifies at most one key. This is true even with multiple choices per key. If $\tau$ is the first hit index producing a dependence, its survival probabilities give

$$\mathbb E\tau\ge H(s)=\sum_{k\ge0}\prod_{i=0}^{k-1}\left(1-V(i)/s\right)_+.$$

With prices $w$ per stored key and $v$ per draw, setup and sampling therefore cost at least $F(s)=ws+vrH(s)/(2s)$ in expectation. Each next draw hits with probability $2s/r$ given the past. A compulsory full replay costs at least another $s$ items, so set $w=2$ at unit prices. [pcc:unverified]

### Checking all possible support sizes

The [search](pivot.cpp) computes the smallest integer floor of $F$ over positive integer $s$. On an interval with midpoint integer $u$, set $z=u/s$ and $G(z)=H(u/z)$. Each survival product is convex and nonincreasing in $z>0$. Before its first zero the second derivative is a sum of nonnegative terms. The derivative then jumps up to zero or joins it continuously. Use the right tangent at one, writing $B=-G'_+(1)\ge0$. Since $1/z\ge2-z$,

$$F(s)\ge wu(2-z)+\frac{vrz}{2u}\,[G(1)+B(1-z)].$$

This lower expression is concave, so its minimum occurs at an endpoint. Prune intervals whose endpoint bounds already reach the best integer floor, otherwise split and recurse. The $ws$ term excludes the tail above 32 billion. Exact rational arithmetic gives floors **12,780,908,067** at $w=v=1$ and **17,662,240,995** at $w=2,v=1$. These are minima of a relaxation, with no claim that a catalog attains them. [pcc:unverified]

## The full catalog over small auxiliary fields

Now specialize to all $M=M_b$ classes on $b$ labels of odd norm at most seven, excluding pure sevens, with the [seed law of #8370](../p61_seven_table_20261215/REPORT.md#paying-for-losses). For the moment take $k\le b$ independent uniform **formal** rows and form the integer matrix $X$. Later we couple these rows to actual hits, accounting for invalid classes and repeated keys. [pcc:unverified]

### Counting null vectors

For an auxiliary prime $q$ and $y\in\mathbb F_q^b$, let $h_q(y)$ count formal classes orthogonal to $y$ modulo $q$. If $X$ has rank $a$ over that field, its right and left kernels have sizes $q^{b-a}$ and $q^{k-a}$. Summing the right-kernel indicators, multiplying by $q^{k-b}$ and counting nonzero left-kernel vectors modulo scalar gives the expected number of left-kernel lines

$$J_q(k)=\frac{q^{-b}\sum_y(qh_q(y)/M)^k-1}{q-1}.$$

At $k=0$ the powers equal one. Rank loss entails at least one line. Thus $J_q$ upper bounds its probability. No independence between different auxiliary fields is assumed. [pcc:unverified]

Use [parity](parity.cpp) for $q=2$ and [signed residue enumeration](dual.cpp) for $q=3,5,7$. The number of orthogonal rows is unchanged by permuting coordinates or changing any coordinate sign. For odd $q$ enumerate histograms of the absolute representatives $0,\ldots,(q-1)/2$ with multinomial weight times $2^{\#\mathrm{nonzero}}$. A dynamic program tracks norm through seven and dot product modulo $q$, adding one coordinate at a time. Sum the odd-norm zero residues, remove both signs of each orthogonal pure seven and divide by two. At $q=7$ **all** pure sevens are removed. [pcc:unverified]

### Transfer to the supplied order

If $X$ has full row rank modulo an auxiliary prime but loses rank modulo $r$, at least one integer $k$-minor is nonzero and every such minor is divisible by $r$. Cauchy–Binet gives $\det(XX^T)\ge r^2$. Let $Z$ be the squared length of a uniform formal row. For any global orientation the row's second moment matrix is $(\mathbb E Z/b)I$ by coordinate permutation and sign symmetry. Expanding the square of a minor leaves only equal permutations, by independence of rows and the zero mixed moments. Hence

$$\mathbb E\det(XX^T)=\binom bk k!(\mathbb E Z/b)^k.$$

Markov's inequality gives one upper bound for the large determinant event. Hadamard gives another because the determinant is at most the product of squared row lengths. Put

$$D_k=\min\left\{\binom bk k!(\mathbb E Z/b)^k/r^2,
\inf_{a\in\mathbb Z_{\ge0}}(\mathbb E Z^a)^k/r^{2a}\right\}.$$

The second sequence is log-convex by Cauchy–Schwarz. Its first nondecrease finds the minimum, or the bound is zero if $37^k<r^2$ since $Z\le37$. The formal failure probability is at most $D_k+\min_{q\in\{2,3,5,7\}}J_q(k)$. [pcc:unverified]

## From formal rows to actual hits

Sample $b$ distinct lifting abscissae uniformly without replacement, giving each an independent fair orientation. Evaluate the $M$ formal classes on these points. Drop zeros and identify equal values up to sign. The $s$ surviving keys include the $b$ distinct label keys, so $s\ge b$. As in [#8370](../p61_seven_table_20261215/REPORT.md#counting-possible-table-entries), every surviving key admits a legal witness. Its row may differ from an initial proposal, but belongs to that key's formal preimage. [pcc:unverified]

A zero or a collision with specified sign gives a nontrivial equation in the oriented labels. Conditional on the other labels, one with nonzero coefficient is uniform on $r-2b+1$ choices. Counting singles and twice the unordered pairs gives $\mathbb E_{\rm raw}(M-s)\le M^2/(r-2b+1)$. Accept a seed with probability $s/M$. This weights toward larger support, so by nonnegativity of the variance [pcc:unverified]

$$\mathbb E_{\rm acc}(1-s/M)=1-\frac{\mathbb E_{\rm raw}(s^2)}{M\mathbb E_{\rm raw}s}
\le 1-\mathbb E_{\rm raw}s/M\le\epsilon,\qquad \epsilon=\frac M{r-2b+1}.$$

Given the table, successive hits are independent uniform keys. With one fixed representative per key, couple to independent uniform formal rows by matching probability $1/M$ on each of the $s$ representatives at each step. Allocate remaining mass to preserve both marginal laws. Over $k$ hits the chance of any mismatch averages at most $k\epsilon$. For retrospective selection match only keys having exactly one preimage. At least $2s-M$ keys qualify since each additional preimage costs an entry. On a match the legal row is forced, up to sign. The mismatch bound becomes $2k\epsilon$. [pcc:unverified]

Let $\tau$ now be the earliest hit prefix admitting a dependency with retrospective choices. This is a stopping time since existence depends only on the prefix, and $\tau\le b+1$. Summing survival probabilities gives the bound used in [the ledger](bounds.rs).

$$\mathbb E\tau\ge H=\sum_{k=0}^b\left(1-\min_q J_q(k)-D_k-2k\epsilon\right)_+.$$

### A lower bound on the saving

If $k\ge1$ formal rows collectively miss at least $d=b+1-k$ coordinates, they span dimension at most $k-1$. The probability $A_k$ of this event follows by inclusion-exclusion, taking $M_0=0$. Each prescribed set of $j$ missing coordinates leaves $M_{b-j}$ possible rows. The binomial inversion weights count a set of $t$ missing coordinates once for $t\ge d$ and zero times otherwise. [pcc:unverified]

$$A_k=\sum_{j=d}^b(-1)^{j-d}\binom{j-1}{d-1}\binom bj(M_{b-j}/M)^k,\qquad
\mathbb E(b+1-\tau)\ge\sum_{k=1}^b(A_k-2k\epsilon)_+.$$

For example, with 42 labels the saving lies in $[0.036576707904,0.243831176959]$ expected hits. The [independent recurrence](absent.cpp) counts support unions by tracking their size after each row. It agrees exactly for $b=1,\ldots,12,42,43,47$. The lower bound concerns the first dependency in one block, even if checking for it would be expensive. [pcc:unverified]

## Pricing draws and searches separately

Conditional on the accepted catalog, the mean draws through $\tau$ equal $r/(2s)$ times the conditional mean hits, by the independent trials identity for stopping times. Thus the unconditional mean is at least $Hr/(2M)$. Pay at least $M$ initial proposals, plus another $M$ for a compulsory full replay. These lower bounds omit rejected builds and block retries. [pcc:unverified]

- **42 labels with replay.** At least 22,522,808,681 items against the [fixed-hit mean](../p61_exact_replay_20261215/cost.csv) in $[22\,617\,330\,902,22\,617\,330\,928]$. The saving is at most 94,522,247 expected items with this seed law and replay requirement.
- **47 labels with resident witnesses.** At least 14,964,958,086 items against the [fixed-hit upper bound](../p61_seven_table_20261215/budget.csv) of 15,009,262,298. The possible reduction is below 0.296%. [pcc:unverified]

For the [three runs](../p61_exact_replay_20261215/space.csv) search every affine draw in fixed order until found, with no caching. Each fresh draw reaches run $j$ with probability at least $(r-1-2M_{<j})/r$, where $M_{<j}$ counts proposals in earlier runs. Reaching a draw depends only on the past. Thus the expected probes of run $j$ are at least $H(r-1-2M_{<j})/(2M)$. The zero probe cells for other catalogs mean inapplicable. [pcc:unverified]

Let $B,D,R$ be nonnegative prices per build entry, draw and replay entry. Charge $x_j$ per run probe and $y$ per prefix search. Compare the three runs with the [47-label prefix policy](../p61_bounded_replay_20261215/deadline.csv) at $10.7$ billion draws and capacity $2^{27}$. The prefix upper bound retains its original stopping rule, including retries. [pcc:unverified]

| Unit of work | Three runs, lower | Prefix, upper |
|:---|---:|---:|
| Build entries | 2,974,096,502 | 6,515,057,440 |
| Draws | 16,574,615,677 | 11,166,282,078 |
| Replay entries | 2,974,096,502 | 6,798,969,058 |
| Probes of run 1 | 16,574,615,677 | — |
| Probes of run 2 | 16,574,615,652 | — |
| Probes of run 3 | 16,574,615,640 | — |
| Prefix searches | — | 11,166,282,078 |

At $B=D=R=1$ the tighter joint prefix upper bound is 24,480,308,574 before search. Setting all search prices equal, **0.050769** or more per search suffices for the prefix policy to cost less in this comparison. This gives a sufficient threshold, which may exceed the actual crossover. The [earlier comparison](../p61_exact_replay_20261215/prices.csv) required $b+1$ hits. The pricing omits sorting, curve operations within each unit, witness reconstruction and checks, linear algebra, scalar recovery and final verification as separate costs. [pcc:unverified]

## Reproducing the checks

From this directory run **sha256sum -c SHA256SUMS** and **./replay.sh**. Keep the sibling directories for #8372 and #8373. The last program reads their deadline, space and cost CSV files at compile time. Use recent Rust, 64-bit g++ with C++20, GMP development headers, Bash and GNU utilities. The optimized and checked builds must reproduce all seven CSV files byte for byte. No network or object store is needed. To regenerate the figure and PDF use **./render.sh** with Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Checks that distinguish the models

- [Two-direction coding](coding.rs) covers 603 tuples, 485 satisfying the incidence condition. It checks 12,278 token products. Counting repeated tokens within one row as separate row occurrences would give 35 false positives. See [coding.csv](coding.csv).
- [Small menus](tiny.rs) enumerate 27,990 key sequences across three catalogs with six keys in dimension four over the field of order 17. Every one of 47,162 dependent lists passes the subset incidence check. So do 190 independent lists. The two integer rows $(4,3),(-3,2)$ have determinant 17, showing why integer rank alone can miss a dependency. In the pair menu at two hits the best fixed selection wins on 8 of 36 sequences and retrospective choice wins on 10. See [tiny.csv](tiny.csv). [pcc:unverified]
- [Pivot search](pivot.cpp) compares the survival sum at 1,000 support sizes, checks all intervals with endpoints from 1 through 96, and matches 18 exhaustive discrete minima. See [pivot.csv](pivot.csv) for the relaxation at twelve price pairs.
- [Binary counts and determinant bounds](parity.cpp) use direct minors on 9,712,011 small tuple and field cases. [Odd-prime counts](dual.cpp) compare direct counts of orthogonal rows and left-kernel lines in 14,569,413 tuple and field cases. See [parity.csv](parity.csv) and [dual.csv](dual.csv). [pcc:unverified]
- [Missing columns](absent.cpp) checks an independent recurrence at every prefix. [Final bounds](bounds.rs) combine the auxiliary fields at each of 135 prefix lengths across the three sizes. Columns ending in up12 and down12 are integer multiples of one trillionth rounded in the stated direction. The online hit column uses a fixed legal representative per key. The hindsight column allows retrospective choices. The program rejects inconsistent survival and saving bounds. [pcc:unverified]

These tests use integer rows and counts. The proof needs the independent sampling law, a fixed catalog and a charge per entry. A method that answers without visiting those entries would require a separate analysis. [pcc:unverified]
