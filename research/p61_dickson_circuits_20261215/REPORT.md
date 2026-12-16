# How early can a P-61 dependence appear?

15 December 2026 · [PR #8392](https://github.com/isogeny-labs/crypto/pull/8392) · [Plan](PLAN.md) · [Draws](stopping.csv) · [Miss costs](pricing.csv) · [Checks](verified.csv) · [Replay](replay.sh) · [pcc:unverified]

**Proposed bound for review.** On the fixed public alphabet, even an observer who can revise every row choice needs **at least 5,233.22 draws on average** before the first possible linear dependence. At least **4,864.06** of those draws are misses on average. The chance of any dependence by draw 4,105 is at most 1%. These results use independent uniform draws with replacement and at most one row per draw. They need no statistical estimate of the hit rate. [pcc:unverified]

![The first four bars strengthen the same lower bound. The last prices a separate rule that always collects 487 hits. All labels round down.](stopping.png)

### Why this matters

The [previous study](../p61_dickson_yield_20261215/REPORT.md) considered rank after a fixed number of hits. An early stop might avoid much of that collection. Here we allow the earliest conceivable stop, charge misses and give the observer all witnesses for free. For the complete list A of [#8378](../p61_dickson_cover_20261215/REPORT.md), empty queries alone then require **at least 82.72 billion expected probes**. This is a lower bound for that list, in units of logical probes. [pcc:unverified]

A dependence need not pass subsequent checks. No curve computation, timed solve, matched Pollard rho comparison or asymptotic improvement is reported here. [pcc:unverified]

## One point may allow many choices

### Inputs and stopping rule

Use the [P-61 fixture](../p61_dickson_m7_20261127/REPORT.md) over $p=2^{61}-1$. Take ranks over the supplied prime order field $\mathbb F_r$, where $r=2305843010027268529$. Each independent draw is uniform on the $D=r-1$ nonidentity points. The 972 signed letters come in $b=486$ opposite pairs. Index the pairs by coordinates. A row is the net vector of a legal mixed seven-letter representation. [pcc:unverified]

The [coefficient census](../p61_dickson_coefficients_20261215/REPORT.md) gives the catalog of signed integer rows. Their $\ell_1$ norms belong to $\{1,3,5,7\}$ and pure sevens are excluded. Its size is $V=162661510119210228$. Each row has one endpoint. Different rows can have the same endpoint. Write $H$ for the number of points with at least one row. We use $0<H\le V<D$. A hit gives its whole menu of compatible rows. A miss has an empty menu. [pcc:unverified]

Let $T$ be the first prefix of draws admitting a nonempty dependent selection. Any subset of positions may be used. At most one row per position is allowed, even if its menu is large. Repeated draws have distinct positions. The observer can reconsider earlier choices after every draw. This is an existence test on the observed prefix, so $T$ is a stopping time. It is finite in mean since 487 hits suffice. [pcc:unverified]

### From menus to independent single rows

Compare one position with an artificial experiment. Of $D$ equally likely labels, $V$ each reveal one distinct catalog row and the rest reveal nothing. Fix all other menus. If they already allow dependence, success is certain in either experiment. Otherwise let $A$ be the set of rows whose availability here would suffice. This set depends only on the fixed other positions. [pcc:unverified]

A real draw succeeds with probability $|\mathrm{image}(A)|/D$. An artificial draw succeeds with probability $|A|/D$, at least as large. Replace the positions one at a time, each fresh and independent. For every prefix length, the probability of success can only rise. This argument compares events. It makes no assumption about the distribution of signs on real hits. [pcc:unverified]

## The planned check on 150 hits

### What to count

Every dependent selection contains a minimal dependent subset, called a circuit. Every circuit has size $2\le t\le487$, rank $t-1$ and a left null vector with every entry nonzero. No individual row is zero. Upper bound the number of ordered circuit tuples of size $t$ by $C_t$, allowing repeated rows. A particular tuple at $t$ specified positions requires one specified point or label at each. Union over tuples and positions to obtain the upper probability
$$U_X(m)=\min\left(1,\sum_{t=2}^{\min(m,487)}
\binom mt\frac{C_t}{X^t}\right).$$
Use $X=D$ for ordinary draws, $V$ for the sequence of active artificial labels, and any lower limit on $H$ for real hits. Conditional on a hit, the point is uniform over the image. These three prefix lengths have different units. [pcc:unverified]

### Results in real hits

The [plan](PLAN.md) asked whether a signed count could put the chance of any dependence by 150 real hits below 1%, assuming the central lower limit from [#8391](../p61_dickson_yield_20261215/limits.csv). The signed grid gives **at most nine in a trillion**. After using the exact pair count below, the bound falls to at most one in a trillion. The table gives the largest prefix at which each computed probability ceiling is at most 1%. [pcc:unverified]

| Assumed lower limit on $H$ | Support only | With signs |
|:---|---:|---:|
| 144,810,047,316,184,140 | 208 | 261 |
| 120,878,726,103,283,166 | 191 | 240 |

The first support limit uses the lower end of a central 99% confidence interval. Its one-sided error allowance is 0.005. The second uses a one-sided allowance of $2^{-32}$. Both rely on the independent fair-byte assumption of the earlier panel. These allowances concern inference on $H$. The table concerns fresh hits assuming that limit holds. No sample was added. [pcc:unverified]

[Prefix results](prefix.csv) · [Probability bounds](tails.csv) · [Selected count by size](sizes.csv). The pair refinement, artificial labels and two-block argument are subsequent deterministic refinements. [pcc:unverified]

## Counting the allowed sign patterns

Fix all occupied positions and their positive magnitudes in a tuple. Count signings by exposing independent fair signs. This device enumerates all signings equally. It only applies inside the catalog count. A coordinate column used by one row rules out a circuit because it would force a zero in every left null vector. Ignore empty columns. [pcc:unverified]

### Columns with two entries

View the $e$ degree-two columns as edges on $t$ row vertices. Keep parallel edges. Write $c$ for the number of connected components, including isolated vertices. A spanning forest has $t-c$ edges. Its columns are independent by peeling leaves. The null equations fix the ratio of any two null entries within a component. Each remaining edge requires a prescribed sign ratio and can be impossible even with that ratio. Thus at most $2^{t-c-e}$ of signings survive. On survival the rank so far is $t-c$. [pcc:unverified]

### A column with $d\ge3$ entries

If the columns so far have no full-support left null vector, discard the path. Otherwise choose one such vector using past columns only. A new column in their span must have zero dot product with it. This requires a sum of $d$ independently signed nonzero weights to vanish. The following bounds on its probability suffice. [pcc:unverified]

| Degree $d$ | 3 | 4 | 5 | 6 | 7 | At least 8 |
|:---|---:|---:|---:|---:|---:|---:|
| $q_d$ | $1/4$ | $3/8$ | $1/4$ | $5/16$ | $15/64$ | $35/128$ |

If two weights differ up to sign, their four signed sums are distinct. After all other signs are fixed at most one choice works, giving $1/4$. If all weights coincide up to sign, cancellation is impossible for odd $d$ because $r>d$. For even $d$ its probability is $\binom d{d/2}/2^d$, decreasing along even degrees. [pcc:unverified]

For $d=7$ with an unequal pair, the other five signs produce at least six distinct sums. Each new sign grows a nonfull sumset by at least one, since a proper nonempty subset of a prime field cannot equal a nontrivial translate. At least one of the 32 choices therefore misses the four possible offsets. At most 31 full signings work. Negation pairs successes, so at most 30 of 128 work. [pcc:unverified]

## Combining supports and signs

For $0<z\le1/2$ weight each rank increase after the forest stage by $z$. A column of degree $d\ge3$ contributes at most $q_d+(1-q_d)z$ in conditional expectation, counting discarded paths as zero. Iterate by conditioning. A circuit can have at most $c-1$ more increases. Its weight is at least $z^{c-1}$. The sign fraction is therefore bounded by
$$2^{t-c-e}z^{1-c}\prod_{d_j\ge3}(q_{d_j}+(1-q_{d_j})z).$$
Each nontrivial component on $l$ vertices has at most $7l/2\le7(l-1)$ edges. Thus $e\le7(t-c)$. Since $2z\le1$, replace the prefactor by $z^{1-t}f^e$ whenever $(2f)^7\ge2z$. We use $(z,f)=(1/2,1/2),(1/4,29/64),(1/8,27/64)$. [pcc:unverified]

### Configuration count

Set $w_0=1,w_1=0,w_2=f$ and $w_d=q_d+(1-q_d)z$ otherwise. For a support-only comparison use $z=1$ and every weight except $w_1$ equal to one. For $1\le s\le7$ let
$$c_s=2^s\left(\sum_{j\in\{1,3,5,7\}}\binom{j-1}{s-1}-[s=1]\right),
\qquad A(x)=\sum_s c_s x^s/s!,\quad B(y)=\sum_{d\ge0}w_d y^d/d!.$$
The composition count $c_s$ includes all signings on a specified support of size $s$. At fixed degrees, match the $m$ labeled incidences on the two sides in $m!$ ways. Each simple incidence matrix arises $\prod_i s_i!\prod_j d_j!$ times by permuting local labels. Adding nonsimple matchings only adds nonnegative weight. We apply the sign argument to simple matrices first. [pcc:unverified]

For each $t$ take the minimum over the four rules and $V^t$ of the integer upper bounds
$$\left\lfloor z^{1-t}\sum_m m!\,\big([x^m]A^t\big)\big([y^m]B^{486}\big)\right\rfloor.$$
For $t=2$ we subsequently use $C_2=2V+24b$. All two-row minors have magnitude at most 98, below $r$. Hence dependence means rational proportionality. A primitive direction of odd norm at least three allows only its two signs. A unit direction permits six rows, giving $6^2-2\cdot6=24$ extra ordered pairs per axis. [pcc:unverified]

## Extending the bound after the circuit count saturates

Only here do we use independent uniform catalog rows. These are the active labels in the artificial comparison. Define $F_d$ as the probability of dependence through $d$ such rows, and $u_d$ as an upper bound. Start with $u_0=0$. We already have $F_d\le U_V(d)$. [pcc:unverified]

### A one-step estimate

A $k$-dimensional subspace projects injectively onto some $k$ pivot coordinates. A nonzero catalog row in it must have nonzero projection. The projected norm can decrease and change parity, but a pure seven is still impossible. All small coordinates stay distinct in the field. Define
$$P_h(k)=\sum_{i=1}^h 2^i\binom ki\binom hi-[h=7]\,2k,\qquad h\in\{6,7\}.$$
This counts nonzero integral vectors of norm at most $h$ with the indicated exclusion. Hence the subspace contains at most $P_7(k)$ catalog rows, as in the [earlier projection bound](../p61_dickson_yield_20261215/REPORT.md). On survival through $d$ positions the next row lands in the span with probability at most $a_d=\min(1,P_7(d)/V)$. This yields $F_{d+1}\le u_d+(1-u_d)a_d$. [pcc:unverified]

### A second estimate using two coordinate blocks

Split the coordinates into two fixed halves of 243. Let $a,c$ be the two projected ranks after $d$ rows. Suppose these rows are independent. In the left block choose $a$ independent columns and extend them to a full set $J$ of $d$ pivots. This takes $d-a$ right columns. The right columns outside $J$ still have rank at least $c-(d-a)$. [pcc:unverified]

Partition the catalog rows in the span according to whether they are supported entirely in $J$. [pcc:unverified]

- If a row extends outside $J$, its injective projection has norm at most six. There are at most $P_6(d)$ such rows.
- The subspace of the span supported in $J$ has dimension at most $d-(c-(d-a))=2d-a-c$. It therefore contains at most $P_7(2d-a-c)$ rows.

The second estimate is useful when both projected ranks are large. It avoids treating all $d$ pivot coordinates as free for rows of projected norm seven. [pcc:unverified]

## Bounding the projected ranks without a selection bias

### A lower comparison process

Run a chain $R_d$ starting at zero. At rank $j$ it stays with probability
$$b_j=\min(1,P_7(243+j)/V)$$
and otherwise rises by one. For either projection, a stall requires a new row inside the preimage of its current projected span. That subspace has dimension $243+j$. The true stall probability at rank $j$ is therefore at most $b_j$, given the entire past. Each projected rank stochastically dominates $R_d$. At equal ranks use the same uniform step to couple the increases. A strictly larger rank cannot fall behind in one step. [pcc:unverified]

### Applying the comparison

The increase $F_{d+1}-F_d$ is the expectation of the preceding one-step failure probability times the indicator of prior independence. We have a nonnegative bound for that product even if we drop the indicator. This is why **unconditional** projected ranks suffice. No independence of the two projections is required. [pcc:unverified]

The function $P_7$ is increasing and discretely convex by the binomial formula. Consequently
$$P_7(2d-a-c)\le\tfrac12\left(P_7(2d-2a)+P_7(2d-2c)\right).$$
Both terms decrease as the corresponding rank rises. The expected new failure probability, including prior survival, is at most
$$L_d=\frac{P_6(d)+\mathbb E P_7(2d-2R_d)}{V}.$$
Use all three bounds at once, with the trivial cap at 487 active labels. [pcc:unverified]

$$u_{d+1}=\min\{U_V(d+1),\ u_d+(1-u_d)a_d,\ u_d+L_d\}.$$

| Bound on active labels | Last prefix at most 1% | Mean at least |
|:---|---:|---:|
| Circuit count | 275 | 278.62 |
| Also use the span | 275 | 304.85 |
| Also use both blocks | 295 | 369.16 |

[Sequence of bounds](bounds.csv) · [Initial count](virtual.csv). The last column sums the survival floors from 0 through 486. The artificial labels are a comparison process. They cannot be identified with real hits when several rows share a point. [pcc:unverified]

## Charging misses at the earliest possible stop

Let $J_n$ be the number of active artificial labels in $n$ draws. Then $J_n$ is binomial with parameters $n,V/D$, independent of the active row sequence. Use $u_j=1$ for $j\ge487$. The comparison gives
$$\Pr(T\le n)\le\mathbb E u_{J_n},\qquad
\mathbb E T\ge \frac D V\sum_{j=0}^{486}(1-u_j).$$
Indeed the gaps between active labels, including the wait for the first, have mean $D/V$ and are independent of the active sequence. The sum bounds the mean number of active labels until artificial dependence. The real process takes at least as long in stochastic order. [pcc:unverified]

For real misses $M$, reaching draw $i$ depends only on the first $i-1$ draws. Summing over $i$ gives
$$\mathbb E M=(1-H/D)\mathbb E T\ \ge\ (1-V/D)\mathbb E T.$$
The conditional mean real hit count is at least 328.65 using the central support lower limit, or 274.34 using the stronger confidence level, by multiplying the draw floor by $H/D$. [pcc:unverified]

| Calculation | Last draw at most 1% | Last below 50% | Mean draw floor | Mean miss floor |
|:---|---:|---:|---:|---:|
| Raw union | 1,885 | 1,907 | 1,906.16 | 1,771.69 |
| Active labels | 3,438 | 3,944 | 3,949.76 | 3,671.13 |
| Add span | 3,586 | 4,292 | 4,321.47 | 4,016.62 |
| Add both blocks | 4,105 | 5,265 | 5,233.22 | 4,864.06 |

The [computed ceiling](mixture.csv) rises from 0.009993968 at draw 4,105 to 0.010039823 at 4,106, rounded up. A crossing only ends this guarantee. It gives no lower bound on the chance of success. [pcc:unverified]

For the same complete-list price on every draw, even making all hits free can save at most $V/D<7.0544\%$ of expected probe work at a fixed nonanticipating stopping rule. Changing the stopping rule is a separate issue. This comparison assumes each reached miss must pay the full list price. [pcc:unverified]

## Where the work goes

Apply the [costs of #8378](../p61_dickson_cover_20261215/cost.csv) to the unrounded miss estimate, with conservative integer rounding. The table assumes each empty query must inspect that policy's full list and counts nothing for a hit. Probes are abstract list checks. The array sizes are prior model inputs and exclude overhead. [pcc:unverified]

| Policy | Probes per miss | Expected miss probes at least | Index bytes |
|:---|---:|---:|---:|
| Full list | 153,056,304 | 744,475,212,585 | 148,772,617,056 |
| A | 17,006,436 | 82,720,343,596 | 148,772,617,056 |
| Compact choice | 81,134,864 | 394,644,934,876 | 16,892,196,216 |
| Formal cover floor | 10,224,399 | 49,732,101,325 | — |

[Full prices](pricing.csv) · [Raw comparison](work.csv). The last row additionally assumes the earlier proposed lower bound for formal covers. It describes no particular implementation. In particular a method able to certify misses without this list, or to share work across queries, requires its own analysis. Correlated sampling, adaptive endpoints and taking several rows from one draw also change the problem. [pcc:unverified]

### What is still missing

The comparison gives the observer free access to all compatible rows and free tests for dependence. Finding that first dependence could require more work. It may also be unusable, for example when its target coefficient vanishes. This study charges neither the construction nor the lookup latency of an index. It reports no achieved speed. [pcc:unverified]

A one-target measurement would have to charge the initial construction and memory allocation separately, followed by all online queries, positive and negative certificates, witness checks, retained and rejected relations, matrix work, retries, target recovery and final verification. It needs a matched one-target Pollard rho measurement on the same public fixture. There is no complete measurement here. [pcc:unverified]

This finite calculation does not rule out a different method for the family. In particular it supplies no proof of a cube-root algorithm and no general lower bound on prime-field index calculus. [pcc:unverified]

## Independent calculations and controls

### Large counts

[The integer program](counts.cpp) clears denominators. With $F=\sum_j W_jy^j/j!$ the scaled column series, $F'-F$ has degree at most seven because $W_j$ is constant from eight on. For $P_{i,n}=n![y^n]F^i$, differentiation yields
$$P_{i,n+1}=i\left(P_{i,n}+\sum_{j=0}^{\min(7,n)}
\binom nj(W_{j+1}-W_j)P_{i-1,n-j}\right).$$
The code checks this against ordinary multiplication for six columns through degree 50. [Independent Rust calculations](cross.rs) enumerate row compositions, power the column polynomial by squaring and apply transposed row shifts. All 1,944 values before flooring and capping agreed modulo both 1,000,000,007 and 1,000,000,009. Matching residues check arithmetic without proving equality of large integers. [pcc:unverified]

[The prefix calculation](prefix.cpp) rounds $C_t/X^t$ upward in units of $2^{-4096}$. Starting with these coefficients as forward differences, add the next entry to each entry in ascending order. Pascal's identity gives the desired binomial sums. Clipping at one is safe because all operations here are nonnegative additions. Direct binomial sums check the transition indices. [pcc:unverified]

[The mixture calculation](mixture.rs) rounds upper probabilities and chain masses upward on a $10^{-18}$ grid. Apply the operator $f(j)\mapsto(1-V/D)f(j)+(V/D)f(j+1)$ repeatedly, absorbing at 487. A downward calculation brackets only the numerical mixture of the input upper bounds. The [independent integer check](verify.cpp) propagates masses over denominator $V^d$, checks the rounded estimates and computes all 135 reported binomial mixtures directly. It verifies both sides of each threshold. [pcc:unverified]

### Controls over the field of 17 elements

- [Signs](controls.csv) cover 1,320,597 signed matrices including the ternary rectangles and targeted cases. Dropping $z^{1-c}$ from the half-weight bound failed on 349 patterns.
- [Menu replacement](menus.csv) checks all 7,776 maps of five labels to six endpoints and every hybrid of three draws. Of 23,328 replacements, 21,168 strictly increased the probability.
- [Subspace enumeration](spaces.csv) checks the two parts of the pivot argument separately against all 1,400 catalog rows in dimension four and all 99,472 subspaces. The total incidence at each rank also agrees with the symmetry count. [pcc:unverified]

## Reading and reproducing the result

### Related work and limits of transfer

[Darling, Penrose, Wade and Zabell (2014)](https://doi.org/10.1214/EJP.v19-2458), equation 2.6, section 2.3 and Lemma 5.1, study the first moment and the core of sparse random binary matrices. The singleton obstruction transfers directly. A binary requirement for even column counts does not apply over this odd prime field. [pcc:unverified]

[Coja-Oghlan and coauthors (2024)](https://doi.org/10.1017/S096354832400021X), [Theorem 1.1](https://arxiv.org/abs/2112.14090), give a full-rank condition for a random sparse matrix model. Their asymptotic hypotheses do not give the finite probability at 486 columns used here. [Maples, Lemmas 2.2 and 2.4](https://arxiv.org/abs/1012.2372) give related subspace and concentration estimates. The sign inequalities above follow directly by conditioning in the finite catalog. [pcc:unverified]

The [earlier dependence study](../p61_early_dependency_20261215/REPORT.md) counts covered tuples under its own sampling assumptions. This report addresses the fixed alphabet and allows hindsight. Its most important additional step is replacing a many-to-one menu by separate artificial labels one position at a time. Projected-rank estimates may then be used without assuming any uniform rule for choosing a real witness. [pcc:unverified]

### Offline replay

Use the study directory with the sibling files in [sources.sha256](sources.sha256). With Bash, GNU tools, Rust 2021, a C++20 compiler and GMP installed, run the following commands.

~~~sh
sha256sum -c SHA256SUMS
./replay.sh
~~~

Both optimized and checked builds run locally. The large count receives 2 GiB of address space and 600 seconds per build. The replay checks [digests](large.sha256) for the temporary big integers and residues and compares all smaller outputs byte for byte. The short option **--small** reuses the initial active-label curve, skipping generation of the large integers and prefix tables. It still runs the modular, sign, menu, subspace, chain and binomial checks. No network or S3 access is needed. [pcc:unverified]

The reference calculation used Debian 13 on a Xeon Platinum 8573C with a four-CPU quota, 16 GiB of memory, Rust 1.100.1, g++ 14.2.0 and GMP 6.3.0. The [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]
