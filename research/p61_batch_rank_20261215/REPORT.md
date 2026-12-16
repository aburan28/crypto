# What shared differences save on P-61

15 December 2026 · [PR #8362](https://github.com/isogeny-labs/crypto/pull/8362) · [Exact ledger](ledger.csv) · [Replay](replay.sh) · [Checksums](SHA256SUMS)

**Result under the coverage assumptions of [#8359](../p61_chord_support_20261215/REPORT.md).** For the same random interval model, reusing 7,447 points gives at most **15,114 expected random points** for one target, including fresh blocks. Direct sampling needs at least **809,998**. This is a factor above 53 in the means of one resource. Testing all the differences still costs up to **57,093,968 expected membership tests**. The second half of this report asks how far explicit equality lists can share that work. The result gives no wall time or matched comparison. [pcc:unverified]

![Each retained edge uses a new point on one side. All trials, including failures, pay for the full set of tests.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector diagram](pipeline.svg)

## Reusing a set of points

Fix an accepted model. Write $S$ for its nonzero targets with legal seven-sum representations in a group of prime order $r$. Let $\delta=|S|/r>0$. The [parent block](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) needs $n=b+1$ rows for $b$ columns. All random points here are independent uniform draws from the whole group, allowing the identity and repeats. Pay for $K\ge1$ points $X_i$ once per block. On each trial draw one new $Y$, test every $Y-X_i$ for membership in $S$, and keep one successful index if any, using only group data. Only that index needs witness recovery and replay. A new block uses new anchors. [pcc:unverified]

**Why the retained coefficients work.** In the parent model each sampled point carries an independent uniform second coefficient conditional on its point value. Keep all coefficients hidden from the choice of edges, witnesses and matrix dependency. The retained edge differences of these coefficients remain independent uniform conditional on the point transcript. Even after fixing all anchor coefficients, subtracting one fixed value from each distinct fresh coefficient is a bijection. Distinct indices matter, even if two point values coincide. A cycle instead forces a signed sum to vanish. This is independence of the incidence rows on the samples. The matrix of seven-sum representations may have arbitrary rank. The parent dependency method therefore still gives a denominator retry probability $1/r$. [pcc:unverified]

**Coverage without independent-edge assumptions.** For fixed anchors set $L(y)=\#\{i:y-X_i\in S\}$ and $\sigma=\Pr_y(L(y)>0)$. Its mean over $y$ is $K\delta$. Cauchy–Schwarz and then averaging over anchors give

$$\frac{1}{\sigma}\le\frac{\mathbb E_y L(y)^2}{(K\delta)^2},
\qquad \mathbb E_X\frac{1}{\sigma}\le
\frac{K\delta+K(K-1)\delta^2}{(K\delta)^2}
=1+\frac{\delta^{-1}-1}{K}.$$

The cross term uses two independent anchors at fixed $y$. Reuse makes unconditional trials dependent. Conditional on the anchors they are independent with common success probability $\sigma$, so the mean number of trials is $n/\sigma$. This handles even severely overlapping translates and requires no advance estimate of $\delta$ for the trials. [pcc:unverified]

## Finite accounting on the weighted interval

Write $c=r/(r-1)$, $A=c\,\mathbb E[n/\delta]$ and $D=c\,\mathbb E[n]$ over the same accepted models. Direct sampling costs $A$ random points. Weighting by the retry factor is valid since every new block on the same model has the same distribution. Let $P_K$ and $T_K$ denote mean random points and mean pair tests. Then

$$P_K\le cK+D+(A-D)/K,\qquad T_K=K(P_K-cK)\le A+(K-1)D.$$

There is also a matching lower comparison. The union bound $\sigma\le K\delta$ gives $T_K\ge A$. **Testing the whole batch cannot reduce the mean number of membership tests.** Early exits would require separate accounting. [pcc:unverified]

The [linear rule](../p61_chord_support_20261215/weights.csv) gives $A\le55463294$ under its signed collision estimate. For $D$, set $h=420$, $x=f-h$, $n=f/2+2$ and $q=(1+13x/h)_+$. The extra column at zero lifts on this curve. Pointwise $xq\le x+13x^2/h$, including where the weight is clipped. The [moment inputs](../p61_interval_m7_20261215/ledger.csv) give $\mathbb E x<10^{-4}$, $\mathbb E x^2<421$, and the mean weight exceeds $0.9999$. Consequently

$$D<c\left(212+\frac{10^{-4}+13\cdot421/420}{2\cdot0.9999}\right)<219.$$

There are at most $\binom{2b+6}{7}$ signed multisets. Hence $n/\delta\ge r(b+1)/\binom{2b+6}{7}$. Cancelling $2b+2$ in the denominator leaves a positive constant times six reciprocal affine factors. This decreasing function is convex by log-convexity. Jensen and $\mathbb E b<218$ give $A\ge219r/\binom{442}{7}>809998$. This lower bound applies to the direct sampler with the same stopping rule. [pcc:unverified]

| Shared points per block | Random points | Pair tests | Prefix calls |
|---|---:|---:|---:|
| 2 | 27,731,759 | 55,463,513 | 55,478,843 |
| 64 | 866,894 | 55,477,091 | 55,492,421 |
| 7,447 | 15,114 | 57,093,968 | 57,109,298 |

All entries are ceilings on expectations. The last choice minimizes the unrounded point upper bound over positive integers by consecutive differences. Prefix calls allow one per test and 70 extra per retained row in [the exact prefix reduction](../p61_interval_m7_20261215/REPORT.md#exact-search-from-counts-including-a-refusal). A direct group test for the identity can skip a call. [pcc:unverified]

### When could the exchange pay?

As a sensitivity check give a random point price $\lambda$ in units of one fixed-price membership test. If a difference costs an additional $\eta$ units, a sufficient condition for beating the direct **two-resource** cost is

$$\lambda\left((1-1/K)(A-D)-cK\right)>(K-1)D+\eta(A+(K-1)D).$$

This follows by subtracting $\lambda P_K+(1+\eta)T_K$ from $(1+\lambda)A$. For $K=64$ and $\eta=0$, $\lambda>0.017310$ suffices using the conservative bounds. Actual differences require work and the equal test price assumption needs evidence. The comparison excludes variable witness, matrix and verification costs. [pcc:unverified]

For a complete ledger also retain the proposed 5,882 expected lift tests at setup, one group subtraction and one support decision per pair, $O(K)$ extra group storage, at most $D$ expected witness recoveries and replays, and the parent's sparse dependency, block replay and final check. There are at most $\mathbb E[c n^2]\le422D$ row-squared units for an expected $O(n^2)$ dependency routine per block, before accounting for the constant in that bound. The cited formal counter's [finite cost](../p61_interval_cost_20261215/REPORT.md) remains prohibitive. Choosing $K$ bounded as the field grows retains the conditional asymptotic estimate. This change alone gives no improvement to the exponent. [pcc:unverified]

## Can explicit equality lists find the edges cheaply?

Here is a separate lower bound for the **fixed** P-61 block with $n=203$ and $r=2305843010027268529$. It has no dependence on the geometric estimate. The [earlier table bound](../p61_split_cost_20261215/REPORT.md) constrained the list chosen for a draw. Here the tests may depend on all previous equality answers, span many draws and share both lists. The only feedback about the hidden draws is equality of affine forms. This restriction is essential. [pcc:unverified]

Identify the group abstractly with the additive field $\mathbb F_r$. A hidden vector of $d\ge n$ independent uniform samples is given to an equality oracle. A query asks if an affine form vanishes. A procedure must obtain positive tests whose linear parts span rank $n$ almost surely. A repeated query can be cached. Stop at the first time this rank is obtained. Let $B$ be the number of negatives and $T$ the number of tests, so $T\ge B+n$. Any independent random choices can be fixed for the proof. [pcc:unverified]

**Proposed transform bound.** For $0<z<1$ and $F(z)=(1+z+\cdots+z^{r-1})/r$,

$$\mathbb E z^B\ \le\ F(z)^n.$$

The inequality is tight for equality queries. Testing each of $n$ coordinates against the possible values in order, explicitly testing the last remaining value too, gives independent uniform counts of negatives on $0,\ldots,r-1$. The transform inequality alone does not assert stochastic dominance. [pcc:unverified]

### Proof by polynomial degrees

At a terminal transcript $i$ with $m_i$ negative answers, the surviving set $S_i$ lies in an affine flat of dimension $d-n$ cut out by its positives. Choose affine coordinates on the flat and extend the coordinate forms to the ambient space. The product $P_i$ of its negative test forms is nonzero everywhere on $S_i$. Order the leaves lexicographically, placing a positive answer first. A later leaf's product vanishes on every earlier leaf by their first differing answer. The precise adaptive test at that point agrees because their earlier transcripts agree. [pcc:unverified]

1. On $S_i$ greedily take a basis of restricted monomials in graded lexicographic order. They span all functions by polynomial interpolation. Their exponent set $D_i$ is closed under decreasing coordinates. Indeed a skipped monomial is a combination of earlier ones, and multiplying that relation shows every multiple will also be skipped. Exponents are below $r$ by $x^r=x$. Thus $|D_i|=|S_i|$.
2. Multiply the basis elements by $P_i$ using the extended coordinates. The resulting functions over all leaves are independent by the triangular vanishing above and invertibility on their own leaf. Their assigned degree bounds are $m_i+|\alpha|$, $\alpha\in D_i$.
3. The number assigned degree at most $j$ cannot exceed the number of reduced ambient monomials of degree at most $j$, by dimension. Reduction modulo $x^r-x$ never raises the degree. Multiply each cumulative inequality by $(1-z)z^j$ and sum over $j\ge0$ to obtain

$$\sum_i z^{m_i}\sum_{\alpha\in D_i}z^{|\alpha|}\le(r F(z))^d.$$

In the uniform exponent box of dimension $d-n$, the indicator of $D_i$ and $z^{|\alpha|}$ are both decreasing. Their covariance is nonnegative. In one coordinate this follows by averaging the product of the two differences at independent inputs. Induct on coordinates by conditioning and observing that conditional means stay decreasing. Thus the inner sum is at least $|S_i| F(z)^{d-n}$. Divide by $r^d F(z)^{d-n}$ to obtain the claim. [pcc:unverified]

The argument also covers adding fresh samples as needed. Truncate the binary decision tree at any finite depth and use only its successful leaves. For fixed independent coins the finite tree uses only finitely many variables. The same inequality bounds the expectation with a success-by-depth indicator. Average over the coins and let the depth grow by monotone convergence. [pcc:unverified]

### Expected item counts despite variable stopping times

Taking the limit of $(1-\mathbb E z^B)/(1-z)$ at one gives $\mathbb E T\ge n(r+1)/2$. A bound on the mean number of tests alone cannot lower-bound the mean square root by taking square roots of both sides. Instead let $U$ be the sum of $n$ independent uniforms on $1,\ldots,r$. Then $\mathbb E e^{-tT}\le\mathbb E e^{-tU}$ for $t>0$. Integrate using

$$\sqrt{x}=\frac{1}{2\sqrt{\pi}}\int_0^\infty(1-e^{-tx})t^{-3/2}\,dt$$

and nonnegativity to get $\mathbb E\sqrt T\ge\mathbb E\sqrt U$. For $a>0$,

$$\sqrt x\ge\frac{3x}{2\sqrt a}-\frac{x^2}{2a^{3/2}}$$

by factoring the gap as $\sqrt a\,y(y-1)^2(y+2)/2$ with $y=\sqrt{x/a}$. Taking $a=\mathbb E[U^2]/\mathbb E U$ gives $\mathbb E\sqrt U\ge(\mathbb E U)^{3/2}/\sqrt{\mathbb E[U^2]}$. [pcc:unverified]

Charge one item per explicit affine form in two lists, including initial items and replacements. Permit all distinct cross-comparisons for free. With $s$ items, $T\le s^2/4$, so using $\operatorname{Var} U=n(r^2-1)/12$ gives

$$\mathbb E s\ge 2\mathbb E\sqrt U\ge
\sqrt{\frac{6n^2(r+1)^2}{3n(r+1)+r-1}}.$$

If all pairs are available, $T\le s^2/2$ instead. The [integer ledger](ledger.rs) relaxes $r-1$ to $r+1$ in the denominator. A different unit is an exact subset test for an affine difference. If this test reports a miss or a matching value in a known set of size at most $H$, it can be simulated with at most $H$ affine equalities, giving at least $n(r+1)/(2H)$ expected subset tests when their positive differences include $n$ independent labels. For the fixed interval use [the signed capacity](../p61_split_cost_20261215/REPORT.md) $H=348768274955584$. [pcc:unverified]

| Model for acquiring 203 independent labels | Expected cost, rounded down |
|---|---:|
| Two explicit lists with all cross-comparisons free | 30,571,842,493 items |
| One list with all pair comparisons free | 21,617,557,140 items |
| Membership with matching value as sole feedback | 671,056 subset tests |

These are separate models. Tags from coordinates, partial matches, other arithmetic predicates or feedback on failed tests may invalidate the argument. A complete method could also avoid the stated rank requirement. The support test count in the first part is an upper bound for a different, random base. It cannot be divided by this table to obtain a speed ratio. [pcc:unverified]

## Checks and sources

Run `sha256sum -c SHA256SUMS` and `./replay.sh` with Bash, GNU utilities and Rust supporting integer square roots. The script verifies the two parent CSV digests before comparing optimized and checked outputs. Both builds check overflow. [pcc:unverified]

- [Coverage check](coverage.rs) · [Results](coverage.csv). For every nonempty symmetric support excluding zero at odd orders 3 through 13 and $K=1,\ldots,4$, translate the last anchor to zero. All 210,932 normalized tuples passed, including 85,944 with repeats. Three differences of four independent marks have $r^3$ equally frequent outputs on a star and only $r^2$ on a triangle.
- [Tree check](trees.rs) · [Results](trees.csv). Optimize over all affine hyperplanes on the displayed fields. Cache the surviving set and the common kernel of the positive linear parts. Dependent tests have known answers, and impossible positives waste a test. Optimize mean negatives and each transform separately over all remaining tests, including forced independent positives. For $z=a/b$ the CSV stores the maximum total over inputs multiplied by $b^{r^d-1}$ for exact integers. Across 1,473 states and 8,968 choices the optima matched the uniform sums at all three arguments.
- [Hhan, §3 and Theorem 3.4](https://arxiv.org/pdf/2402.11269#page=8) uses informative affine collisions and compression for multiple independent instances. The proof here counts negative answers up to a prescribed rank, allowing unused dimensions. [Kaarelson v2, §9](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) explains the coordinate distinction. An [earlier batching study](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/prime_target_batch_20261116_v95b/PROOF_AND_REVIEW.md) also distinguishes reusable work from residual pair costs. No novelty or PCC claim is made.

The unresolved cost is an actual batch evaluator using the supplied coordinates, including work on empty instances. No complete timed P-61 target or matched rho measurement was obtained. [pcc:unverified]
