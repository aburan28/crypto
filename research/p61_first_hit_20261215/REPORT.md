# Stopping at the first hit on P-61

15 December 2026 · [PR #8363](https://github.com/isogeny-labs/crypto/pull/8363) · [Exact ledger](ledger.csv) · [Replay](replay.sh) · [Checksums](SHA256SUMS)

**Two ways to share random points.** Keeping the same anchors and stopping each scan at the first hit adds at most half a test per retained row in expectation over direct sampling. Keeping the unfinished rows instead and streaming fresh anchors preserves each row's entire sequence of tests in distribution. The latter result includes input-dependent test prices. Both statements are about the finite probability model below. Neither gives a measured speed ratio. [pcc:unverified]

![The two policies keep opposite sides of the batch. Reusing anchors introduces a small stopping bias. Streaming fresh anchors preserves each row's marginal law.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector diagram](pipeline.svg)

## Expected costs on the weighted interval

Use the same distribution of accepted models as [#8362](../p61_batch_rank_20261215/REPORT.md), including its block retries. All comparisons in this table are conditional on the earlier interval and collision estimates. A point means a newly sampled uniform group element. Each test of a difference requires a separate group subtraction. Each ceiling bounds a mean and does not cap an individual run. [pcc:unverified]

| Method | New random points | Membership tests | Prefix calls |
|---|---:|---:|---:|
| Direct | 55,463,294 | 55,463,294 | 55,478,624 |
| Scan all 7,447 anchors | 15,114 | 57,093,968 | 57,109,298 |
| Stop at the first hit | 15,114 | 55,463,404 | 55,478,734 |
| Stream fresh anchors | 1,657,861 | 55,463,294 | 55,478,624 |

Stopping early with the fixed pool saves between **789,275 and 1,630,674 expected tests** over the complete scan. It uses at most **110 extra expected tests** over direct sampling. These comparisons follow from coupled draws, so they do not require subtracting two upper bounds. Streaming cuts mean random points by at least **96.984%** against direct sampling and leaves its mean test count unchanged. The two point ceilings alone cannot rank the actual point counts of the shared policies. [pcc:unverified]

## Setup and independence

In a finite additive group let $S$ be the nonempty support of the membership test, $\delta$ its density and $q=1-\delta$. In the application a hit is a nonzero target with a legal seven-sum witness. Fix the model and the required number $n$ of rows before sampling. Every new group point is independent uniform, repeats included. A draw at the identity still counts. A deterministic support check may reject the identity immediately. Direct sampling draws until it has $n$ hits and has mean $n/\delta$ tests. [pcc:unverified]

We call a reusable shift an anchor and the point on the other side of the test a leaf. The two policies retain at most one edge for each leaf, using a difference $Y-X$ between a leaf $Y$ and an anchor $X$. No decisions use the hidden coefficients. Conditional on the point transcript and all anchor coefficients, the retained second coefficients are independent uniform shifts of distinct leaf coefficients. Repeated **values** are allowed because their sample indices are distinct. Thus [the dependency and retry argument](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) still applies even if many rows finish on the same anchor. It does not require full rank of the matrix of witnesses. [pcc:unverified]

## Stream fresh anchors to unfinished rows

Sample $n$ leaves $Y_i$ once. At step $j$ draw one new $X_j$ and test every unfinished leaf against it. Retire all matches, keeping their witnesses. This requires one list of at most $n$ active leaves and one current anchor. An anchor can miss every unfinished row. Such steps still cost one draw and all tests of active rows. [pcc:unverified]

For any fixed $i$, conditional on $Y_i$, the sequence $(Y_i-X_j)_{j\ge1}$ is independent uniform. Its first successful index $\tau_i$ is geometric with mean $1/\delta$. The stopped sequence has exactly the law of one direct row, including failed inputs, successful input and order. Consequently

$$\mathbb E\sum_i\tau_i=n/\delta.$$

The same equality of expectations holds for a sum of per-row cost functions of each stopped sequence with matching local randomness. For example, some negative tests may be more expensive than others. This reasoning does not imply that the rows are independent, that shared cache effects cancel or that matrix costs have the same law. [pcc:unverified]

Let $U_j$ be the fraction covered by the first $j$ sets $S+X_\ell$ and $T=\max_i\tau_i$ the number of anchors. Conditional on these sets, leaves are independent. Since every fixed point remains uncovered with probability $q^j$, Jensen gives

$$\Pr(T\le j)=\mathbb E[U_j^n]\ge(1-q^j)^n.$$

The right side is the distribution function for a maximum of independent geometric waits. For $0<q<1$, each such wait is the ceiling of an exponential of rate $-\log q$. The expected maximum before taking ceilings is $H_n/(-\log q)$, where $H_n=\sum_{i=1}^n1/i$. This follows by integrating the exponential maximum's tail and substituting $u=1-q^t$, which gives the integral of $(1-u^n)/(1-u)$ divided by $-\log q$. Thus

$$\mathbb E[n+T]\le n+1+H_n/\delta.$$

For $\delta=1$, $T=1$ directly. No density estimate is needed to run this policy. The marginal identity explains the limit of what this scheduling change can achieve. It reduces the cost of generating inputs but leaves the expected work of any unchanged per-row evaluator intact. [pcc:unverified]

## Keep the same anchors and stop scanning early

Draw $K$ independent anchors once per block. For each fresh leaf, visit them in index order up to the first hit, or all $K$ on a miss. The pool is never filtered or reordered using prior results. Stop at $n$ successful leaves. The success indicator is unchanged from a complete scan. In particular the random point count is the same on a common draw sequence. [pcc:unverified]

Write $u_j$ for the fraction left uncovered by the first $j$ sets $B_i=S+X_i$, $u_0=1$, and $C=1-u_K$. Conditional on the pool the mean number of tests on a fresh leaf is $\sum_{j=0}^{K-1} u_j$. Dividing by $C$ gives the expected cost up to and including a success, by conditioning on the first trial and restarting after a miss. Define the excess over direct sampling per retained row,

$$\Delta=\mathbb E\left[\frac{\sum_{j=0}^{K-1}u_j}{C}\right]-\frac1\delta.$$

**Proposed sharp bound.** For $K=1$ the excess is zero. For $K\ge2$,

$$0\le\Delta\le\min\left\{\frac12,(K-1)q^{K-1}\right\}.$$

The lower inequality is strict for $0<\delta<1$. A ratio of unconditional means would spuriously give zero excess. [pcc:unverified]

### Lower bound

Condition on the first $j$ anchors. The conditional mean of $C$ is $1-q^{K-j}u_j$. Jensen for the reciprocal, followed by Jensen for the convex map $v\mapsto v/(1-q^{K-j}v)$, gives

$$\mathbb E[u_j/C]\ge\mathbb E\left[\frac{u_j}{1-q^{K-j}u_j}\right]\ge\frac{q^j}{1-q^K}.$$

Sum over $j$. If the support is proper and nonempty, there is a translate distinct from it. With positive probability all anchors coincide, and with positive probability two different translates occur. Thus $C$ varies and Jensen is strict already at $j=0$ for $K\ge2$. [pcc:unverified]

### Upper bound by removing one anchor

Let $v_i=u_{i-1}-u_i$ be newly covered mass, $b_i$ the union mass excluding anchor $i$, and $w_i=C-b_i$ its unique mass. For $K\ge2$ every $b_i\ge\delta$. Conditional on all other anchors, $\mathbb E[v_i]=\delta u_{i-1}$ with the prefix fixed. Since $\sum_i v_i=C$, subtracting the term with denominator $b_i$ whose mean is zero gives

$$\Delta=\sum_i\mathbb E\left[(v_i/\delta-u_{i-1})\frac{w_i}{b_i C}\right].$$

Individual summands can be negative. Average the order by exchangeability. For a fixed collection of sets, use probability measure on their union normalized to one. Write $d=\delta/C$, $a_i=w_i/C$, and $a=\sum_i a_i$. The multiplicity $m$ of a uniform point in the union satisfies $\Pr(m=1)=a$ and $\mathbb E m=Kd\le a+K(1-a)$. If $d=1$, every unique portion is zero. Otherwise,

$$\sum_i\frac{a_i}{1-a_i}\le\frac{a}{1-d}\le\frac{K}{K-1}.$$

Let $P$ be the union preceding $i$ and use $|\,\cdot\,|$ for mass in the original group. Then $v_i/\delta-u_{i-1}=|P|-|P\cap B_i|/\delta\le |P\setminus B_i|$. A point outside $B_i$ with multiplicity $m$ is covered before $i$ with probability $m/(m+1)$. For $m=1$ that is $1/2$. Otherwise it is at most $(K-1)/K$ because $m\le K-1$. The order average of $|P\setminus B_i|/C$ is therefore at most

$$\frac{1-d}{2}+\frac{(1-a)(K-2)}{2K}.$$

Multiply by $a_i/(1-a_i)$, sum and use the preceding inequalities. The result is at most $a/2+(1-a)(K-2)/(2(K-1))\le1/2$. Using only the bound $(K-1)/K$ on the order probability instead gives $a(K-1)/K$. Finally $\mathbb E a\le\sum_i\mathbb E w_i/\delta=Kq^{K-1}$. This proves both ceilings. [pcc:unverified]

**Sharpness.** For singleton support in a group of size $R$, only uniquely occupied positions contribute to the removal formula. Their $v_i=\delta$, so contributions are nonnegative. On distinct anchors the sum in that formula equals $1/2$. Thus for fixed $K\ge2$ and $R\ge K$, $\Delta\ge\frac12\prod_{j=1}^{K-1}(1-j/R)$, approaching $1/2$. For $K=2$ the singleton excess is exactly $(1-1/R)/2$. The formula after removing an anchor is an identity in expectation. Its value for a given pool need not be that pool's conditional excess. [pcc:unverified]

### Saving against the complete scan

Condition on the unordered pool with labeled copies and the fresh leaf sequence through the last success. This stopping event does not use the order. On a successful leaf with $m\ge1$ matching positions, their locations in a random order are a uniform $m$-subset. By exchangeability of its $m+1$ gaps the mean first location is $(K+1)/(m+1)$. This saves between $(K-1)/2$ and $K-1$ tests per success. Reusing one order throughout is valid by linearity. A miss saves nothing. [pcc:unverified]

## Applying the bounds and charging the difference work

Use $c=r/(r-1)$, $A=c\mathbb E[n/\delta]$ and $D=c\mathbb E n$ as in the [parent ledger](../p61_batch_rank_20261215/ledger.csv). Here $r=2305843010027268529$. We use $809998<A\le55463294$ and $D<219$. The [linear rule](../p61_chord_support_20261215/REPORT.md) requires $420+13(f-420)>0$ on an even signed count $f$, hence $388\le f\le840$ and $196\le n=f/2+2\le422$. Acceptance is nondecreasing in $f$, so it cannot decrease the mean. The [signed mean estimate](../p61_interval_m7_20261215/ledger.csv) has error below $10^{-4}$, giving $D\ge212-1/20000$. The fixed pool has $K=7447$. Its excess over direct sampling is at most $D/2$ tests, and the saving over the full scan is between $(K-1)D/2$ and $(K-1)D$. These are expectations over retries, including new anchors for each new block. [pcc:unverified]

For streaming, $H_n/n$ is decreasing. With $P$ the mean number of random points, $P\le D+c+(H_{196}/196)A$. Hence $P/A\le0.030160$. The [arithmetic check](ledger.rs) rounds each harmonic summand upward in units of $10^{-12}$. The ratio uses the **same** $A$ on both sides, even if the actual support is much better than the coverage estimate. [pcc:unverified]

Give one fresh point price $\lambda$, one membership test price one, and the added subtraction and bookkeeping per test price $\eta\ge0$. For the fixed pool a sufficient condition for reducing this partial expected cost is

$$\lambda>0.000138+1.019152\,\eta.$$

Indeed the exact sufficient threshold using our ceilings is $(D/2+\eta(A+D/2))/(A-15114)$, largest at the lower endpoint of $A$ and upper endpoint of $D$. For streaming it suffices that $\eta<0.969840\,\lambda$. That condition also holds in common absolute units with arbitrary additive per-row testing costs, since those costs cancel in expectation. The fixed pool does not have the same marginal guarantee. These conditions require actual prices to assess a machine. [pcc:unverified]

The ledger retains the parent setup ceiling of 5,882 expected lift tests and up to 70 additional prefix queries per retained row. It allows a membership test for each identity difference. Charge all subtractions, witnesses, the expected quadratic sparse dependency work, retries and final verification as in [#8357](../p61_interval_m7_20261215/REPORT.md). Neither policy provides the missing fast finite membership procedure or changes the conditional exponent. [pcc:unverified]

## Checks and scope

Run `sha256sum -c SHA256SUMS` and `./replay.sh` using Bash, GNU utilities and recent Rust. The replay pins the prior ledger and checks three outputs with overflow checks in both builds. [pcc:unverified]

- [Fixed pool](reuse.rs) · [CSV](reuse.csv). All nonempty supports at cyclic orders 2 through 9 and $K=1,\ldots,4$ gave 641,748 tuples after fixing one translation. Direct visit counts and the removal identity agreed in aggregate, including 343,628 tuples with repeats. Negative individual terms occurred, which rules out assuming pointwise positivity.
- [Streaming](stream.rs) · [CSV](stream.csv). All nonempty supports at orders 2 through 7 with one to four leaves gave 1,005,095 nonempty states. A recurrence over unfinished leaves agreed with inclusion-exclusion using reciprocal union sizes. Both constant and variable prices $1+((Y-X)\bmod R)$ matched the direct means. The maximum-wait comparison passed 3,936 checks at heights one through four.

For context, [Shapley, RAND P-295, formula (13)](https://www.rand.org/content/dam/rand/pubs/papers/2021/P295.pdf#page=9) gives the permutation weights for a marginal contribution. Only elementary ordering probabilities are needed here. No novelty, PCC certification, complete P-61 timing or comparison against matched rho is claimed. [pcc:unverified]
