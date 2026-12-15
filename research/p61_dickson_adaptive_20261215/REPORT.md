# Can an adaptive table reach a cube-root budget?

15 December 2026 · [PR #8395](https://github.com/isogeny-labs/crypto/pull/8395) · [Plan](PLAN.md) · [Prices](cost.csv) · [Rank checks](jumps.csv) · [Replay](replay.sh) · [pcc:unverified]

**Proposed lower bound.** Let the table change for free before every independent draw. Charge just the largest number of records ever used plus all draws, including misses. With two explicit choices per record on the public P-61 fixture, reaching any possible linear dependence still costs **at least 1,773,365 items in expectation**. The chance of reaching one by 1,321,122 items is at most **43.59%**. [pcc:unverified]

![The fixed-table estimate comes from PR 8394. The other two allow a new table before every draw. These are analytic floors under different assumptions.](peak.png)

### What changes asymptotically

For $b$ of order $p^{1/7}$ and bounded choices per record, the proposed lower exponent is **$19/56$**, exceeding one third by $1/168$. This permits an observer to change its mind about earlier rows. With immediate commitment to at most one row per draw, we obtain the stronger **$5/14$** exponent. The second proof uses a condition on every subset of the projected coordinate axes. [pcc:unverified]

Both results require the eligible pairs for a position to be fixed before that draw. Later tables cannot add witnesses to a past position. The results concern one model of relation collection. They supply no measured time or general lower bound on prime-field index calculus. [pcc:unverified]

## What is chosen before a draw?

Use the [signed triples](../p61_dickson_multiplicity_20261215/bounds.csv) of [#8394](../p61_dickson_shared_20261215/REPORT.md). These are the signed integer vectors on $b$ axes with norm one or three, including cancellations. Their number is $A=4(b^3+2b)/3$. A label is one triple $x$ paired with one offset $v$, giving the row $x+v$ over the supplied prime order field of characteristic $r>14$. Every offered row must be nonzero. Offsets of even norm at most four ensure this. [pcc:unverified]

For the [public P-61 fixture](../p61_dickson_m7_20261127/REPORT.md), $p=2^{61}-1$, $b=486$, $A=153056304$, and the uniform nonidentity population has $D=r-1=2305843010027268528$ elements. For the family take $D=\Theta(p)$ and $b=\Theta(p^{1/7})$. [pcc:unverified]

### Rules for changing entries

1. Using all previous observations, choose a height $H_i$ and a table with at most $fH_i$ explicit offsets. Assign each label to at most one possible endpoint. The table, assignments and any coins used for them must be fixed before draw $i$.
2. Sample a fresh uniform endpoint independently with replacement. Reveal every available row at this endpoint. Save its menu permanently. A future table may use that information to change any entry for a future draw.
3. Stop at the first prefix admitting a nonempty dependent selection with at most one row per position. Any subset and any earlier choices can be revised. In the separate commitment model retain at most one row immediately, then allow arbitrary subsets of those retained rows. [pcc:unverified]

Write $T$ for the stopping position. Pay $X=T+\max_{i\le T}H_i$, with $X$ infinite on failure. Giving away changes, discovery and all dependence checks favors the observer. Allowing arbitrary assignments even relaxes the actual point constraints. The general lower bound applies to any more restricted assignments satisfying these rules. [pcc:unverified]

The unconditioned product-label comparison of #8394 would need a sequence of offsets independent of all the triples. The future table can depend on the present menu, so we instead bound one step given its entire past. [pcc:unverified]

## A potential that pays for simultaneous alternatives

Before success let $W$ span **all** revealed rows, including mutually exclusive alternatives in one menu. Write $d$ for its dimension. The last member of a first dependent selection lies in $W$. For a fixed offset the corresponding triple must lie in the affine space $W-v$. Projection to $d$ pivot coordinates is injective there. Count the entire projected integer ball, including even norms and zero. [pcc:unverified]

$$B(d)=\sum_{j=0}^3 2^j\binom dj\binom 3j
=\frac{(2d+1)(2d^2+2d+3)}3.$$

Set $a_d=\min(1,B(d)/A)$ for $d>0$, and $a_0=0$ since no zero row is offered. Given the past and the proposed table, let $h$ be the probability of first success on this draw. Let $p_k$ be the probability of no success and a rank increase of $k\ge1$. With $q_i=f A H_i/D$,
$$h\le q_i a_d,\qquad h+\sum_{k\ge1} k p_k\le q_i.$$
The first inequality counts labels in translates of $W$. The second uses at least one label for a successful position and at least $k$ different labels for a rank increase of $k$. These bounds allow an empty menu, repeated rows and arbitrarily many alternatives. The number $q_i$ can exceed one. [pcc:unverified]

### A rank jump cannot spend the same label twice

Use potential zero after success. Otherwise use
$$G_b=1,\qquad G_d=1+(1-a_d)G_{d+1}\quad(0\le d<b).$$
On the next page we show that the drops $y_d=G_d-G_{d+1}$ are nonnegative and nonincreasing. Thus $G_d-G_{d+k}\le k y_d$. At $d<b$ the expected decrease is at most
$$hG_d+(q_i-h)y_d\le q_i\{a_dG_d+(1-a_d)y_d\}=q_i.$$
At $d=b$ the decrease is at most $h\le q_i$. This step handles every size of menu, even when the observer can revise all earlier row selections. Endpoint assignments remain fixed for each past draw. [pcc:unverified]

## Why single rank increments suffice

Extend $a_j=1$ past $b$. The sequence of hazards is nondecreasing and log-concave. For $Q(d)=2d^2+2d+3$, the difference $Q(d)^2-Q(d-1)Q(d+1)=8d^2+8d-12$ is positive for $d\ge1$. The positive linear factor in $B$ is log-concave too. Multiplication, clipping at one and lowering the first entry to zero preserve the required inequalities. [pcc:unverified]

Let $J_d\ge1$ be the first success index for independent trials with probabilities $a_{d+1},a_{d+2},\ldots$. The last trials have probability one. Since $G_{d+1}$ is the mean number of these trials, summing over the possible success indices gives
$$a_d G_{d+1}=\mathbb E\left[\frac{a_d}{a_{d+J_d}}\right].$$
Indeed the factor $a_{d+j}$ in the mass at $j$ cancels its denominator. The ratio for fixed $j$ increases weakly with $d$ by log-concavity and decreases weakly with $j$. With common uniform coins $J_d$ decreases weakly as $d$ increases. Therefore $a_dG_{d+1}$ is nondecreasing and at most one. This proves the assertion for $y_d=1-a_dG_{d+1}$. [pcc:unverified]

### Direct finite check

The [Rust calculation](ledger.rs) minimizes the following expression over every legal jump at each step, using outward rounding. The [exact GMP calculation](exact.cpp) constructs the one-step value first and checks all 118,341 inequalities over a common denominator. [pcc:unverified]

$$G_d\le\frac{k+(1-a_d)G_{d+k}}{1+(k-1)a_d},\qquad 1\le k\le b-d.$$

The minimum occurs at $k=1$. Both methods give $G_0\ge132.891847285$ for P-61. The value agrees with the [one-span control](../p61_dickson_shared_20261215/exact.csv) for fixed offsets. Here it bounds the expected charge needed even when actual rows arrive in groups. It is not a count of observed hits. [pcc:unverified]

## A random peak needs a stopped cost argument

First suppose a capacity $M$ is paid in advance. Summing the potential inequality up to $T$ gives $G_0\le(f A M/D)\mathbb E T$. One may first stop at a finite horizon and then pass to the limit, since the potential is bounded. Thus $M+\mathbb E T\ge 2\sqrt{D G_0/(fA)}$. The entries may change within that capacity. [pcc:unverified]

With a random peak, a bound on the expected product alone cannot give the same answer. For example a cost equal to 100 with probability 0.01 and one otherwise has second moment above 100 but mean below two. [pcc:unverified]

### Truncate before exceeding a budget

For each real $x\ge0$, stop before any draw whose proposed height would make the running cost exceed $x$. This decision is possible before seeing the endpoint. Let $T'$ and $M'$ be the resulting number of draws and peak, both zero for an empty prefix. The full run and truncated run agree up to that stop. On $X\le x$ the potential falls by $G_0$ and on every other path its net decrease is nonnegative. Therefore
$$G_0\Pr(X\le x)\le\mathbb E\sum_{i\le T'}q_i
\le\frac{f A}D\mathbb E[T'M']
\le\frac{f A}{4D}\mathbb E\min(X,x)^2.$$
The last step uses the pathwise inequality $T'+M'\le\min(X,x)$. It is essential to truncate the cost on the right as well. [pcc:unverified]

### Convert all budgets to a mean

Put $L=2\sqrt{DG_0/(fA)}$ and $S(t)=\Pr(X>Lt)$. Integration of the truncated second moment gives
$$S(t)+\int_0^t 2uS(u)\,du\ge1.$$
Take $F(t)=e^{t^2}\int_t^\infty e^{-s^2}\,ds$ and $g(t)=-F'(t)=1-2tF(t)$. For $t>0$ bounding the Gaussian integrand by $(s/t)e^{-s^2}$ gives $F(t)\le1/(2t)$. Thus $g\ge0$ and $\int_t^\infty g=F(t)$. Multiply the inequality by $g$ and integrate. Exchange nonnegative integrals. The coefficient of $S(t)$ becomes $g(t)+2tF(t)=1$, so $\mathbb E X/L\ge F(0)=\sqrt{\pi}/2$. [pcc:unverified]

## Finite costs and the family exponent

For $C=\lfloor p^{1/3}\rfloor=1321122$, the budget inequality gives $\Pr(X\le C)\le\min(1,C^2/L^2)$. The mean floors are $\sqrt{\pi D G_0/(fA)}$ for a random peak and $L$ for a fixed prepaid capacity. [pcc:unverified]

| Choices $f$ | Pay actual peak | Prepay capacity | Probability by $C$, at most |
|---:|---:|---:|---:|
| 1 | 2,507,918 | 2,829,882 | 21.795% |
| 2 | 1,773,365 | 2,001,029 | 43.590% |
| 4 | 1,253,959 | 1,414,941 | 87.179% |
| 8 | 886,682 | 1,000,514 | 100% |
| 16 | 626,979 | 707,470 | 100% |

All [item counts](cost.csv) round down and probabilities round up. The last column permits resizing. With four choices the finite random-peak comparison to $C$ is inconclusive. The [prior fixed table](../p61_dickson_shared_20261215/price.csv) gives the stronger 2,384,555 floor at $f=2$ under its more restrictive hypothesis. Differences between lower bounds are not achieved savings. [pcc:unverified]

### Scaling before accounting for the table

Unroll the recurrence to get
$$G_0=\sum_{j=0}^b\prod_{d=0}^{j-1}(1-a_d).$$
For $m=\lfloor c b^{3/4}\rfloor$ and a small fixed $c>0$, $\sum_{d<m}a_d=O(m^4/b^3)$ and the sum can be kept below $1/2$ for large $b$. Each product through $m$ then exceeds $1/2$. Conversely $a_d\ge(d/b)^3$ for $d\le b$, so products decay at least as fast as $\exp(-[j(j-1)/2]^2/b^3)$. Comparison with the integral gives $G_0=\Theta(b^{3/4})$. [pcc:unverified]

Thus $\mathbb E X=\Omega(p^{19/56}/\sqrt f)$. For a bounded number of choices this exceeds the cube-root exponent. At any fixed multiple of the cube root, the budget upper probability is $O(f p^{-1/84})$. To escape this obstruction within the model would require $f=\Omega(p^{1/84})$, a necessary condition only. [pcc:unverified]

## What immediate row commitment changes

Now allow the current endpoint to offer any number of choices, but require the observer to retain at most one row irrevocably at that time. It may reject the whole menu for free apart from the draw. Dependence can use any subset of retained rows. This includes the case of a single available row per position. [pcc:unverified]

Write $W$ for the span of retained rows. Project the $b$ coordinate axes into the quotient by $W$. For a set $U$ of axes let $\rho(U)$ be its rank there. Initially $\rho(U)=|U|$. Call the state regular while
$$\rho(U)\ge |U|/3\qquad\text{for every subset }U.$$
This controls how often a fresh triple can land in a particular affine subspace of the quotient. We first construct a probability distribution on independent axes at a regular state. It is a counting device and imposes no distribution on the actual row choices. [pcc:unverified]

### Choosing independent axes

Take $l=\lfloor b/3\rfloor$, $z=l/b\ge1/4$ for $b\ge8$. There is a random independent set $I$ of exactly $l$ projected axes with inclusion probabilities $z$ and
$$\Pr(J\subset I)\le z^3\quad\text{for every three-element set }J.$$
This is a case of [Chekuri, Vondrák and Zenklusen, Theorem 1.1](https://arxiv.org/abs/0909.4348). For completeness use the following direct rounding argument. [pcc:unverified]

Start all coordinates at $z$. Maintain $0\le y_i\le1$, total $l$ and $y(U)\le\min(\rho(U),l)$ for every subset, writing $y(U)$ for the sum on $U$. Tight sets are closed under union and intersection by rank submodularity, which also holds for the rank truncated at $l$. In a maximal nested chain of tight sets, each successive difference has integer mass. If fractional coordinates remain, some difference contains two. No tight set separates them, since intersecting it with the upper member then adjoining the lower would refine the chain. [pcc:unverified]

Move mass between the two coordinates to either feasible extreme with probabilities preserving their means. Each step fixes a coordinate or adds a tight set. Old tight sets and integral coordinates persist. At termination the selected axes are independent. Each product of three coordinates is concave along the step, proving the inclusion bound by conditioning. [pcc:unverified]

## Protecting all subsets at once

The total deficit $\sum_{|J|=3}(z^3-\Pr(J\subset I))=\binom b3 z^3-\binom l3$ is at most $l^2/2$. Thus fewer than $l^2/z^3\le4b^2$ supports have inclusion probability below $z^3/2$. Call those supports exceptional. Including their signs and all $4b^2$ triples on fewer than three axes, at most $36b^2$ triples are exceptional. Their fraction is at most $27/b$. [pcc:unverified]

For a fixed affine subspace of dimension at most $k$ in the quotient, consider ordinary triples supported inside $I$. Because these axes are independent, their coefficient vectors are uniquely determined and lie in an affine space of dimension at most $k$ in the $I$ coordinates. Project injectively onto pivots. Their entries are $0,\pm1$ with at most three nonzeros, giving at most $\sum_{i=0}^3 2^i\binom ki\le3k^3$ possibilities for $k\ge1$, or one for $k=0$. Each ordinary triple is counted with probability at least $1/128$. Averaging and dividing by $A$ gives at most $288(k/b)^3$ for $k\ge1$ and $96/b^3$ at zero. [pcc:unverified]

### Union over the first failure

Truncate at total cost $n$. Every height is at most $n$ and there are at most $n$ draws. Put $\mu=fAn^2/D$ and $\alpha=\mu/b$. At a regular state union over the offsets before drawing. Until the first failure, the chance of retaining an exceptional triple anywhere is at most $27\alpha$. The chance of an ordinary row entering $W$ is at most $96\mu/b^3$ over the run. [pcc:unverified]

For a fixed $k$-set $U$, its rank can drop by only one per retained row, and only when the new row lies in $W+\mathrm{span}(U)$. For each proposed offset this requires the triple to enter a specified affine space in the quotient. Failing regularity on $U$ needs $h=\lfloor2k/3\rfloor+1$ drops. By successive conditioning, for $\alpha\le1/65536$ the total contribution at size $k$ before any other failure is at most
$$\binom bk\binom nh\left[\frac{fAn}D\,288(k/b)^3\right]^h
\le \left[e^5\,432^2\alpha^2(k/b)\right]^{k/3}.$$
Indeed $\binom nh\le(en/h)^h$ gives a bracket of at most $432e\alpha(k/b)^2<1$ before replacing $h$ by $2k/3$. [pcc:unverified]

## One row now or several choices later

For $\alpha\le1/65536$ the last series is bounded termwise by $(1/5)^k$. Its sum is at most $1/4$. Adding the exceptional and zero-dimensional terms keeps the total below $1/3$ for $b\ge8$. Take $n=\lfloor\sqrt{bD/(65536 fA)}\rfloor$. With probability at least $2/3$ the cost exceeds $n$. The immediate-commitment model therefore satisfies
$$\mathbb E X=\Omega\left(p^{5/14}/\sqrt f\right).$$
This is an asymptotic argument. The finite P-61 prices on page 6 remain the relevant guarantees at that size. [pcc:unverified]

### Why more than one alternative is delicate

A separate abstract example shows why the rank-drop proof cannot simply be applied to all alternatives simultaneously. Here the menu is built from one independent uniform triple $X_i$ per step. It does **not** require all options at that step to evaluate to the same curve point. It is a mathematical stress test for the proof. [pcc:unverified]

Start with $X_1$. At later positions the rows are $X_i-X_{i-1}+u_i$ where $u_i$ is a signed unit. Every offset has even norm at most four. Use $u_i=e_1$ at positions two through four. Then for each $j=1,\ldots,b-1$ offer a choice of $e_1$ or $e_{j+1}$, followed by a position using $-e_1$. The choices at the first position of each pair may be revised later. [pcc:unverified]

After $s$ pairs the sum through that prefix, choosing the second option for the index set $J$, is
$$X_{4+2s}+(3-|J|)e_1+\sum_{j\in J} e_{j+1}.$$
For a fixed three-element set $J$ the probability of a zero sum is $1/A$. Distinct sets require distinct final triples. Thus the probability that some such $J$ gives a zero sum is $\binom s3/A$. These sufficient events use independent final triples, so the probability of no such event through $s$ is at most $\exp(-\binom{s+1}4/A)$. A constant multiple of $b^{3/4}$ pairs already gives a probability bounded away from zero for large $b$. [pcc:unverified]

To compare like budgets in this abstract example, take $D=A$, height one and $f=2$. Each triple labels one outcome. In the previous union bound replace the height bound $n$ by one, so $\mu=2n$ for $n$ draws. The immediate-commitment bound stays below $1/3$ at this scale, while the two-choice event can exceed it. On the actual alphabet, the alternatives here differ by distinct axes and cannot be freely assigned to the same point. Whether endpoint consistency restores the stronger exponent for such choices remains open. [pcc:unverified]

## What the small checks detect

### Adaptive choices on 36 labels

[The finite program](tiny.rs) uses the 16 signed triples in two coordinates and ranks over the field of 37 elements. It constructs 480 actions of heights one and two, assigning labels in groups of one through four to allow simultaneous choices. Each action includes its entire assignment to the 36 outcomes. In the adaptive case an action may be chosen after the earlier observations and before the next draw. [pcc:unverified]

A single nonempty menu is recorded by its set of projective directions. Two nonempty menus with a common direction permit a dependence. Otherwise a third nonempty menu suffices. Exact optimization over the listed actions and these states gives the largest probability at each budget. Each branch is weighted by $1/36$ and stopped paths are padded with irrelevant draws. [pcc:unverified]

- [The results](tiny.csv) include 337,440 one-step potential checks. Adaptive choices strictly improve the best fixed action at budgets five through ten. At budget five the two numerators are 45,111,168 and 44,831,232 over 60,466,176.
- The clipped moment bound holds for a maximizing adaptive policy at every tested budget. If a row may be assigned **after** each draw, giving the same nonzero row the observed address twice makes dependence certain at cost three. This violates the bound. [pcc:unverified]

### Independent controls

[The discrete dual](dual.rs) uses $L^2=369/16$ in this control. For integer costs the constraints become $S_m+\sum_{j<m}c_j S_j\ge1$ where $S_j=\Pr(X>j)$ and $c_j=(2j+1)/L^2$. The program solves equalities for $m=0,\ldots,12$ and checks nonnegative weights $w_j+c_j\sum_{m>j} w_m=1$. Its [primal and dual sums](dual.csv) agree exactly. [pcc:unverified]

[Independent sets](matroid.csv) enumerate the rounding tree on five feasible nine-axis binary examples and reject two inadmissible examples. The [two-choice tests](alternatives.csv) check 17,080,704 local identities and 775,100 complete prefix cases for dimensions four through nine. These tests count zero-sum events, not all dependencies. [pcc:unverified]

## Reproduction and limits

### What to rerun

The [replay](replay.sh) builds the five Rust programs and the independent C++ exact check. It also reruns the earlier [affine control](../p61_dickson_shared_20261215/affine.rs). All local outputs are compared as exact bytes, under optimized and checked builds. From this directory with the [sibling files](sources.sha256) present, run

~~~sh
sha256sum -c SHA256SUMS
./replay.sh
~~~

Rust encloses $\pi$ by alternating sums for $\arctan(1/2)+\arctan(1/3)=\pi/4$. GMP uses Machin's identity with 5 and 239. Both endpoints give the same rounded prices in every case. The reference environment was Debian 13 on a Xeon Platinum 8573C with a four-CPU quota and 16 GiB of memory, Rust 1.100.1, g++ 14.2.0 and GMP 6.3.0. The script uses Bash and GNU core utilities. Each executable runs under a limit of at most 1 GiB and 180 seconds. No network or S3 is required. The [render script](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Context

[Kötzing and Krejca](https://doi.org/10.1016/j.tcs.2019.08.021) discuss first-hitting times under drift. The stopped-product and integral arguments here are given explicitly. For the projected rank calculation see [Edmonds](https://doi.org/10.1007/3-540-36478-1_2) and [Chekuri, Vondrák and Zenklusen](https://doi.org/10.1109/FOCS.2010.60), especially section 2 and Lemma 4.1 of the [preprint](https://arxiv.org/abs/0909.4348). Only the auxiliary linear matroid at a fixed state is rounded. [pcc:unverified]

### What remains unresolved

The table model does not include correlated draws, unpriced implicit offsets or new entries applied to past observations. A dependence can be useless for recovery. A one-target timing would need separately charged construction, actual updates, empty and successful queries, witness checking, collection, matrix work, retries and final verification, with a matched Pollard rho run. No such measurement or complete algorithm is supplied by these bounds. [pcc:unverified]
