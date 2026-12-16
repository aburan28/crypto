# Can a quadratic sign reject a seven-sum query?

15 December 2026 · [PR #8364](https://github.com/isogeny-labs/crypto/pull/8364) · [Exact fractions](bounds.csv) · [Toy examples](tiny.csv) · [Replay](replay.sh) · [Checksums](SHA256SUMS)

**Proposed result.** With probability at least **99.8688% over the accepted P-61 interval model**, every coordinate offset $a$ gives both signs of $x(R)-a$ among legal seven-sum targets $R$. Even choosing the offset after seeing the base cannot make either sign alone a safe rejection. This is conditional on the preceding geometric energy estimate. It does not assert that the fixed unscaled model is in the good set. A separate small example shows why a joint test needs another argument. [pcc:unverified]

![Comparing support with the largest possible support when a sign is missing.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector diagram](pipeline.svg)

## Scope of the finite statement

Let $G=E(\mathbb F_p)$ have odd prime order $r$, with $p>3$. Let $A=-A$ be a set of $f\ge4$ nonzero leaves. Write $Y_j$ for the nonzero sums of $j$ leaves with at least two distinct signed values. By the [whole-word criterion](../p61_chord_support_20261215/REPORT.md) every mixed seven-word of nonzero sum admits a legal chord representation, possibly after replacement. Thus every nonzero element of $Y_6+A$ is a valid target. [pcc:unverified]

For a nonzero rational function $F$ defined over $\mathbb F_p$, take its degree to be the degree of its pole divisor on $E$. Its sign is the quadratic character of $F(R)$, scored zero at zeros and poles. Require at least one geometric zero or pole of odd order. The table bounds the probability that **every** such function of degree at most $d$ attains both nonzero signs on valid targets. Probabilities are rounded down, with no sampling. [pcc:unverified]

| Degree cap $d$ | Scaled interval | Scaled Dickson | Shifted Dickson |
|---:|---:|---:|---:|
| 2 | 99.8688% | 99.8792% | 99.9396% |
| 8 | 99.5206% | 99.5576% | 99.7788% |
| 32 | 97.9765% | 98.2703% | 99.1351% |
| 64 | 95.4235% | 96.5526% | 98.2763% |
| 100 | 91.4792% | 94.6182% | 97.3091% |

On a good model a filter using only this sign can at most discard individual zeros and poles, at most $2d$ points. The function $x-a$ has degree two and two simple geometric zeros for each rational $a$, since odd group order excludes rational two-torsion. If all orders of $F$ are even, the half-divisor defines a rational two-torsion class in $\mathrm{Pic}^0(E)\simeq E$. It must be trivial. A rational principal divisor admits a rational function over the ground field, so $F$ is a constant times a square and its sign is constant away from the exceptions. [pcc:unverified]

## Why distinct translates help

### No cancellation of all odd orders

Consider a product of at most $m$ functions $F(P+x_i)$ with $x_i\in G$, allowing repetitions. Suppose some shifts occur an odd number of times. Let $S$ consist of these shifts, $s=|S|$. Meet the geometric odd divisor support with one translation orbit on which it is nonempty. Identify that orbit with $\mathbb Z/r$ and call its subset $B$, $b=|B|\le2d$. The odd support of the product on that orbit is given by the parity of representations in $B-S$. [pcc:unverified]

If $(2b)^{s-1}<r$, dilate both subsets by the same nonzero scalar to put $S$ in a short arc. Indeed, fix $x_0\in S$. Place the vectors of residues $j(x-x_0)$ for $x\ne x_0$ and $0\le j\le(2b)^{s-1}$ in $(2b)^{s-1}$ boxes, using $2b$ equal half-open intervals on each axis. Two lie in one box. Their index difference is invertible modulo $r$ and gives signed representatives of width strictly below $r/b$, including zero. For a singleton this is immediate. Cut the dilated $B$ at a largest circular gap of length at least $r/b$. The two widths now sum to less than $r$, so the smallest ordinary difference has a unique representation even modulo $r$. The product has an odd order, hence is geometrically nonsquare. The uniform condition $(4d)^{m-1}<r$ suffices. [pcc:unverified]

### Complete sums and exceptions

Let $c=\lceil\sqrt p\rceil$. For such a product $H$, normalize the double cover $z^2=H$ of $E$. It is geometrically connected. There are at most $2md$ branch points. By tame [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) the genus is at most $1+md$. The sum of rational fiber sizes minus one per base point equals the difference of the two curve point counts. Applying the Hasse–Weil bound separately to both curves costs at most $(2md+4)c$ in absolute value. See [Milne, §27, Theorem 27.15](https://www.jmilne.org/math/CourseNotes/LEC.pdf). At a zero or pole of any individual factor the scored product is zero. Replacing the normalized fiber contribution there costs at most one per point, including cancellations. Thus the absolute sum of scored products is at most

$$B_m(d)=(2md+4)c+2md.$$

This deliberately uses a larger constant to avoid needing a separate estimate on the complementary part of the Jacobian. [pcc:unverified]

### A uniform threshold from the fourth elementary symmetric sum

For each $y$ form $Z(y)$ by summing $\prod_{x\in I}\chi(F(y+x))$ over all four-element subsets $I\subset A$, with the zero convention above. Put $N=\binom f4$. Squaring and summing over $y$ leaves $N$ diagonal terms bounded by $r$ each. Each off-diagonal product has a nonempty symmetric difference of shifts, so the previous bound applies with $m=8$. Hence

$$\sum_{y\in G} Z(y)^2\le Nr+N(N-1)B_8(d).$$

If a nonzero sign never occurs on valid targets, all fourfold products are one for each $y\in Y_6$ except when $y+A$ meets infinity, a zero or a pole. There are at most $(2d+1)f$ exceptional $y$. Every other such $y$ gives $Z(y)=N$. A missing sign therefore implies

$$|Y_6|\le L_d(f)=(2d+1)f+\lceil r/N\rceil+B_8(d).$$

All function choices obey the same implication. The event $|Y_6|>L_d(f)$ certifies both signs simultaneously, so no union bound over functions is required. On P-61, $400^7<r=2305843010027268529$, covering the entire degree grid. [pcc:unverified]

## From six-sum energy to the P-61 table

Use $p=2^{61}-1$ and the [linear model selection](../p61_chord_support_20261215/REPORT.md) with $h=420$ for the interval and $h=1024$ for the two Dickson cases. Count only positive labels in the interval proof, allowing the extra zero column in the actual search. Let $U_j(f)$ count ordered words without an opposite pair. In terms of Stirling numbers of the second kind,

$$U_j(f)=\sum_i S(j,i)\prod_{a=0}^{i-1}(f-2a),\qquad J=U_6-U_5-f.$$

At most $U_5$ words sum to zero because the last letter is forced. At most $f$ are pure. Among the remaining words, a fully paired collision must be a permutation. If $D$ counts the other ordered collisions, Cauchy–Schwarz gives $1/|Y_6|\le720/J+D/J^2$ for $J>0$. By the [joint degree estimate](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together),

$$\mathbb E D\le M=\lambda\cdot 6\cdot4^6 h^{12}/P,$$

where $(\lambda,P)=(2,p-1)$ for scaling and $(1,p)$ for translation. This imported inequality is a proof assumption. The event $|Y_6|\le L$ forces $D\ge J(J-720L)/L$. The [exact program](bounds.cpp) checks $J>720L$ at every accepted size and counts $J$ independently by occupancy. [pcc:unverified]

Put $w=(1+13(f-h)/h)_+$ and $a\le\mathbb Ew$, using $a=1-13(5c+1)/(p-1)$ for the interval and $a=1$ for Dickson by the [mean estimates](../p61_dickson_m7_20261127/PROOF_NOTE.md#an-observable-acceptance-rule-for-one-target). The accepted distribution has density $w/\mathbb E w$. Hence the failure probability is at most

$$\frac{M}{a}\max_{\substack{0\le f\le 2h,\ f\text{ even}\\ w>0}}
\frac{wL_d(f)}{J(f)(J(f)-720L_d(f))}.$$

No independence between $D$ and $f$ is used. For the interval and degree two the largest threshold is 57,146,002,817. The maximum weighted ratio occurs at $f=422$, where the threshold is 56,436,051,291. The resulting failure ceiling rounds up to 1,312 parts per million. [pcc:unverified]

## What about several adaptive signs?

The following is **asymptotic only**. On the growing family with odd prime order $r=\Theta(p)$, $h=\Theta(p^{1/7})$, the same moment assumptions and the linear weighting, a typical accepted model admits no useful rejection by a shallow tree of bounded-degree signs. The only target information available to such a tree is the answers along its path. A test may be chosen after seeing earlier answers. [pcc:unverified]

Take $X=Y_2$ and $Y=Y_5$. With probability tending to one, $|X|=\Theta(h^2)$ and $|Y|=\Theta(h^5)$. Indeed $f=\Theta(h)$ with high probability by the moment bounds or directly by positive weight. At each $j=2,5$ the expected moving collision count under acceptance is $O(h^{2j}/p)=o(h^j)$ since $w\le14$ and its mean stays bounded below. Markov and the same mixed-word argument with $j!$ give the lower bounds. All nonzero elements of $X+Y$ are legal. [pcc:unverified]

Give a path at most $t$ signs with sum of degrees at most $D_*$, $(4D_*)^3<r$. For each product with an odd order, expanding the fourth moment over the shifts in $X$ costs at most $3|X|^2r$ for paired terms and $|X|^4B_4(D_*)$ for all others. Hölder bounds its absolute mean over uniform $(x,y)\in X\times Y$ at $x+y$ by

$$\epsilon=\left(\frac{3r/|X|^2+B_4(D_*)}{|Y|}\right)^{1/4}.$$

Exclude the identity and all zeros and poles of tests on this path. Their total mass is at most $\beta=(2D_*+1)/|Y|$. If a target outside the exceptions realizes signs $s_i$, expand $\prod_i\big((1+s_i\chi(F_i))/2\big)$. On the remaining pairs each product with no odd order has constant sign compatible with that target, so contributes nonnegatively. A product with an odd order costs at most $\epsilon+\beta$ after exclusion. The constant term alone gives a lower bound $2^{-t}(1-\beta)-\epsilon-\beta$ on the pair mass realizing the path off exceptions. A positive bound forces a legal target on the same path. [pcc:unverified]

For bounded degree per test and $t\le(\log_2 p)/20$, $\epsilon=O((1+\log p)^{1/4}p^{-3/56})$ and $\beta=O((1+\log p)p^{-5/7})$, so the bound is eventually positive. Only targets encountering a zero or pole can be safely rejected. There are at most $1+2D_*2^t$ such targets, including infinity, by counting nodes before the first exceptional answer. This excludes neither deeper tests nor use of other coordinate information. It does not give a finite two-sign guarantee at 61 bits. [pcc:unverified]

## Finite checks and an actual missing pair

The [parity control](parity.rs) checks [520,006 normalized pairs](parity.csv) at prime orders 3 through 17. It also verifies a failure outside the size hypothesis at order seven. The [small-curve control](tiny.rs) independently computes legal chord reachability and the mixed-six implication on $y^2=x^3+x+b$ at three primes. All 8,065 single offsets over 15 bases attained both signs. A second-order subset moment with the orbit bound $b_{\rm orbit}\le2$ gave a sufficient size test on two cases. Most toy instances are too small for the estimate to decide. [pcc:unverified]

The [post hoc pair check](tiny.csv) examined 12,796,780 signed pairs of distinct offsets. Exactly 340 patterns were absent on valid targets and present on affine inputs. On $p=1009$, $b=14$, with both lifts of each of the first two lifting abscissae, only 60 of the 1,012 affine targets are legal. The simultaneous positive signs of $x-223$ and $x-536$ exclude 278 affine targets, all misses. Every proposed rejection was replayed directly against the complete support. The search for this pattern used the answer set in advance and cannot serve as a cold filter construction. [pcc:unverified]

**Verification status.** The translate, complete sum, moment, weighting and adaptive path arguments are written proofs pending review. No Lean declarations are claimed. In particular the geometric bridge from the normalized double cover to the scored complete sum and the imported collision estimate remain unformalized here. The programs check finite consequences and examples. [pcc:unverified]

Run `sha256sum -c SHA256SUMS` and `./replay.sh` with Bash, GNU utilities, Rust with integer square roots, g++ and GMP development headers. The scripts compare optimized and checked builds. The earlier [M61 interval](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/m61_interval_locator_20261129/REPORT.md) and [Dickson filter](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/m61_dickson_m8_filter_saturation_20261204/REPORT.md) studies concern other curves or internal subsums. No P-61 timing, new PCC claim or completed comparison follows. An actual filter must still pay for discovery, refuse misses safely, recover and verify witnesses, and account for all remaining work. [pcc:unverified]
