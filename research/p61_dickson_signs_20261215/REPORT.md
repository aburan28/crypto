# Can two adaptive signs rule out a seven-sum?

15 December 2026 · [PR #8380](https://github.com/isogeny-labs/crypto/pull/8380) · [Protocol](PROTOCOL.md) · [Sample](panel.csv) · [Bounds](bounds.csv) · [Controls](tiny.csv) · [Toy curves](curves.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed result with statistical evidence.** On the fixed public P-61 Dickson alphabet, consider a filter that sees an input through at most two quadratic characters of nonzero rational functions of degree at most two. The second function may depend on the first answer. If the signed five-sum set below has more than three trillion elements, every attainable ordinary path contains at least **8,038,737,207** legal seven-sum inputs. A sound filter using just these signs can reject at most **12** affine inputs, all zeros or poles. [pcc:unverified]

![The two counts must both be within their limits. Each batch has 33,554,432 positions. The second batch’s own repeats are recorded separately.](panel.png)

[Vector chart](panel.svg) · Both counts passed the single registered test of the size hypothesis. Under independent uniform field coefficients the probability of passing when the hypothesis fails is below $2^{-78}$. This bounds the error of the sampling procedure. The fixed set size has no assigned prior probability. Replaying identical coefficients supplies no extra confidence. [pcc:unverified]

### Implication for the cost of a miss

Even giving the filter one probe of the compact index of [#8378](../p61_dickson_cover_20261215/REPORT.md), it can bypass a full fallback scan on at most **15 parts per billion** of uniform misses under the interface on page 6. This is a logical count. No full index was allocated and there is no elapsed-time estimate. [pcc:unverified]

## What the panel tested

Use the [public P-61 fixture](../p61_dickson_m7_20261127/REPORT.md) with $p=2^{61}-1$, $y^2=x^3-3x+B$, $B=$ 0x54aa66b458b77ec, and supplied prime group order $r=2305843010027268529$. The [signed census](../p61_dickson_multiplicity_20261215/REPORT.md) gives 486 lifting abscissae among the roots of $D_{1024}$, the signed alphabet $A$ of size 972, and no nontrivial relation through length six. Write $G=E(\mathbb F_p)$. [pcc:unverified]

Take $X=A+A$, $f=|X|=472393$, including zero. Let $Y$ consist of sums on **five distinct axes**, an axis being a pair of opposite letters. No such sum is zero. Since $Y=-Y$, each abscissa in $x(Y)$ has exactly two points in $Y$. Every nonzero point in $Y+X$ has a mixed seven-letter representation. By the [whole-word criterion](../p61_chord_support_20261215/REPORT.md) it has a legal representation, possibly with different letters. A legal word avoids adding either sign of the running point after the first letter. [pcc:unverified]

### One fixed rejection rule

Test the null $|x(Y)|\le L=1\,500\,000\,000\,000$. The [protocol and coefficients](https://github.com/isogeny-labs/crypto/commit/859a1a6a72cf0f0e78f4e39ab08bc8f8b0bfdfc1) and [checker sources](https://github.com/isogeny-labs/crypto/commit/5929a308403bc8b52d048445c2854e1a024279dc) were committed before outcomes. Use two independent blocks of 24 and 64 coefficients in $\mathbb F_p$. Evaluate each polynomial at $0,\ldots,n-1$, with $n=2^{25}$. Leading coefficients may vanish. Any $k$ distinct evaluations from a block of length $k$ are independent uniform by the Vandermonde determinant. Use a fixed decoding of a field element to a five-letter abscissa in both blocks. This gives the same possibly biased distribution $\pi$, with 24-wise and 64-wise independence respectively. [pcc:unverified]

Let $S$ be the set of distinct first-batch abscissae. Pass only if $n-|S|\le512$ and at most 410 second-batch positions land in $S$. The [observed counts](panel.csv) were **162** and **324**. The second batch had 150 repeats, unused in the rule. [pcc:unverified]

The master was drawn once with OpenSSL. For the error bound, model its bits as independent and fair. Condition only on none of the 88 low words equaling $p$. The [extractor](seed.rs) also aborts without replacement on identical 24-word prefixes. Ignoring this abort can only raise the probability of passing. The retained public bytes let a reader replay the test. They cannot certify the entropy source or exclude deliberate selection by an untrusted operator. An independent new panel would address that gap. [pcc:unverified]

## Why the error bound tolerates unequal masses

For even $k$ define the weighted count of partitions without singleton blocks by
$$M_0(t)=1,\quad M_1(t)=0,\qquad
M_j(t)=t\sum_{i=0}^{j-2}\binom{j-1}{i}M_i(t).$$
Choose the elements outside the block containing position one. For $k$-wise independent identically distributed centered variables bounded in absolute value by one, with moments of absolute orders 2 through $k$ bounded by $v$, the $k$th moment of their sum is at most $M_k(nv)$. Expand, group equal indices, discard singleton blocks by centering and use at most $n^h$ assignments for $h$ blocks. [pcc:unverified]

### The first sample must carry enough mass

For an observation $U$ define $Z=\min(2,L\pi(U))$. Under the null, $\mathbb E Z\ge1$ since $\min(2,t)\ge2-1/t$ for $t>0$ and $\mathbb E[1/\pi(U)]\le L$. Each repeat adds at most two. Hence
$$\sum_{i=1}^n Z_i\le L\pi(S)+2(n-|S|).$$
If the repeat test passes but $\pi(S)<0.97n/L$, the sum of the centered $Z_i/2$ has absolute value greater than $0.015n-512$. Its 24th moment gives an upper probability of $M_{24}(n)/502804^{24}$. This step holds without conditioning the first batch on distinctness. [pcc:unverified]

### The second sample checks overlap

Otherwise, on passing the first test, condition on the full first batch. The overlap indicators are 64-wise independent Bernoulli variables of mean $\pi(S)$. Their centered absolute moments from order two on are bounded by their variance, at most $\pi(S)$. Write $\mu=n\pi(S)\ge0.97n^2/L\ge728$. The probability of at most 410 overlaps is at most
$$\frac{M_{64}(\mu)}{(\mu-410)^{64}}
\le\frac{M_{64}(728)}{318^{64}}.$$
Each term has numerator degree at most 32 so the ratio decreases here. The [integer check](bounds.cpp) adds both error bounds, giving at most $31084163588672903/10^{40}<2^{-78}$. The rest of this report assumes $|Y|>2L$ and is deterministic. [pcc:unverified]

## A common set of shifts for a path

Fix any attainable answers on an affine input at which neither of the path's functions has a zero or pole. Call this an ordinary path. Every queried function is nonzero, is defined over $\mathbb F_p$ and has pole divisor of degree at most two. For example $x-a$ and $(x-a)/(x-b)$ are allowed. Freeze a second test chosen from the first answer. The [earlier residue study](../p61_residue_support_20261215/REPORT.md) gave a one-sign estimate over random models. We need a simultaneous two-sign statement for one fixed alphabet. [pcc:unverified]

### Products and dependencies

Associate each function to its set of geometric places of odd order, of size at most four. Multiplication is symmetric difference on these sets. If the set is empty, the half-divisor gives a rational two-torsion class in $\mathrm{Pic}^0(E)\simeq E$. Odd group order makes this class trivial. A rational principal divisor has a defining function over the ground field, for instance by normalizing its leading coefficient at the origin. Thus the original function is a constant times a square. Its sign off exceptions is constant. [pcc:unverified]

Choose $d\le2$ original functions whose odd sets form a basis over $\mathbb F_2$. Every dependent sign is determined off exceptions by the basis and a constant, compatible with the given path. For each nonempty subset of this basis take the product of its quadratic characters, multiplied by the corresponding product of desired signs. Score an individual character as zero at a zero or pole. Let $T$ be the sum of these at most three terms, called labels. At ordinary points,
$$T=2^d I-1,$$
where $I$ indicates the desired answers. If $d=0$, all ordinary inputs match. [pcc:unverified]

### Which shifts can be paired?

Let $B_*$ be the union of the odd sets, $|B_*|\le8$. For $d>0$ call shifts adjacent when their translates $B_*-u$ and $B_*-v$ intersect, counting self-contact. Each shift has at most 64 neighbors in $X$ by taking differences. Form all unordered pairs of shifts in $X$ at graph distance greater than two, including disconnected pairs. At most 4096 choices per shift are forbidden, including itself. The pair count is
$$N\ge N_0=\lfloor f(f-4096)/2\rfloor=110610112360.$$
Define $Z(y)=\sum_{\{u,v\}}T(y+u)T(y+v)$ over these pairs. [pcc:unverified]

## The second moment over the whole group

Expand $\sum_{y\in G}Z(y)^2$. A term chooses two pairs, with one label per shift in each pair. Within each pair the two translated label supports are nonempty and disjoint. If the product has empty odd support, the unions on the two sides must agree. No component on one side can meet both components on the other because it would be a common neighbor. Thus components match bijectively and matched sets are equal. [pcc:unverified]

Given the first pair and its labels, choose a label for the mate of each component. Its translating shift is unique if it exists. Two choices would give a nonzero rational translation stabilizing a set of size between one and eight, impossible since every such orbit has length $r$. The mates determine the second **unordered** pair and its labels. There are at most $9N$ first labeled pairs and at most nine choices per pair. Charge these at most $81N$ terms the trivial bound $r$. [pcc:unverified]

### Products with an odd place

For any other term, let $H$ be the translated product of functions and $b$ the number of its odd places. The normalized covers $z^2=H$ and $z^2=cH$ for a nonsquare constant $c$ are geometrically connected. Both have genus $1+b/2$ by tame [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B). Away from the original zeros and poles the difference of fiber counts divided by two is the product character, up to the fixed sign. At each exceptional base point the correction has magnitude at most one. There are at most 36 such positions, even allowing the origin at each shift. [pcc:unverified]

The two point counts each differ from $p+1$ by at most $(b+2)\sqrt p$ by Hasse–Weil, see [Milne, §27](https://www.jmilne.org/math/CourseNotes/LEC.pdf#page=159). Thus the scored sum has magnitude at most $(b+2)\lceil\sqrt p\rceil+36$. For two basis functions, the three label sizes sum to twice the union size, at most 16. For one, the sole size is at most four. Over the four label choices the average sum of sizes is at most $64/3$. It bounds the average branch count before dropping exceptional terms. Summing this nonnegative bound over all choices and charging the empty cases separately gives [pcc:unverified]
$$\frac{\sum_y Z(y)^2}{N^2}\le
\frac{81r}{N_0}+81\left((64/3+2)\lceil\sqrt p\rceil+36\right)
\le M=2871654048729.$$

## How many legal inputs remain on each path?

At most $9f$ centers $y\in Y$ have a translate $y+X$ meeting infinity or the zeros and poles of either function. Let $R$ count the other centers, so $R\ge R_0=2L+1-9f=2999995748464$. For each, let $h_y$ count shifts matching the desired signs. A pair contributes at least $1-4(I_u+I_v)$ to $Z(y)$ by expansion. Each shift occurs in at most $f-1$ pairs. Thus $Z(y)\ge N-4(f-1)h_y$. The sum over these centers is at most $N\sqrt{RM}$ by Cauchy–Schwarz. [pcc:unverified]

All matching translates give legal seven-sum inputs, each counted at most $f$ times. Since $R-\sqrt{RM}$ increases for $R>M$, their distinct count is at least
$$\left\lfloor\frac{N_0(R_0-\lceil\sqrt{R_0M}\rceil)}{4f(f-1)}\right\rfloor
=8\,038\,737\,207.$$
For $d=0$, even one fixed shift on the $R$ centers suffices. This argument works for each choice of functions and desired ordinary answers under the single size hypothesis, without a union bound. [pcc:unverified]

### Paying for unsuccessful draws

A sound two-sign filter can reject only when it first sees a zero or pole. The root and two ordinary children account for at most 12 inputs. Allow further binary tests anywhere along an ordinary path, each always giving a default answer except on a set of bounded size. Fix the finite tree and any independent random tape before seeing the input. Nodes see only previous answers. All cardinality bounds here apply per tree. The sizes must sum to at most $J=7\,870\,096\,061$ along every branch following defaults and ordinary sign answers, even if unreachable. This covers a fixed translated membership test in the compact table with at most $K=3\,935\,048\,030$ abscissae of nonidentity points, since $J=2K+1$ allows both signs and the identity. [pcc:unverified]

Give away all work after the first exception. For each of at most four such paths with attainable signs, first ignore the binary tests. Reinstating them leaves a legal input since $J$ is smaller than the bound above. Thus every such leaf must defer in a sound reject-or-defer filter. At most $\Delta=4J+12=31\,480\,384\,256$ inputs can bypass fallback. For independent uniform nonidentity draws with replacement, one credit per hit and a fixed 487-hit block, [#8376](../p61_dickson_multiplicity_20261215/bounds.csv) gives $H\le H_* =162661510119210228$ hits in the domain. Under the [compact scan](../p61_dickson_cover_20261215/cost.csv) of $P=81134864$ probes on every deferred miss, expected miss probes are at least [pcc:unverified]

$$487P(r-1-H_*-\Delta)/H_* \ \ge\ 520\,607\,738\,373.$$

Indeed each draw has probability at least $(r-1-H-\Delta)/(r-1)$ of a deferred miss, and the expected draw count is $487(r-1)/H$. This conditional bound permits changes of tree between draws. Also $\Delta/(r-1-H_*)<15/10^9$. [pcc:unverified]

## Replaying the evidence

Run **sha256sum -c SHA256SUMS** and **./replay.sh** here with the sibling studies present. Use recent Rust, g++ with C++20, GMP and OpenSSL development headers, Bash and GNU utilities on 64-bit Linux. A clean replay regenerates the sample summaries, discarding the sample arrays. Each executable has a 180-second timeout and 2 GiB address-space limit. Each implementation evaluates both batches of the one panel, in serial runs. The [figure and PDF](render.sh) use Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. No S3 access. [pcc:unverified]

### What was cross-checked

- [Field differences and affine sums](affine.rs) start with torus roots. [Horner and Jacobian sums](jacobian.cpp) start with inverse quadratic images. The former undoes deletions in reverse order, the latter skips sorted selected indices. Both scanners matched the [sorted sample hashes](panel.csv) including all repetitions. [pcc:unverified]
- The [exact bounds](bounds.cpp) check partition moments a second way by inserting a new position into a block or making it a pair. All arithmetic uses integers or rationals, with square roots rounded up. [pcc:unverified]
- The [small cases](tiny.csv) checked 4,843,785 polynomial projections, 434,200 first samples from small distributions and 6,393,048 quadratic score inequalities. The [parity check](tiny.rs) found 98,127 matching products on separated pairs. Among unrestricted pairs 545,905 rows disagreed with the first component matching at the same parity. These counterexamples show why we imposed separation. [pcc:unverified]
- On [three complete toy curves](curves.csv), all 4,306 nonzero five-plus-two combinations reached legal endpoints by direct chord enumeration. For two ratios of coordinate differences, the [checker](curves.rs) took 16 separated pairs on each curve. It verified the complete-sum bound on 61,776 terms with odd support and counted 432 even cases separately. The minimum legal counts across the four patterns were 18, 116 and 244. [pcc:unverified]

### Limits

The cover argument and probability derivation are proposed for external review. No Lean build is claimed. Formalizing the curve, twist trace estimate and joint sample law remains open. The research-KB executable was unavailable. No priority claim is made. [pcc:unverified]

This excludes only the stated filtering interface, conditional on the support threshold. More signs, other functions, accepting false negatives, input-dependent maps with larger exceptional sets or aggregate computation could change the conclusion. The cost omits all setup, filter work, successful queries, witness recovery, relation and matrix work, retries and verification. No end-to-end time, rho comparison or PCC promotion follows. [pcc:unverified]
