# What does one seven-sum table buy at P-61?

15 December 2026 · [PR #8370](https://github.com/isogeny-labs/crypto/pull/8370) · [Expected costs](budget.csv) · [Percentiles](tails.csv) · [Cyclic controls](tiny.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed bound.** In a model charging one item per proposed table entry and one per independent draw, the minimum expected total lies between **15,009,262,255 and 15,009,262,298** items for one target. An explicit policy at 47 lifting labels comes within 43 items of the lower bound. Its median is about 14.95 billion and its 95th percentile about 17.12 billion. These are analytic bounds in this model. We have no measured P-61 time or matched rho comparison. [pcc:unverified]

![The model trades memory for draws. Each segment uses the upper bound on a mean, rounded for display. Payload assumes 16 bytes per proposed class before any dictionary overhead.](memory.png)

[Vector chart](memory.svg) · [Exact calculation](ledger.cpp) · [Distribution check](tails.cpp)

| Payload allowance | Labels | Proposed slots per build | Mean proposals at most | Mean draws at most |
|:---|---:|---:|---:|---:|
| 4 GiB | 30 | 268,435,456 | 268,435,457 | 133,143,986,239 |
| 16 GiB | 37 | 1,073,741,824 | 1,073,741,825 | 40,802,189,346 |
| 64 GiB | 45 | 4,294,967,296 | 4,294,967,305 | 12,348,031,004 |
| Uncapped | 47 | 6,515,057,421 | 6,515,057,440 | 8,494,204,859 |

Separate ceilings need not add to the rounded ceiling on the sum. At 16 bytes per record the last row uses 104,240,918,736 bytes, about 97.1 GiB. The 16 GiB and 4 GiB rows use only part of their possible seven-sum support. A miss in a partial table gives no statement about other possible witnesses. [pcc:unverified]

## The finite alternative

Use the public synthetic P-61 fixture with $p=2^{61}-1$, $A=-3$, $B=$ 0x54aa66b458b77ec and supplied odd prime order $r=2305843010027268529$. A label is an abscissa with two opposite points. A legal seven-term word uses signed labels, allowing repetitions, with each addition after the first avoiding both signs of the running sum. [pcc:unverified]

The explicit schedule in [#8369](../p61_fixed_exponent_20261215/REPORT.md) enumerates at 61 bits. Here we replace that finite branch with a table of whole-target witnesses. We **change the label count, the seed law and the query contract**. There is no prefix count. The proof for growing inputs does not use this table. Counting a table item and counting a word tested in #8369 are different units. [pcc:unverified]

## Counting possible table entries

Consider $2\le b\le(r-1)/2$ distinct labels. A word gives a signed integer vector $v$ of net multiplicities. Canceling opposite pairs leaves $\|v\|_1\in\{1,3,5,7\}$. Identify $v$ with $-v$. Exclude the $b$ classes of pure sevenfold multiples. The number of formal classes is

$$N_j(b)=\sum_{i=1}^j 2^{i-1}\binom bi\binom{j-1}{i-1},\qquad
M_b=N_1(b)+N_3(b)+N_5(b)+N_7(b)-b.$$

Choose the nonempty support, a positive composition and relative signs. A legal word is mixed, so cannot give an excluded vector. Conversely each remaining norm-seven class is mixed and shorter ones pad to mixed words by inserting opposite pairs. By [the mixed-word criterion](../p61_chord_support_20261215/REPORT.md#the-two-word-criterion) every nonzero evaluation therefore has a legal representative. Drop zero evaluations and identify equal target points up to sign. With all classes this gives exactly the support modulo sign. It counts neither orderings nor solutions of a prefix. [pcc:unverified]

The legal representative can change the vector. In the additive group of order 61 with labels $1,4$, the vector $(6,-1)$ gives 2 but has no legal ordering. The word $(-1,4,-1,1,-1,1,-1)$ is legal with the same sum and vector $(-2,1)$. Credit the row of the checked witness. [pcc:unverified]

### A lower bound with setup

Each setup attempt proposes $M$ classes at price $w>0$ each. A fixed table credits at most one row for an independent uniform group draw and only for a stored nonzero class. A draw costs one even on the identity. The block ends after $b+1$ hits and uses the [hidden-coefficient rule and verified dependency](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) of #8357. A zero denominator starts a fresh block on the same table. The expected number of blocks is $\gamma=r/(r-1)$. All these requirements specify the model. [pcc:unverified]

Let $s$ be the number of different nonzero target classes in the accepted table. Each covers two points, so the expected draw count is at least $a_b/s$ with $a_b=\gamma(b+1)r/2$. Setup costs at least $ws$. For slot cap $L$ (infinite when omitted) the lower relaxation is therefore

$$\min_{b,s}\left(ws+a_b/s\right),\qquad 1\le s\le\min(L,M_b,(r-1)/2).$$

For fixed $b$ the forward difference is $w-a_b/[s(s+1)]$. Check the adjacent integers at $\sqrt{a_b/w}$ and enforce the cap. The ledger checks $2\le b\le128$. For all larger $b$ it drops only the $M_b$ restriction and uses $a_{129}$. This tail bound exceeds the proposed upper bound in each scenario. At unit price without a cap the minimum is at $b=47$, $s=6,515,057,421$. Randomizing the final table cannot beat the pointwise lower bound. [pcc:unverified]

### Paying for losses

Sample $b$ different lifting abscissae uniformly without replacement and choose independent fair point orientations. Fix $M$ formal classes before sampling, using the minimizing $s$ of the relaxation. Write $D=r-2b+1$. Conditional on all other points, an oriented point has $D$ equally likely values. Any formal zero or equality up to sign gives a nontrivial linear equation, since its coefficient magnitudes are at most 14 and $r>14$. Reveal all but a point with nonzero coefficient. Each equation has probability at most $1/D$. The number of repeated nonzero evaluations is at most the number of colliding pairs. Hence [pcc:unverified]

$$\mathbb E(M-s)\le\left(M+2\binom M2\right)/D=M^2/D.$$

Accept each attempt independently with probability $s/M$ given that attempt. Its average acceptance is $\alpha=\mathbb E s/M\ge1-M/D$. This rule charges every rejected build. The accepted distribution multiplies the raw density by $s/(M\alpha)$. Crediting every hit gives the following bounds for this policy, with equality in the draw formula if $s>0$ for every setup. [pcc:unverified]

$$\mathbb E[\text{proposals}]=M/\alpha,\qquad
\mathbb E[\text{draws}]\le a_b/(M\alpha),\qquad
\mathbb E[\text{total}]\le\frac{wM+a_b/M}{1-M/D}.$$

The cancellation in the second formula applies only for $s>0$, which is why it is an upper bound. No substitution of a mean support into an unweighted reciprocal is needed. For the uncapped unit-price choice, $\mathbb E(M-s)<19$. The difference between the last upper bound and the lower relaxation is below 42.409 items. Other acceptance rules may have smaller overhead. [pcc:unverified]

As a cross-check, a lost class implies a nonzero even-norm relation through norm 14, using $2v$ for a zero and $v\pm v'$ for a collision. At $b=47$ the [number of such classes](support.txt) is $\sum_{j=1}^7 N_{2j}(47)=26,687,765,221,595,527$. A union bound gives probability below 0.011574 of any loss. This is an existence check. The cost estimate above still pays for every attempt. [pcc:unverified]

## The distribution for one target

Here $M=6,515,057,421$ and $b=47$. For an integer $d\ge0$ write $F(M+d)$ for the probability that the proposed policy finishes in at most $M+d$ items. Let $F_0(d)$ be the probability of at least 48 successes in $d$ independent trials of probability $2M/r$. Then [pcc:unverified]

$$F_0(d)(1-1/r)(1-M/D)^{49}\le F(M+d)\le F_0(d).$$

For the upper bound, at least one build must be paid. Every actual hit can be coupled to an ideal success by thinning the ideal sequence independently with retention probability $s/M$ given the final table. For the lower bound, consider only first-build, first-block completions. Given its seed, the first build passes with probability $s/M$ and the first 48 ideal successes all survive thinning with probability $(s/M)^{48}$. The hidden coefficients leave a factor $1-1/r$ for the denominator. Apply Jensen to the convex 49th power. An alternative lower bound subtracts $M/D+1/r+2dM^2/(rD)$ from $F_0(d)$ by a union bound over setup failure, denominator and lost successes. [pcc:unverified]

| Quantile of total items | Lower endpoint | Upper endpoint |
|:---|---:|---:|
| Median | 14,950,348,101 | 14,950,348,313 |
| 95th percentile | 17,121,393,999 | 17,121,395,811 |
| 99th percentile | 18,118,602,793 | 18,118,610,539 |

The quantile is the smallest integer reaching the stated cumulative probability. The verifier sums binomial probabilities from zero through 47 with outward rounding, checking both adjacent integers at each endpoint. The lower endpoint uses the upper CDF and the upper endpoint uses the multiplicative lower CDF. A separate column records the sufficient budget from the union bound. All intervals concern this policy, including misses. [pcc:unverified]

## Remaining costs and limits

The model gives two resources explicit prices. It leaves the following charges to a full run. [pcc:unverified]

- **Setup.** A random abscissa trial has at least $((r-1)/2-b+1)/p$ chance of supplying another lifting label. At the uncapped choice the expected total is at most 95 such trials including rebuilds. Charge random bits, lift testing, square roots, sign choices and duplicate detection. Generating each formal sum independently takes at most six group additions, hence at most 39,090,344,637 in expectation. Charge key conversion, sorting or hashing, removing repeated keys, counting support and the exact acceptance coin separately. An illustrative record could hold a 61-bit abscissa and a 33-bit class index in 16 bytes. The payload figure omits workspace and indexing.
- **Online.** The expected draw count is at most 8,494,204,859 with at most 8,494,204,811 expected misses. Each draw includes generation of a fresh public group point, an identity test and, when affine, a dictionary lookup. The [ledger](budget.csv) bounds affine lookups by multiplying the draw expectation by $(r-1)/r$, valid because reaching a draw depends only on earlier outcomes. Credited rows have expectation $48\gamma$. Include reconstruction, orientation, chord checks, final-sum comparison and row assembly for each. An abstract draw has no measured cost here.
- **Dependency and verification.** Use at most 47 columns and 48 rows in the uncapped case. The sparse procedure in #8357 takes expected $O(b^2)$ field operations per block including matrix retries. Charge the direct dependency check, scalar arithmetic and verification on the original curve. Block retries are in the expectation. The table stays fixed through them. No rival implementation or matched rho was timed.

This alternative also has a different asymptotic cost. At fixed positive prices without a cap, $M_b=\Theta(b^7)$. The lower relaxation dominates constant multiples of both $\sqrt{br}$ and $r/b^6$. They balance at $b=\Theta(r^{1/13})$. Using all classes at this scale gives $M/D=o(1)$, hence the upper and lower item counts both have order $r^{7/13}$. This exceeds the square-root exponent. The result rules out a cube-root item count for this table model. It gives no lower bound on other counters, adaptive updates or earlier stopping. [pcc:unverified]

### Reproduce offline

Run **sha256sum -c SHA256SUMS** and **./replay.sh** with recent Rust, Bash, GNU utilities, 64-bit g++ and GMP development headers. Optimized and checked builds must reproduce four files. The [ledger](ledger.cpp) checks three capacity formulas and prices from 1/32 through 32. The [tails program](tails.cpp) cross-checks 256 and 512 fractional bits and 1,560 small exact binomial cases. [pcc:unverified]

The [cyclic control](tiny.rs) scales one distinguished label pair to $\pm1$ and exhausts the remaining unordered choices. This preserves the full-class statistics by scaling and sign symmetry. Across 658 normalized bases there are 14,997,504 words, 4,511,016 legal. The projected support matches every case. In 175 nonzero proposals a different row is needed. At order 1,009 the mean loss is $240/503$ against the bound $900/1006$. The tiny programs never construct the P-61 table. Its 97.1 GiB illustrative payload exceeds the 16 GiB memory and 32 GiB workspace disk available here. There is no solver run or speed claim. [pcc:unverified]
