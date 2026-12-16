# How often does a P-61 seven-sum exist?

15 December 2026 · [PR #8391](https://github.com/isogeny-labs/crypto/pull/8391) · [Frozen plan](PROTOCOL.md) · [128 observations](panel.csv) · [Confidence limits](limits.csv) · [Costs](ledger.csv) · [Rank](shape.csv) · [Replay](replay.sh)

**The estimated probability of a legal hit is 6.2801% to 7.0544% per uniform nonidentity draw** on the fixed 486-axis Dickson alphabet. The 99% confidence interval for the **mean number of draws to obtain 487 hits** lies below the 10,000-draw threshold set before the experiment. This assumes an exact test that credits every hit once. [pcc:unverified]

| Quantity | Lower limit | Upper limit |
|:---|---:|---:|
| Hit points | 144,810,047,316,184,140 | 162,661,510,119,210,228 |
| Mean draws | 6,903.57 | 7,754.62 |
| Mean misses | 6,416.57 | 7,267.62 |

![Rounded means and future draw limits. The diamond marks the first draw count giving 95% completion at the corresponding lower hit rate.](waiting.png)

[Chart source](waiting.svg) · The central interval has at least 99% coverage. The second row uses a separate one-sided support limit with error at most $2^{-32}$ and the same deterministic upper cap on hit points. The diamonds apply to a fresh block under each support condition. [pcc:unverified]

**The observation.** Of 128 uniformly sampled signed multisets, 121 were the chosen representative of their image. The other seven had earlier matches. No tie remained. The two programs agreed on every row. Confidence assumes independent fair sampling bytes. A second calculation of the same draws checks arithmetic only. [pcc:unverified]

**The remaining cost.** A method scanning every translated triple still needs more than a trillion list entries in expectation. The interval applies to one alphabet and gives no elapsed time for solving a target. [pcc:unverified]

## A way to sample the size of the image

Use the public [P-61 fixture](../p61_dickson_m7_20261127/REPORT.md) with $p=2^{61}-1$, $E:y^2=x^3-3x+B$ and $B=$ 0x54aa66b458b77ec. The supplied order $r=2305843010027268529$ is assumed prime. The alphabet consists of both signs of the 486 lifts among the roots of $D_{1024}(x)=0$. Positive means the smaller ordinate. Positive IDs 0 through 485 are ordered by increasing abscissa. Negative IDs follow in the same order. [pcc:unverified]

Write $D=r-1$. Let $H$ count the nonidentity points reached by at least one legal seven-letter word. The [whole-word result](../p61_chord_support_20261215/REPORT.md#the-two-word-criterion) identifies them with the points having a mixed representation, meaning at least two distinct signed letters. The conversion can replace letters. A hit in this study means such a point. [pcc:unverified]

### Why a planted hit needs a second test

Consider the map $f$ sending a sorted seven-letter multiset to its sum. Use all signed letters with repetition, including opposite pairs and pure words. The domain has
$$N=\binom{978}{7}=166186360755052560$$
members. Let $S$ be its image size. The [zero at the identity](../p61_dickson_coefficients_20261215/panel.csv) puts the image inside the $D$ nonidentity points. Each uniform word gives a point with probability proportional to its number of preimages. In particular all 128 planted words necessarily reach a point in the image. [pcc:unverified]

Choose one representative from each nonempty fibre. A uniform word is that representative with probability exactly $S/N$. This is a bijection between representatives and outputs. Different words may give the same signed vector after cancellation, and different vectors can also reach the same point. Both kinds of duplication are removed by this rule. No hypothesis about how uniformly points occur is needed. [pcc:unverified]

There are at most 972 points with only pure words. The [previous vector count](../p61_dickson_coefficients_20261215/ledger.csv) gives $V=162661510119210228$ mixed signed vectors. The [earlier deterministic lower bound](../p61_dickson_multiplicity_20261215/bounds.csv) still applies. Thus
$$\max(390292604,S-972)\le H\le\min(S,V).$$
Even if a pure word wins at a point that has another representation, the worst-case subtraction is safe. [pcc:unverified]

## Recognizing a representative

At least four of seven signs agree. A split removes four equal-sign letters, leaving a sorted signed triple $T$. Record the four removed axis IDs in increasing order with repetitions as a positive quadruple $A$. Denote their group sums by $t$ and $a$. The orientation of $A$ has been dropped. [pcc:unverified]

By [#8376](../p61_dickson_multiplicity_20261215/REPORT.md), no nonzero signed vector of norm at most six sums to the identity. In particular $a\ne O$. In a group of odd order $a$ and $-a$ are distinct. For a fixed output $Q$ the test
$$x(Q-t)=x(a)$$
holds if and only if $Q-t=a$ or $Q-t=-a$. Exactly one sign applies to a match. The identity has a separate tag. Each match at $Q$ therefore specifies one sorted word, and each word has at least one matching split. [pcc:unverified]

### The order is fixed

Order triples by the number of negative letters in the sequence 0, 3, 1, 2. Inside a class use lexicographic order by signed IDs. Order pairs first by triple, then lexicographically by positive quadruple. The word of the earliest pair wins. This is a deterministic choice for each point. [pcc:unverified]

Every split of a given word removes four letters of the majority sign. To get its earliest triple remove the **largest four** IDs of that sign. This keeps all minority letters and the smallest available majority letters. The remaining triple fixes the removed multiset uniquely, even when indistinguishable occurrences could have been selected in several ways. [pcc:unverified]

### The tie rule

For this triple in the planted word, let $J$ count all matches at strictly earlier triples. Let $K$ count matches at this triple. The planted occurrence implies $K\ge1$. For the unknown winner indicator $W$,
$$[J=0,\ K=1]\ \le W\le\ [J=0].$$
An earlier pair rules the word out, since the word itself has no earlier split. A unique pair at the first matching triple must win. A tie is left undecided. The program never has to retain quadruple IDs or compare two witnesses. The counts include all occurrences of the same abscissa. [pcc:unverified]

## From 128 trials to a confidence interval

The [plan and seeds](https://github.com/isogeny-labs/crypto/tree/cf59e7ce5055b92881405e86cdb69a898e24a48f/research/p61_dickson_yield_20261215) and [two implementations](https://github.com/isogeny-labs/crypto/commit/3331f465f4456b39fdd79fd3037174cb8938461c) were committed before the full calculations. [pcc:unverified]

The [extractor](seed.rs) partitions 2,048 public bytes into 128 disjoint big-endian integers of 128 bits each. It stops if any integer is outside the largest initial interval of length divisible by $N$. On the assumed independent fair-byte model, conditioning on this range test leaves independent uniform residues modulo $N$. These are lexicographic ranks. Equal ranks remain in the sample. A separate duplicate-seed abort can only reduce the joint probability of completing and issuing an erroneous interval. We make no conditional independence claim after excluding duplicate seeds. [pcc:unverified]

Write $Z$ for the number of actual winners among the draws. Before the duplicate abort, conditional on the range test, $Z$ has distribution $\operatorname{Bin}(128,S/N)$. Let $b_-$ and $b_+$ sum the two indicators bracketing $W$. For $k>0$ let $L_\alpha(k)$ be the largest multiple of $10^{-9}$ in $[0,1]$ for which
$$\sum_{i=k}^{128}\binom{128}{i}u^i(1-u)^{128-i}\le\alpha,\qquad u=L_\alpha(k).$$
Set $L_\alpha(0)=0$ and $U_\alpha(k)=1-L_\alpha(128-k)$. These limits are nondecreasing in $k$. [pcc:unverified]

### Why coverage survives unresolved ties

At the true probability, the event $L_\alpha(Z)>S/N$ consists of an upper tail of probability at most $\alpha$. Reflecting successes and failures gives the other side. Since $b_-\le Z\le b_+$, the following interval only widens the exact [Clopper–Pearson](https://doi.org/10.1093/biomet/26.4.404) construction with $\alpha=1/200$. The resulting limits are
$$\lceil N L_\alpha(b_-)\rceil\le S\le\lfloor N U_\alpha(b_+)\rfloor.$$
Using the union bound gives at least 99% coverage. The additional lower bound uses $\alpha=2^{-32}$ on one side only. These are separate statements about the sampling procedure. The group and its support are fixed. [pcc:unverified]

### Applying the cutoffs

Here both counts were 121. The [grid row](limits.csv) gives $0.871371433\le S/N\le0.983830830$ at central confidence and $S/N\ge0.727368513$ for the separate one-sided calculation. The deterministic cap $V$ improves both upper limits on $H$. The one-sided lower limit on $H$ is 120,878,726,103,283,166. Even that more conservative calculation puts the mean below 9,290 draws. [pcc:unverified]

## What the programs actually checked

The [Rust computation](image.rs) takes torus traces and derives the signed alphabet. The [C++ computation](audit.cpp) takes inverse images under $x\mapsto x^2-2$, with different field arithmetic. They use different groupings of additions and opposite directions for the difference. The two sources use the respective pinned arithmetic of [#8385](../p61_dickson_coefficients_20261215/REPORT.md). Rust reuses two traversal functions from [#8390](../p61_dickson_batch_20261215/REPORT.md). [pcc:unverified]

Each program builds an index of $C=\binom{489}{4}=2353329126$ quadruple abscissae. A first pass counts bucket sizes. A second pass fills disjoint slots with atomic cursors. Rust partitions by the low 29 bits and stores the remaining 32. C++ partitions by the high 29 and stores the low 32. Both preserve all 61 bits and all repetitions. The directory and payload take 11,560,800,156 bytes together, before other allocations. [pcc:unverified]

For each word, both check triples up to and including the planted triple. The [panel](panel.csv) records its three IDs, the number of triples strictly before it, total matches at earlier triples and matches at this triple. There were 1,632 earlier matches spread over seven rows. Trials 58 and 76 had only one each. The other five each had at least 167. Each trial counts once, regardless of the number of earlier matches. The C++ implementation checks the number of visited triples by a reverse combinatorial rank. [pcc:unverified]

### Why seven rows had earlier matches

In a follow-up [integer check](explain.rs) we cancelled the opposite letters in each sampled word. To count exactly the earlier matches from that same signed vector, restore all missing pairs of opposite letters with their axis IDs in nondecreasing order. This generates every sorted word with that vector exactly once. Enumerate its possible triples, counting identical triples only once within that word. The remaining letters then determine the quadruple. [pcc:unverified]

The [breakdown](explain.csv) attributes 1,630 of 1,632 earlier matches to different ways to write the **same** vector, all in the five samples of norm five. Trials 58 and 76 have norm seven. Each had an earlier match from a **different** vector. This analysis follows inspection of the results. It changes no sample classifications or confidence limits. [pcc:unverified]

### Exhaustive small controls

The [direct check](fibres.rs) groups every word by full point before looking at splits. It tries all choices of three positions, removes duplicate splits and compares the resulting counts row by row. Using the first four axes gives 8,400 oriented split pairs across 3,432 words. Of the 1,408 distinct points, 1,400 have mixed words. [pcc:unverified]

| Domain | Strict count | Image size | Permissive count |
|:---|---:|---:|---:|
| First four axes | 1,408 | 1,408 | 1,408 |
| Cyclic group of order 59 | 31 | 50 | 95 |
| Cyclic group of order 73 | 42 | 64 | 100 |
| Cyclic group of order 223 | 139 | 162 | 188 |

The [three cyclic examples](fibres.csv) deliberately create ties. All their positive quadruples have sums strictly between zero and half the modulus. On each, one fixed tie break recovers the exact image and both inequalities are strict. [pcc:unverified]

## Checking the probabilities with integers

The [table](limits.csv) lists both central cutoffs and the one-sided lower cutoff for each $k$ from 0 to 128. Entries are numerators over $10^9$. These thresholds are independent of the observed successes. The approach follows the tail equations in the [NIST handbook](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm) and the repository's [binomial interval implementation](https://github.com/isogeny-labs/crypto/blob/3331f465f4456b39fdd79fd3037174cb8938461c/src/cryptanalysis/two_rank_null.rs#L225-L255). [pcc:unverified]

### Two evaluations of each cutoff

For $k>0$ the coefficient of $u^i$ in the upper tail, for $i\ge k$, equals
$$(-1)^{i-k}\binom{128}{i}\binom{i-1}{k-1}.$$
Expand the powers of $1-u$ and apply the alternating partial-sum identity for binomial coefficients. The [C++ code](limits.cpp) evaluates this polynomial by Horner's rule with GMP integers after clearing denominators, then binary searches. It checks both neighboring grid points by direct positive sums and also tests exact equality with a cutoff. [pcc:unverified]

The [Rust code](stats.rs) uses a 4,096-bit unsigned array. Set $g=10^9$ and $u=a/g$. For $a>0$ begin at $T_{128}=a^{128}$. Use
$$T_{i-1}=T_i\, i(g-a)/((129-i)a).$$
Each division is exact because $T_i=\binom{128}{i}a^i(g-a)^{128-i}$. The scale $g^{128}$ has fewer than 3,828 bits. A factor of $128g$ or $2^{32}$ fits with room to spare. The checker verifies both sides of each grid cutoff, including the reflected endpoint. It handles zero separately. [pcc:unverified]

### What these counts cost

Each large computation regenerated the $C$ quadruple keys twice and checked 6,644,150,309 translated triples, including 128 terminal matches. Together that gives **22,701,617,122 generated keys**, or 11,350,808,561 per program, before charging arithmetic, bucket access or validation. These are the costs of the support experiment. The early cutoff uses the known planted word. This experiment cannot substitute for an ordinary query on a new point. [pcc:unverified]

## A fresh collection of 487 hits

Suppose each independent nonidentity draw is tested completely. Accept every mixed hit, credit it once and stop at hit 487. With $\delta=H/D$ the waiting time $T$ is the sum of 487 independent geometric waiting times counted from one. Thus
$$\mathbb E T=487D/H,\qquad \mathbb E(T-487)=487(D-H)/H.$$
This is the source of the mean and miss limits on page 1. It uses independence across draws, even inside any physical batch. Unconditional batching can add work after the last required hit. [pcc:unverified]

### A draw limit for 95% completion

Take a lower support bound $h_0$. For any $H\ge h_0$ the chance that $m$ draws are still insufficient is at most
$$\Pr(T>m)\le D^{-m}\sum_{i=0}^{486}\binom mi h_0^i(D-h_0)^{m-i}.$$
The bound is attained at $H=h_0$. The [calculation](shape.cpp) finds the first $m$ with this bound at most $1/20$ and checks its predecessor. It uses exact integer masses, starting at zero successes. A search ceiling uses $\mu\ge544$ expected hits, since $\Pr(X\le486)\le\exp(-(\mu-486)^2/(2\mu))<1/20$ by the multiplicative Chernoff bound. [pcc:unverified]

| Separate future-block bounds | 99% interval | One-sided limit |
|:---|---:|---:|
| Draws for at least 95% completion | 8,323 | 9,974 |
| Online mean rank at least | 440.16 | 434.03 |
| Rank at least, online | 431 | 425 |
| Rank at least, retrospective | 343 | 325 |
| Nonempty columns at least | 467 | 448 |

The last three rows each have probability at least 99% under the stated support condition. The [table](shape.csv) uses the two support floors separately. For a joint error budget with an independent future block, add the chance of overstating the floor, at most 0.005 for the central lower endpoint or $2^{-32}$ for the second. For example, using the first deadline makes the combined failure probability at most 0.055. The rows are not simultaneous guarantees. [pcc:unverified]

## How the rank bounds work

These are additional consequences of a lower limit $h_0\le H$. Fix a fresh block of exactly 487 independent uniform hits. Keep one eligible signed vector for each hit. A vector has 486 entries, odd norm at most seven and cannot be a pure sevenfold multiple. It determines its point uniquely. The point can have several vectors. All ranks below are over the supplied prime order field. [pcc:unverified]

### Bounding a span by projection

A $d$-dimensional span projects injectively to $d$ pivot columns, as in [#8374](../p61_early_dependency_20261215/REPORT.md#a-stronger-finite-bound-for-irrevocable-choices). The projected vector of a nonzero row is nonzero. Integer entries between $-7$ and $7$ stay distinguishable modulo $r$. Norm cannot increase, though parity can change. A projected pure seven would have used up the entire available norm, making the original a pure seven as well. Thus at most
$$A(d)=\sum_{i=1}^7 2^i\binom di\binom7i-2d$$
possible signed rows lie in the span. The last binomial counts positive magnitudes with sum at most seven. A binomial is zero if its lower argument exceeds its upper argument. Each possible row covers just one of the $H$ hit points. [pcc:unverified]

### Choose each row before seeing the next hit

Let $F_{t,k}$ be the probability that rank is at least $k$ after $t$ hits. If rank is $k-1$, its probability of increasing is at least $1-a_k$ with $a_k=\min(1,A(k-1)/h_0)$. Therefore
$$F_{t+1,k}\ge a_k F_{t,k}+(1-a_k)F_{t,k-1}.$$
Start at rank zero with $F_{t,0}=1$. Iterating equality gives lower bounds by nonnegative coefficients. Sum the tails for a lower bound on expected rank. The [integer calculation](shape.cpp) clears the denominator $h_0^t$ at time $t$. It checks the recurrence against every outcome in a small chain. [pcc:unverified]

An online choice may use the current point and all past observations. It cannot use future points. Rejected or extra hit draws, or choosing a subset after seeing additional hits, would change the model. [pcc:unverified]

## Choosing after seeing the whole block

Suppose a rule may revise any row choice after seeing all $m=487$ hit points. To reach rank at most $d$, there must be $d$ positions whose assigned rows span the rest. Pad a smaller spanning set with arbitrary positions. For those $d$ positions there are at most $V^d$ possible ordered vectors, each prescribing a particular point tuple of probability $H^{-d}$. All other points must admit a vector in that span. [pcc:unverified]

Independence of the points and a union bound give
$$\Pr(\text{some selection has rank}\le d)
\le\binom md (V/h_0)^d (A(d)/h_0)^{m-d}.$$
The possible selections may overlap heavily. We only use this inequality when the right side is small. No union over all subspaces of a finite vector space is necessary. [pcc:unverified]

### How many axes must occur?

If a prescribed set of $j$ columns is zero throughout, the number of possible rows is bounded by
$$V(486-j),\qquad
V(c)=\sum_{k\in\{1,3,5,7\}}\sum_{i=1}^k
 2^i\binom ci\binom{k-1}{i-1}-2c.$$
Here the inner composition count fixes the norm at exactly $k$. In particular $V(486)=V$. The chance that some selection omits at least $j$ columns is at most
$$\binom{486}{j}\left(V(486-j)/h_0\right)^m.$$
This counts columns in the signed rows after cancellation. Merely seeing an axis in a word would be weaker. Many nonempty columns do not establish full rank. [pcc:unverified]

### Limits of the matrix result

All 487 rows together are automatically dependent because there are 486 columns. The bounds concern how many dimensions and coordinates are represented. They give no wall time for finding or checking a dependency. The [prior argument](../p61_interval_m7_20261215/REPORT.md#completing-the-matrix-and-recovery-argument) needs one verified dependency and separate randomness conditions. The present experiment uses no target coefficients and performs no such solve. [pcc:unverified]

## What the coverage estimate buys

Write $h_0$ for the lower limit on $H$. Conditional on a hit the output is uniform on those $H$ points. If $k$ counts its distinct mixed signed vectors, then $\mathbb E k=V/H$. Since $k\ge1$, the fraction with a unique vector is at least $\max(0,2-V/h_0)$. Two independent hit points agree up to sign with probability $2/H$. A union bound for 487 hits gives at most $487\cdot486/h_0$ for any such repeat. The central support floor puts the unique fraction above 87.67% and this repeat probability at most $1.635\times10^{-12}$. Distinct points can still yield linearly dependent rows. [pcc:unverified]

### Two ways to price the queries

**A complete list.** For a policy that builds the positive quadruple list once, then scans all $T_3=153527724$ translated triples on every attempted draw, including misses, the mean number of generated entries is
$$C+T_3\cdot487D/H.$$
The [ledger](ledger.csv) gives 1,062,243,119,335 to 1,192,901,064,112 entries using the central interval. This hypothetical policy charges one generation of the quadruples. The sampling programs here each build their index in two passes. The list cost excludes indexing, confirming matches, signs, witness recovery, storage and the matrix. [pcc:unverified]

**An implicit count.** The [slow growth rule](../p61_dickson_moments_20261215/REPORT.md#answer-volume-and-the-cost-of-a-block) first uses one 40-bit answer per draw. It can recover all mixed vectors with a budget of $2m$ more 63-bit answers on a hit. Here $m\le k+(k-1)/32$, so $2m\le(33k-1)/16$. This gives at most
$$\frac{487(16D+33V-h_0)}{16h_0}$$
answers in expectation, at most **8,853** after rounding up. That is at most 379,348 answer bits in expectation. Computing a weighted answer may itself be expensive. Returning fewer values cannot establish a faster implementation. [pcc:unverified]

### Unpriced steps

Under the prior independent retry model, using whole-group draws with the identity counted as a miss and a block failure probability $1/r$ gives mean draws at most $487r^2/((r-1)h_0)$. The ledger rounds $487r/h_0$ up and adds one, since the extra mean is less than one. The resulting ceiling under the central lower limit is 7,756. This still leaves setup, each actual query, witness and chord checks, dependency computation, retries inside linear algebra and final verification to measure. [pcc:unverified]

## What can be reproduced offline?

The [first-run build record](BUILD.md) fixes the compiler versions, hardware, limits and source assembly. The [protocol](PROTOCOL.md), [master](master.hex), [seed manifest](seeds.csv), [frozen hashes](FROZEN), [rank include](ranks.inc), [first build hashes](build.sha256) and [input hashes](sources.sha256) document the sample. The generator was used once, before any panel outcomes. Replay reads its public bytes. It cannot attest to their original entropy or rule out deliberate selection by an untrusted operator. [pcc:unverified]

From this directory in the source tree run the following with a recent 64-bit Linux toolchain, including Bash, GNU utilities, Rust, g++ with OpenMP, GMP development files and UBSan.

1. **sha256sum -c SHA256SUMS** checks the local manifest.
2. **./replay.sh --small** regenerates the seed split, all small cases, all confidence limits and the block bounds. It uses the recorded 128 observations. It builds optimized and checked variants. It checks the entire small CSV against its stored digest and compares all regenerated tables byte by byte.
3. **./replay.sh** additionally regenerates every observation in each language. Run one large check at a time with four workers, an address-space limit of 14 GiB and a 2,400 second timeout per large executable. The [small controls](control.csv) do not require this capacity.

These programs have fixed public inputs. They take no point arguments and depend on no network or S3 service. The large index is rebuilt in memory. The [render script](render.sh) needs Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts for this PDF. [pcc:unverified]

### Evidence and scope

The formulas use the public instance and the cited prior counts. Two programs regenerating the same sample count as one statistical experiment. The binomial interval describes repeated independent panels under the stated model. It gives no frequency law for other curves, translated alphabets or correlated sampling. The 99% interval was the primary test. The deadline, rank and reply budgets are additional mathematical consequences of a support bound, with separate assumptions. [pcc:unverified]

The [original question](../p61_dickson_m7_20261127/PROOF_NOTE.md#conditional-cube-root-algorithm-gate) still needs an efficient exact decision and witness mechanism, including empty cases. No claim of a cube-root algorithm, cold one-target measurement, matched speed ratio or formal verification follows from these data. [pcc:unverified]
