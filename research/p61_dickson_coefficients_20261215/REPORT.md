# Four exact seven-sum coefficients on P-61

15 December 2026 · [PR #8385](https://github.com/isogeny-labs/crypto/pull/8385) · [Fixed inputs](PLAN.md) · [Full results](panel.csv) · [Counts](ledger.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Two independent enumerations agree.** On the public 972-letter Dickson alphabet of [#5289](../p61_dickson_m7_20261127/REPORT.md), no ordered seven-letter word sums to the identity. The date-based point is also a miss. The planted mixed point has just one multiset and all 5,040 permutations. The pure control has just one word, which the mixed test removes. [pcc:unverified]

| Coefficient | Multisets | Ordered words | Mixed words |
|:---|---:|---:|---:|
| Identity | 0 | 0 | 0 |
| Date point | 0 | 0 | 0 |
| Seven distinct axes | 1 | 5,040 | 5,040 |
| Seven equal letters | 1 | 1 | 0 |

All four cases include seven field-weighted coefficients. The zero at the identity turns the two upper totals in [#8376](../p61_dickson_multiplicity_20261215/REPORT.md) into equalities. The result counts **162,661,510,119,210,228 legal signed vectors** and **818,026,693,626,733,983,360 legal ordered words**. Vectors can share their output. [pcc:unverified]

![A shared scan reduces repeated work. The translated triples still cost one full list per point.](cost.png)

[Figure source](cost.svg) · The fixed checks give no elapsed-time comparison. The four-point policy still costs at least **5,121,484,414,073** list entries in expectation to reach 487 hits. Page 6 gives the policy and proof. [pcc:unverified]

## What each coefficient counts

Use $p=2^{61}-1$, the supplied prime order $r=2305843010027268529$ and
$$E:\ y^2=x^3-3x+B,\qquad B=\text{0x54aa66b458b77ec}.$$
Take the 1,024 roots of $D_{1024}(x)=0$ for $D_1(x)=x$ and $D_{2j}(x)=D_j(x)^2-2$. Sort the $b=486$ lifting abscissae increasingly, starting at index zero. For each axis $i$ let $a_i$ be the lift with smaller positive $y$ and $x_i$ its abscissa. The alphabet $A$ contains both signs of every $a_i$, so $q=972$. [pcc:unverified]

For $z=0,\ldots,7$ set $w_i(z)=(1-zx_i)^{-1}$ in the coordinate field. The requested ordinary coefficient is
$$B_7(t,z)=\sum_{P_1+\cdots+P_7=t}\ \prod_{j=1}^7 w_{i(P_j)}(z),\qquad P_j\in A.$$
Include repetitions, cancellations, tangents and the identity. All denominators are nonzero on these nodes. At zero, the last letter is determined by the first six, so $B_7(t,0)\le q^6<p$ as an integer. A zero at this node certifies absence. Other nodes alone can lose terms through field cancellation. [pcc:unverified]

### Four cases fixed before the runs

The [plan at 09129dfc](https://github.com/isogeny-labs/crypto/blob/09129dfc/research/p61_dickson_coefficients_20261215/PLAN.md) determines the points. Case 0 is the identity, encoded by $(p,p)$ in the CSV. Case 1 uses the first lifting abscissa at or above 20261215 and smaller $y$. Its $x$ is 20261216. Case 2 is $a_0+a_1-a_2-a_3+a_4-a_5+a_6$. Case 3 is $7a_0$. The date is an arbitrary deterministic choice. No case is a random draw from the group. [pcc:unverified]

The [panel](panel.csv) gives all coordinates, numbers of signed multisets, raw and mixed ordered counts, and seven raw weighted residues. A pure word repeats one signed letter seven times. Removing it gives the mixed count. For a nonidentity input the [whole-word criterion](../p61_chord_support_20261215/REPORT.md) converts existence of a mixed word to existence of a legal ordering, with replacement permitted. Counting mixed orders and counting legal orders are different tasks. [pcc:unverified]

## How the traversal covers every multiset

Pick one local positive sign for each axis and order the axes. A signed multiset of seven letters has a unique majority sign. Take the **four smallest axes of that sign**, with their repetitions. They give a quadruple $I$. Leave the remaining signed triple $J$ unchanged. For equal copies on the boundary there is only one resulting multiset split. [pcc:unverified]

### Store the translated triples

For each fixed point $t$, visit all nondecreasing triples of signed letters. Store the case and the three indices using the abscissa of $t-\sum J$ as a search key. Use a reserved key for the identity. Keep every triple, even when other triples give the same key. There are
$$T=\binom{q+2}{3}=153527724$$
records per point. All four translated lists can share one index and one subsequent scan. [pcc:unverified]

### Stream one orientation of each quadruple

Visit every nondecreasing quadruple of locally positive letters. Put $U=\sum I$ and use its abscissa to look up candidates. This takes
$$C=\binom{b+3}{4}=2353329126$$
probes, compared with $\binom{q+3}{4}=37422382725$ quadruples over all signed letters. A match requires $\sum J+U=t$ or $\sum J-U=t$. Check both signs by full point addition, including when $U$ is the identity. For a matching sign, reject if $J$ contains a letter of that sign on an axis strictly below the largest axis in $I$. [pcc:unverified]

Every prescribed split passes the test. Conversely, four letters of the same sign force the majority, and the inequality forces the prescribed four. Therefore each multiset contributes once, multiplied by $7!/\prod_a n_a!$ for the multiplicities $n_a$ of its **signed** letters. For a weighted sample multiply also by the seven weights. The entire argument works with the four largest axes if one reverses the inequality. No short-relation hypothesis is used. [pcc:unverified]

## Independent arithmetic and collision checks

The [Rust path](coefficients.rs) builds the roots from a norm-one generator. Its index has $2^{30}$ eight-byte slots, **8 GiB**. The low 30 bits of an abscissa give the first slot. A nonzero tag from the higher bits and a packed 32-bit payload occupy the slot. Insert by linear probing and stop each lookup only at an empty slot. No deletion occurs. The capacity exceeds $4T$. Every tag hit is recomputed from the signed indices. [pcc:unverified]

The [C++ path](independent.cpp) takes ten successive inverse images of zero, flips the local orientation on odd axes and chooses the four largest majority positions. It uses $2^{26}$ buckets with 16 tags and payloads each, one overflow head per bucket and room for $2^{26}$ spill records. Nominal index capacity is **9 GiB**, excluding the pair cache, allocator and runtime. Spill exhaustion aborts. Narrowing the tag to 32 bits can add candidates. The full check rejects any spurious equality. [pcc:unverified]

| [Full traversal](diagnostics.txt) | Rust | C++ |
|:---|---:|---:|
| Translated records | 614,110,896 | 614,110,896 |
| Quadruple visits | 2,353,329,126 | 2,353,329,126 |
| Tag candidates | 11 | 7 |
| Exact splits before the ordering test | 2 | 6 |
| Multisets after the ordering test | 2 | 2 |

Rust encountered 1,926,410,266 occupied slots on insertion and read 15,355,869,910 slots in the scan, including empty stops. C++ spilled 5,247,444 records. Both used batch inversion with separate exceptional cases. Rust adds one letter to each partial sum. C++ uses a pair cache to form $(t-P_i)-(P_j+P_k)$ and $(P_i+P_j)+(P_k+P_l)$. [pcc:unverified]

**Why two and six agree.** In case 2 there are four local positives in Rust and five in C++. These allow one and five choices of four, respectively. Each accepts one canonical split. The pure case adds one to both counts. The radius-three census below rules out identity quadruples of one sign, so the Rust exact abscissa count also equals its exact orientation count here. [pcc:unverified]

## What the zero coefficient settles

For a signed word write $v_i$ for the positive count minus the negative count on axis $i$, and $\pi(v)=\sum_i v_i a_i$. The [radius-three census](../p61_dickson_multiplicity_20261215/REPORT.md#one-full-ball-two-computations) found distinct abscissae for all 76,764,348 nonzero classes of norm at most three up to sign. Together with nonvanishing, this excludes a nonzero kernel vector of norm at most six by splitting it as a difference of two vectors in that ball. [pcc:unverified]

A vector of norm seven in the kernel would give a word contributing to $B_7(0,0)$. That integer is **zero**. The same reasoning excludes every smaller odd norm by padding with opposite pairs. Hence there is no nonzero integer kernel vector of $\ell_1$ norm at most seven. [pcc:unverified]

### Consequences for legal words

A legal step after the first cannot add either sign of the running sum. Through seven letters, every forbidden equality in the group involves a signed difference of norm at most seven. It must therefore be a formal equality of vectors. In particular the six-prefix has even norm and cannot equal one signed letter. This removes both last-step exceptions of #8376, cancellation and doubling. In its notation $Z=J=0$. [pcc:unverified]

The [ledger checker](audit.rs) independently counts legal paths to one formal vector backwards. For the last letter $a$ sum the previous counts at $v-a$, excluding $v-a=\pm a$ after step one. Group unused axes by symmetry. All 26 [odd shapes](../p61_dickson_multiplicity_20261215/shapes.csv) agree with the forward calculation. Exactly the pure-seventh shape has zero legal orders. Counting support axes, positive compositions and signs gives the total legal vector count
$$V=\sum_{d\in\{1,3,5,7\}}\ \sum_{j=1}^d \binom bj\binom{d-1}{j-1}2^j-q
=162661510119210228.$$

Weighting each shape by the legal orders per vector gives $W=818026693626733983360$. For uniform nonidentity points the exact means are $V/(r-1)$ vectors and $W/(r-1)$ legal words. Two distinct vectors may differ by a kernel element of norm eight or larger. Neither mean determines support. [pcc:unverified]

## What a full collection would cost

Consider the specific policy of drawing independent uniform nonidentity points, allowing one credit per mixed hit, collecting 487 credits, and finishing every group of four. Start a fresh translated index for each group and scan all quadruples even on a complete miss. All eight values of $z$ can share these lists because only the weights change. No such collection was run. [pcc:unverified]

Let $H$ be the number of supported points. Let $N$ be the draw index of credit 487. The negative binomial mean is $\mathbb E[N]=487(r-1)/H$. Each complete group visits $L=4T+C=2967440022$ entries before counting repeated index accesses. Since $N\le 4\lceil N/4\rceil\le N+3$, using $390292604\le H\le V$ from [#8376](../p61_dickson_multiplicity_20261215/REPORT.md#what-the-bounds-say-about-collection) gives
$$\frac{487(r-1)L}{4V}\le\mathbb E[L\lceil N/4\rceil]\le
\left(\frac{487(r-1)}{390292604}+3\right)\frac L4.$$

| Mean entries per block | Rounded down lower bound |
|:---|---:|
| Translated triples | 1,059,889,790,209 |
| Quadruple visits | 4,061,594,623,863 |
| Total, rounded after addition | 5,121,484,414,073 |

The loose upper bound rounds up to 2,134,471,369,193,660,308,964 entries. With the [dependency retry](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) multiplier $r/(r-1)$ applied after rounding, the upper bound becomes 2,134,471,369,193,660,309,890. That multiplier requires hidden coefficients and choices independent of them given the points. [pcc:unverified]

**Accounting boundary.** Alphabet generation is shared. C++ also builds 472,878 unordered pairs and stores both orders. Translation and insertion depend on each point. The scan checks all candidates and tests signs. A collector would also need to order words legally and verify every selected row. The list totals omit repeated memory accesses, point arithmetic, input generation, witness checks, dependency arithmetic and final verification. They measure list entries only. [pcc:unverified]

## Interpolation and the missing cost reduction

### Eight actual samples

In cases 2 and 3 the raw coefficient has a single signed multiset. Its rational dependence on $z$ is $F(z)=F(0)/D(z)$ where $D(z)=\prod_{j=1}^7(1-zx_{i_j})$. At the eight nodes the [checker](audit.rs) interpolates $F(0)/F(z)$ by Lagrange interpolation in $\mathbb F_p$. Degree at most seven suffices, so the interpolant is unique. The resulting [coefficients](ledger.csv) divide exactly by the expected linear factors with zero remainder at every step and final quotient one. The planted case has seven different factors. The pure case has one factor repeated seven times. [pcc:unverified]

This tests the first fit of [#8383](../p61_dickson_poles_20261215/REPORT.md) on public arithmetic with the known controls. In the actual mixed procedure the pure term would be removed before fitting. The check uses the prescribed multisets to verify the factors. It does not exercise a general adaptive decoder. All 5,040 orders in the planted case are legal since the axes differ and legality agrees with the formal test. [pcc:unverified]

### Scaling with the alphabet

One may use a sorted array of full keys to obtain a simple time bound. For one point store $T$ translated keys and scan $C$ quadruples with binary search. Include all ties. Each signed split gives just one endpoint, so a uniform nonidentity point has at most $2TC/(r-1)$ expected matching orientations. On P-61 no split reaches zero, so the mean before the ordering test is exactly $2TC/(r-1)$, or 0.313378892637 rounded up. On a family with $q=\Theta(p^{1/7})$ and $r=\Theta(p)$ it is $O(1)$. This bound on exact matches does not bound the number of hash collisions. [pcc:unverified]

With polynomial-cost indexed memory, each fixed-size group thus takes $\widetilde O(q^4)$ expected bit work and $\widetilde O(q^3)$ space for the sorted version. The scan itself has $\Theta(q^4)$ steps regardless of the answer. Even just $\Theta(q)$ draws require $\Theta(q^5)$ list entries for fixed group size. The setup allowance $O(q^{7/3})$ and the per-draw allowance $O(q^{4/3})$ in the conditional cube-root route both fall short of these list sizes. This obstruction is specific to this traversal. [pcc:unverified]

## Reproduction and limits of the result

The public input plan is pinned in [PLAN.md](PLAN.md). Retain the sibling studies and use a recent 64-bit Rust compiler, g++ with C++20, OpenMP, the undefined-behavior sanitizer, Bash and GNU coreutils. The [script](replay.sh) checks hashes and compares outputs byte for byte. The two large indices run sequentially with four workers, a 12 GiB address-space limit and a 1,200-second safety timeout per executable. No network, random seed, saved index or S3 access is needed. [pcc:unverified]

- Run **./replay.sh --small** for the two restricted checks and the ledger. It reads the committed full panel as input.
- Run **./replay.sh** to recompute both full traversals, including [diagnostics](diagnostics.txt). Run the [#8376 replay](../p61_dickson_multiplicity_20261215/replay.sh) separately to regenerate the inherited radius-three census. That step also needs GMP and OpenSSL development headers. The [PDF builder](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Restricted controls

On the first four axes each checker compared its split against all $8^7=2097152$ ordered words. The four inputs here are the identity, $a_0$, $2a_0+a_3$ and $7a_0$. The [outputs](tiny.csv) have 0, 23,765, 8,715 and 1 raw orders. These include words with opposite pairs and repeated copies. A deliberately coarse filter gave 143 candidates in Rust and 559 in C++. The C++ path used 352 spill records. All counts and weighted values agreed, including the pure correction. [pcc:unverified]

### Scope

The four full coefficients answer fixed cases of the ordinary weighted problem. They include no arbitrary prefix queries. The open algorithmic question is how to obtain the relevant coefficient within the required budget, including on a miss. The code accepts no outside point. It does not perform a target descent, solve a dependency system or time a discrete logarithm. No matched cold comparison with Pollard rho, formal certification or benchmark promotion is claimed. External mathematical review is pending. [pcc:unverified]
