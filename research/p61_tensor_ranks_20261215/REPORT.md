# How much can a P-61 witness tree share across targets?

15 December 2026 · [PR #8368](https://github.com/isogeny-labs/crypto/pull/8368) · [Exact arithmetic](rank.csv) · [Controls](tiny.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed result.** At the 1,456-label choice in [#8367](../p61_weighted_recovery_20261215/REPORT.md), a tree representing every valid ordered word for every target has a large internal index. After fixing one target, the maximum matrix rank across the tree can be small on average. These two results distinguish a storage problem from the work of discovering a witness. [pcc:unverified]

| How the target is supplied | Quantity | Bound |
|:---|:---|---:|
| One whole target input | Internal dimension, probability at least 99.9% | At least 133,924,218,150 |
| 62 target bits, layout chosen before the seed | Internal dimension, probability at least 99% | At least 6,673,376 |
| Uniform nonzero target fixed first, distinct labels | Mean maximum edge rank | 43.620934 to 43.906613 |
| Uniform nonzero target fixed first, repeats allowed | Mean maximum edge rank | 43.620934 to 55.424806 |

All cases keep each signed label in one input. Probabilities are over accepted models. The last two rows average over both the model and an independent uniform nonzero target, including misses. They apply to the binary witness indicator. None estimates seconds. [pcc:unverified]

![The 99 percent lower bound is weakest at a balanced 31-bit split. Each point concerns a layout fixed before the seed.](cuts.png)

[Vector chart](cuts.svg) · [Calculation](rank.cpp)

For scale, materializing a single dense vector with 133,924,218,150 eight-byte elements would need more than one trillion bytes. This charge applies only if that many entries are actually allocated. Rank alone gives no memory lower bound for an implicit or streamed representation. The [existing four-sum check](../p61_dickson_m7_20261127/REPORT.md) counts work for a different selector and arity. There is no matched P-61 timing here. [pcc:unverified]

## Definitions and scope

Use the [polynomial-label experiment](../p61_polynomial_labels_20261215/REPORT.md) with $p=2^{61}-1$ and supplied prime group order $r=2305843010027268529$. On the public P-61 curve a uniform polynomial of degree at most 13 assigns abscissae to $h=1456$ labels. Any 14 distinct evaluations are independent uniform. Keep injective seeds with the parent weight. Each of the $b$ lifting labels then gives two opposite points. In an ordered legal word, every new summand after the first differs from both signs of the running sum. Thus all partial sums are nonzero. [pcc:unverified]

Define the indicator tensor to have one input for each of the seven ordered signed labels. A further input is the claimed sum. It can be a single symbol or an injective 62-bit encoding of the nonidentity targets, including the ordinary abscissa and sign encoding. Unused codes, invalid words and wrong sums have value zero. We consider the distinct-label restriction and the full legal predicate. The coverage argument in #8366 already uses only distinct-label words. Restricting a query to these words would require checking distinctness. [pcc:unverified]

Use exact trees of tensors over a field, leaves at the inputs and degree three internally. For an edge, put all inputs on one side in the row index of a matrix and the others in its column index. An internal edge of dimension $D$ gives a sum of $D$ outer products by cutting that edge, so its matrix rank is at most $D$. This is a statement about the full indicator. A scalar count, a single selected witness, an arbitrary cyclic network or a tree splitting the bits of a label is outside this model. See [Markov and Shi, Definition 3.3 and §4](https://arxiv.org/abs/quant-ph/0511069) and [Vidal, equations (2)–(3)](https://arxiv.org/abs/quant-ph/0301063) for related network and bipartition notions. [pcc:unverified]

### Accepted seeds

Write $\theta=(r-1)/(2p)$, $\beta=2\theta$, $\mu=h\theta$, and $(n)_k=n(n-1)\cdots(n-k+1)$. The weight is zero on any coordinate repeat and otherwise equals

$$c(b)=\min(2,\max(0,1+\lambda(b-\mu))),\qquad
\lambda=2\sum_{i=0}^5\frac1{\mu-i}+\frac2{\mu-6.5}-\frac1{\mu+1}.$$

Denote the actual weight by $w$, its raw mean by $\alpha$. Acceptance uses $w/2$, so the new density is $w/\alpha$. Positive weight forces $b\ge673$. The moment calculation below gives $\alpha\ge a\ge0.998386$. All bounds use the exact $a$ defined below. [pcc:unverified]

## Whole target input

At the internal vertex adjacent to the target, one of the two other branches contains $j$ of the seven label slots with $4\le j\le6$. On that branch prescribe any $j-4$ distinct signed labels and vary four others with distinct unused labels. There are at least $16\binom{671}4$ such signed subsets. Let $C_k$ count unordered pairs of different signed $k$-subsets of distinct labels having equal group sum. Removing duplicate partial sums and zero leaves at least $16\binom{671}4-C_4-1$ rows with different partial sums. [pcc:unverified]

Each such row can be chosen extendible to a legal word. For a distinct-label subset of nonzero sum $S$, an ordering with legal additions exists. With at least three points, choose a last point outside $\{S,S/2\}$ and recurse. With two points distinct abscissae suffice. Put this order in the prescribed slots from left to right. Before the first free slot the prefix is legal. At a free slot choose an unused signed point preserving legality there and through the next consecutive run of prescribed slots. At each step at most two choices fail, since the free point enters the running sum just once. At most 14 exclusions face at least $2(b-6)$ available signs, reserving all prescribed labels. [pcc:unverified]

For each chosen row use its completion and the corresponding target as a column. All off-diagonal entries vanish since the branch sums differ. This identity minor survives even when repeated-label words are allowed. The bound works simultaneously for every tree, including a tree chosen after seeing the seed. [pcc:unverified]

For completeness, let $\rho=-1/(r-1)$ and $q_n=(1+(r-1)\rho^n)/r$. Signed subsets of size $k$ sharing $i$ indices and disagreeing on $d$ shared signs have $2(k-i)+d$ active terms in their difference. The [sign-averaging recurrence](../p61_polynomial_labels_20261215/REPORT.md#the-model-and-the-exact-collision-identity) gives

$$\mathbb E C_k=\tfrac12\binom hk\sum_{i=0}^k\binom ki\binom{h-k}{k-i}
\beta^{2k-i}\sum_{d=0}^{i}{}'\binom id q_{2(k-i)+d}.$$

The prime omits $i=k,d=0$. This raw calculation includes repeated abscissae. Multiplication by $2/a$ bounds the accepted expectations by 0.116 for $C_3$ and 15,272.809 for $C_4$. Markov at 1,000 times the unrounded four-subset bound gives the first row of the table. [pcc:unverified]

## Splitting the target bits

Fix the encoding and topology before drawing the seed. Removing the target leaves and suppressing degree-two vertices gives a tree on seven labels. There is a cut with three labels on one side and four on the other. Indeed, at a centroid each branch contains at most three labels, and some branch must contain three. Choose a corresponding original edge in advance. [pcc:unverified]

View either side as rows, with $j=3$ or 4 signed labels and $X$ possible codes for the target bits on that side. Mark only the distinct-label legal entries. The number $e$ of marks satisfies

$e\ge L(b)=128(b)_7\frac{b-7}{b-2}$

since the second distinct label is always legal and at positions three through seven at most two signed choices are forbidden. The successive fractions telescope. For the full predicate restrict the matrix to assignments internally distinct on each side. Cross-side repeats may still contribute unmarked entries. Each row has at most $F_j(b)=2^{7-j}(b)_{7-j}$ nonzero entries since completing the labels fixes the target. [pcc:unverified]

Let $P_j$ count ordered marked pairs in the same column whose varying signed tuples are not permutations of each other. The sum of squares of marked column sizes is at most $j!e+P_j$. By Cauchy–Schwarz there are at least $e^2/(j!e+P_j)$ marked columns. Basis rows must cover all these columns in the full restricted matrix. Therefore

$$\operatorname{rank}\ge\frac{L(b)/F_j(b)}{j!+P_j/L(b)}.$$

This uses support size. Filling entries can lower rank, as filling the two missing positions of the two-by-two identity illustrates. [pcc:unverified]

### Bounding projected collisions

For the expectation, drop legality but retain the distinct labels in each word and the two nonzero sums. At most $7+j$ coordinates are used. For a fixed overlap pattern, average the free signs on the union of labels, keeping the relative signs on shared indices fixed. After requiring lifts, each free point is independent uniform among the $r-1$ nonzero points. Nonpermutations give two independent coefficient vectors over the prime-order group. Indeed, the common complementary slots force any proportionality factor to be one, and distinct labels then force identical signed multisets. [pcc:unverified]

Condition on all points except two giving an invertible minor. For each ordered pair of target values there is at most one pair of remaining points. At most $(r-1)X$ target pairs agree on the complementary code. Their conditional probability is at most $X/(r-1)$. There are $(h)_7$ first label lists. If the new $j$-tuple reuses $k$ labels from the old one, choose its $k$ positions, their ordered assignments and relative signs, then the remaining fresh labels. Every new free label contributes a factor $\beta$ for signs and lifting. Remove the $j!$ permutations. Thus $\mathbb E P_j\le X T_j$, with

$$T_j=\frac{(h)_7\beta^7}{r-1}
\left[\sum_{k=0}^j\binom jk(j)_k 2^k(h-7)_{j-k}\beta^{j-k}-j!\right].$$

Under acceptance, $\mathbb E_{\rm acc}(P_j/w)\le XT_j/a$. Markov bounds $P_j\le wXT_j/(a\epsilon)$ except with probability at most $\epsilon$. Define $A_j=\min L(b)/F_j(b)$ and $H=\max c(b)/L(b)$ over integers $673\le b\le1456$. With that probability guarantee the rank is at least

$$\frac{A_j}{j!+HXT_j/(a\epsilon)}.$$

If the three-label side has $i$ target bits, choose in advance the stronger of the two bounds at $(j,X)=(3,2^i)$ and $(4,2^{62-i})$. No intersection of two events is needed. At $\epsilon=0.01$ the weakest of the 63 choices occurs at $i=31$. The resulting guarantee applies to **each preselected layout**. It gives no simultaneous assurance over encodings or layouts chosen from the seed. [pcc:unverified]

For the growing family with $h=\Theta(p^{1/7})$, $r=\Theta(p)$ and a target code space of size $O(p)$, select the side with $X=O(\sqrt p)$. Here $A_j=\Theta(h^j)$, $H=O(h^{-7})$, $T_j=O(h^{7+j}/p)$, and $a$ stays bounded below. For any fixed positive failure allowance the dimension is $\Omega(\min(h^j,\sqrt p))=\Omega(p^{3/7})$. This limits an explicitly materialized index in this model. It does not limit a different contraction or a target-specialized procedure. [pcc:unverified]

## Fixing a uniform nonzero target before forming the matrix

For each seed and target let $K$ be the maximum edge flattening rank on any chosen trivalent tree on the seven labels. The topology may depend on both. We now consider the ordinary indicator with entries zero or one. Put $W_j=2^j\binom bj$. Let $D$ count signed seven-subsets for which at least one order fails a chord test. A good subset has nonzero sum and contributes every ordering. For each of seven next points, a failure after two to six previous terms requires one of two signs of their sum to equal that point. Steps with one preceding term cannot fail on accepted seeds. The raw sign average bounds the probability of each such equation by $1/(r-1)$. With $R=\binom h7\beta^7$,

$$\mathbb E_{\rm acc}D\le\frac{2\cdot798 R}{a(r-1)},\qquad
798=2\cdot7\sum_{i=2}^6\binom6i.$$

For a fixed nonzero target, each good subset giving that target contributes at most $\binom7k\le35$ rank-one rectangles on a cut with $k$ slots on one side. Once its two submultisets are specified, their orderings vary independently. Distinct subsets have disjoint word entries, so the indicator is a sum of these rectangles and the exceptional individual entries. Each bad subset costs at most $7!$ entries over all targets. [pcc:unverified]

Conversely every three-four cut admits an identity minor from distinct pairs of compatible partial sums of good subsets. Every good subset gives 35 pairs of signed subcollections. The number of distinct sum pairs for a target is independent of the three slot positions. Across all targets the loss from duplicate pairs is at most $C_3W_4+C_4W_3$, by $uv-1\le\binom u2v+\binom v2u$ for positive multiplicities $u,v$. Different partial sums at the same target give zero entries off the diagonal, even with repeats. Thus, writing $\sum_T$ for the sum over all nonzero targets, for the distinct-label indicator we get [pcc:unverified]

$$35(W_7-D)-C_3W_4-C_4W_3\le\sum_T K\le35W_7+5040D.$$

This sandwiches a target-dependent choice of tree, since for each target the lower construction works for every three-four cut and the upper construction works for every cut. For the expectation, bound $W_3,W_4$ in the loss by their values at $h$ and use the earlier collision estimates. [pcc:unverified]

### Repeated labels

The lower minor remains. For an upper bound, each additional signed multiset has one target and at most 35 splits into submultisets on a cut. Within each split the smaller side has at most $3!=6$ distinct orderings. Even allowing arbitrary legality restrictions, its block has rank at most six. Charge 210 per multiset. With exactly $j$ unsigned labels the number of multisets is $g_j\binom bj$, where

$$g_j=\sum_{i=0}^j(-1)^{j-i}\binom ji\binom{2i+6}7.$$

This is inclusion-exclusion over missing labels. Add $210\sum_{j=1}^6 g_j\binom bj$ to the upper bound for $\sum_T K$. The ledger checks the full count including $g_7=128$ against $\binom{2b+6}7$ for every $7\le b\le1456$. Charging individual repeated words instead would only yield 227.152530 for the mean. [pcc:unverified]

### Moments for the accepted distribution

For any polynomial $f$ of degree at most six and $0\le j\le7$,

$$\mathbb E\left[\binom bj f(b)\right]=\binom hj\theta^j\,\mathbb E f(Z_j),
\qquad Z_j=j+\operatorname{Bin}(h-j,\theta).$$

Expand the binomial coefficient as a sum over $j$ chosen labels. Conditioning on these lifts, each further product of at most six different lift indicators has its independent expectation. Only those polynomial moments are replaced. [pcc:unverified]

The clipping error at $1+t$ is bounded by $(5^5/6^6)t^6$, by maximizing $(u-1)/u^6$ for $u\ge1$. Define $E_j=(5^5/6^6)\lambda^6\mathbb E(Z_j-\mu)^6$, $\delta=\binom h2/p$ and $u_j=1+j\lambda(1-\theta)$. Removing duplicate seeds costs at most $2\delta\binom hj$ in the numerator. Consequently [pcc:unverified]

$$\frac{u_j-E_j-2\delta/\theta^j}{1+E_0}
\le \frac{\mathbb E_{\rm acc}\binom bj}{\binom hj\theta^j}
\le\frac{u_j+E_j}{1-E_0-2\delta}.$$

Here $a=1-E_0-2\delta$. Use $j=7$ for $W_7$ and $1\le j\le6$ for repeats. Divide the averaged sum bounds by $r-1$. Marginal low rank is consistent with many targets having no witness. These figures give no construction cost for even one nonzero entry. [pcc:unverified]

## Reproduction

The [binary matrix checks](tiny.rs) cover all 65,536 binary four-by-four matrices and 19,683 three-by-three matrices with absent, marked and unmarked entries. Adding entries lowered rank in 2,418 marked cases over $\mathbb F_2$. The order-13 cyclic control checks 12,000 legal four-letter words, 3,600 with distinct labels, across all 16 allocations of target bits and all 12 fixed nonzero targets. It exercises the support bounds and demonstrates why rank monotonicity would fail. [pcc:unverified]

Run `sha256sum -c SHA256SUMS` and `./replay.sh` with Bash, GNU utilities, recent Rust, g++ and GMP development headers. The [rational program](rank.cpp) uses factorial moments, with optimized and checked builds compared against the same two CSVs. In the rank ledger divide each endpoint by its scale. The split index is the number of target bits on the three-label side. The unrounded arithmetic is used throughout. [pcc:unverified]

The support, projection and averaging arguments are written proofs pending review. They have no Lean certificate. Nothing here constructs the finite counting network, settles the original Dickson case or establishes a cold comparison. [pcc:unverified]
