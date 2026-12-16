# Recovering a witness from an integer-weighted count

15 December 2026 · [PR #8367](https://github.com/isogeny-labs/crypto/pull/8367) · [Call and width bounds](costs.csv) · [Boolean checks](tiny.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed result.** The narrow rule for the [P-61 polynomial model](../p61_polynomial_labels_20261215/REPORT.md) has a ceiling of **4,705 expected evaluations**, with at most 85 bits per returned integer. Packing eight trials gives 1,125 expected evaluations but needs up to 29,232 bits per answer. Both require a richer evaluator than an ordinary count. The finite cost of that evaluator remains unknown. [pcc:unverified]

![Upper bounds on expectations at the label count minimizing each rule's call bound. Each bar scale begins at zero.](costs.png)

[Vector chart](costs.svg) · [Exact calculation](costs.cpp)

| Rule | Labels | Setup tests | Plain calls | Weighted calls | All calls | Bits per answer |
|:---|---:|---:|---:|---:|---:|---:|
| Prefix | 1,003 | 2,096 | 46,105 | 0 | 46,105 | 78 |
| Narrow | 1,456 | 3,000 | 1,394 | 3,311 | 4,705 | 85 |
| Wide, one trial | 1,586 | 3,260 | 0 | 2,794 | 2,794 | 3,654 |
| Wide, two | 1,704 | 3,496 | 0 | 1,801 | 1,801 | 7,308 |
| Wide, four | 1,795 | 3,678 | 0 | 1,313 | 1,313 | 14,616 |
| Wide, eight | 1,842 | 3,772 | 0 | 1,125 | 1,125 | 29,232 |

The label sizes minimize separate unrounded **call bounds** over integers 420 through 4,096. Counts round upper bounds on expectations upward, including misses and retries. The last column is a worst-case unsigned width. There is no measured speed ratio. [pcc:unverified]

At a shared 1,003 labels, setup and draws are unchanged. The ceiling falls from 46,105 ordinary calls to 9,178 mixed calls with the narrow rule. The total charged output falls from 2,066,578 to 715,819 bits. This second comparison holds the underlying solution sets fixed. The two kinds of evaluation may have very different latency. [pcc:unverified]

## A search problem on bit strings

Let $S$ be any subset of the $U=2^s$ unsigned $s$-bit strings, $s\ge1$. Assume direct membership verification and an exact integer evaluator for $\sum_{x\in S} f(x)$ for the specified weights. Each string has multiplicity one. We seek either a verified member or a certificate of emptiness. Lexicographic minimality is unnecessary. In [#8366](../p61_polynomial_labels_20261215/REPORT.md), a string specifies seven ordered labels with signs, including leading zeroes. Accepting a seed requires distinct label coordinates, and the chord conditions force the other variables. [pcc:unverified]

The methods are motivated by [Valiant and Vazirani](https://doi.org/10.1016/0304-3975(86)90135-0) and [Mulmuley, Vazirani and Vazirani](https://doi.org/10.1007/BF02579206). The hash law here is elementary. Images of distinct strings need not be pairwise independent. See [Vadhan §3.5.2](https://people.seas.harvard.edu/~salil/pseudorandomness/pseudorandomness-Aug12.pdf) for the definition. [pcc:unverified]

### A bound on a second image

Choose a uniform odd $a$ modulo $U$ and an independent uniform $b$. Put $Y(x)=ax+b\bmod U$. This permutation costs $2s-1$ fresh random bits. Given $Y(x)=u$, the multiplier remains uniform by the shift. For $x'\ne x$ let $v$ be the exponent of two in $x'-x$. The displacement is uniform over residues of valuation $v$, so $Y(x')$ is uniform in the class $u+2^v\bmod 2^{v+1}$. [pcc:unverified]

If $u<q$ for a power of two $q\le U$, the chance that $Y(x')<q$ is zero for $q\le2^v$ and exactly $q/U$ otherwise. In the first case two distinct numbers below $q$ cannot have such a difference. In the second the interval consists of whole periods of the residue class. This bound also holds when the first image is restricted to any smaller subset of that interval. [pcc:unverified]

## Narrow rule with a known count

Obtain $N=|S|$ once. Zero proves a miss. Otherwise choose the largest power of two $q$ satisfying $3Nq\le2U$, or take $q=1$ when none exists. For each independent permutation request

$$Z=\sum_{x\in S,\ Y(x)<q}(q+Y(x)).$$

The range $q\le Z<2q$ certifies a unique selected image $Z-q$. Invert the permutation and verify the string. Any other result leads to a fresh trial. An empty selected interval alone says nothing about emptiness of $S$. Since $Z<2qN\le2U$, both the ordinary and weighted results fit $s+1$ bits. [pcc:unverified]

When the inequality admits a choice, $\mu=Nq/U$ lies in $(1/3,2/3]$. Sum the disjoint singleton events, using the preceding conditional bound and a union bound on the $N-1$ competitors. The singleton probability is at least $\mu(1-(N-1)q/U)\ge2/9$. In the fallback case the selected interval has one slot and success probability $N/U>2/3$. Each hit therefore needs at most $9/2$ additional evaluations in expectation, uniformly in $S$. [pcc:unverified]

## Wide rule without an initial count

Partition the image into $I_0=\{0\}$ and $I_j=[2^{j-1},2^j)$ for $1\le j\le s$. Write $l_j=\min I_j$. Set $d_0=0$ and $d_j=1+j(j-1)/2$ for $j\ge1$. For each image $y=Y(x)\in I_j$ add the positive integer

$$2^{d_j}\big(1+2(y-l_j)\big).$$

The sum $Z$ vanishes exactly on a miss. Otherwise find the number of trailing zero bits. If it equals some $d_j$, strip those zeros, read the low $\max(1,j)$ bits as $v$ and try the inverse image of $l_j+(v-1)/2$. Keep it only after direct verification. If the offset is invalid or verification fails, try fresh randomness. [pcc:unverified]

When the first occupied interval contains a single string this succeeds. Its payload is odd and fits the allocated bits. All later contributions are divisible by the next power $2^{d_j+\max(1,j)}$. On ties, a carry can imitate a later interval. For example at $s=3$ with the identity permutation, $\{2,3\}$ gives $4+12=16$, which decodes to 4. This is why a direct check is mandatory. [pcc:unverified]

### A single trial succeeds with probability at least one third

On any hit choose $k$ for the proof with $z=N2^k/U\in(1/2,1]$. For $j=0$ the chance that zero occurs is $N/U$. For $1\le j\le k$ the chance of exactly one point in $I_j$ and none earlier is at least

$$\frac{N2^{j-1}}U\left(1-\frac{(N-1)2^j}U\right).$$

Condition on that point and apply the second-image bound to the whole prefix. These events are disjoint. Summing gives

$$z-\frac23\left(1-\frac1N\right)\left(z^2-(N/U)^2\right)
\ \ge\ z-\frac23 z^2\ \ge\ \frac13.$$

The last inequality follows from concavity and the two endpoints. The evaluator never needs $N$ or $k$. [pcc:unverified]

### Exact width and independent repetitions

The largest possible sum is attained with all strings. In interval $j\ge1$ the odd payloads add to $(2^{j-1})^2$. Therefore

$$Z\le1+\sum_{j=1}^s 2^{d_j+2j-2}<2^D,\qquad D=s+s(s+1)/2.$$

The exponents strictly increase, and the last is $D-1$. This proves tight unsigned width over arbitrary sets. Combine $t$ independent trials in an answer $\sum_{i=0}^{t-1}2^{iD} Z_i$ of width $tD$. The disjoint fields can be read separately without overlap. The chance of at least one recoverable singleton is at least $p_t=1-(2/3)^t$. This needs independence of the permutations across trials, including after a failed batch. The expected number of evaluations on a hit is at most $1/p_t$. Process fields in order and stop at the first verified member. The expected number of attempted candidate checks per hit stays at most three, even though a whole batch has already been computed. [pcc:unverified]

## Accounting and applicability to the P-61 model

Write $R,M$ for the [parent bounds](../p61_polynomial_labels_20261215/REPORT.md#setup-block-retries-and-witness-charges) on expected successful rows and misses including block retries, and $A=R+M$. Charge identity draws as one call even though they can be skipped. The following are upper bounds on expectations. The bits count the allocated unsigned results with the usual shrinking width for a prefix count. [pcc:unverified]

| Rule | Plain calls | Weighted calls | Returned bits |
|:---|---:|---:|---:|
| Prefix | $A+sR$ | 0 | $(s+1)A+s(s+1)R/2$ |
| Narrow | $A$ | $9R/2$ | $(s+1)(A+9R/2)$ |
| Wide with $t$ trials | 0 | $M+R/p_t$ | $tD(M+R/p_t)$ |

After fixing $i$ bits, a count is at most $2^{s-i}$, which explains the prefix width. Narrow draws use at most $(2s-1)9R/2$ expected hash bits. Wide draws use at most $(2s-1)t(M+R/p_t)$. The full [cost ledger](costs.csv) includes these and candidate checks. At the respective call minima the narrow and eight-trial rules budget up to 552,900 and 1,502,096 expected fresh hash bits. Their total answer budgets are 399,883 and 32,866,209 bits. These numbers exclude the evaluator's internal data. A modular inverse, bit extraction, forward point checks and checked row construction also cost work. [pcc:unverified]

A useful comparison at fixed $h$ is possible under a simple pricing assumption. Suppose every one of the $s$ parent child queries costs at least $c$ and each extra narrow trial costs at most $d$, including hash construction and decoding. Then $9d/2<sc$ suffices to lower the expected **witness search** cost on a hit before final verification. At $s=84$ the sufficient ratio is $d/c<56/3$. This only compares that stage. Setup, common initial counts, final verification, dependence on the retained witnesses and subsequent linear algebra must be accounted for separately. A ceiling on the parent calls cannot serve as a lower bound on their running time. [pcc:unverified]

### How the network changes

[Kaarelson v2, Definition 2.2 and §2.3](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) allow integer weights and charge their bit bound $B$ and local evaluation time. The [parent argument](../p61_polynomial_labels_20261215/REPORT.md#a-conditional-extension-of-the-counting-argument) assumes the paper's Hypothesis (E). A Boolean prefix counter alone does not provide this interface. The following construction explains the conditional reduction. [pcc:unverified]

1. Copy the ordered label and sign bits into a canonical unsigned integer $x$. Enforce $ax+b=y+2^s q'$ over the integers with $0\le y,q'<2^s$. This is one more quadratic identity per active permutation. Both outputs are uniquely forced. Use digit decomposition for the fixed large factors just as in the parent network.
2. For the narrow case, require the high image bits to vanish so that $y<q$. Supply the contribution $q$ plus one term $2^i$ for each set bit $i$ of $y$. A path of local choices selects exactly one of these terms. A single state bit records whether a choice has already been made and a terminal test requires one choice. Each choice has a unique state path. The weighted sum over paths is exactly $q+y$.
3. For a wide trial, scan image bits from high to low. A transition at the first set bit selects the factor $2^{d_j}$, and a fully zero image uses factor one. On the remaining lower bits use the same single-choice path, with one constant term of value one and an optional $2^{i+1}$ at each set bit $i$ below the leading bit. This implements the odd payload exactly. For $t$ trials, branch on one of $t$ indices and apply $2^{iD}$ in branch $i$. Transmit the index to choose the fixed hash constants in the digit checks. The index is summed over once. No other branch carries free variables. [pcc:unverified]

For fixed $t$, this adds $O(s)$ bits of communication for local choices, digit copies and comparisons. The extra identity uses the parent's two-stage multiplication argument since $s=O(L)$ with $L=\lceil\log_2 p\rceil$. The constants in the bounds on shared bits and cluster weight may change. With canonical state tests, a valid local product uses at most one nontrivial branch shift, interval shift and payload term. Even bounding each factor separately by a polynomial number of bits and summing their widths over the network gives polynomial $B$. Local computations, including reading and writing weights, remain polynomial in $L$ for fixed $t$. [pcc:unverified]

At fixed engine level the table bound becomes $\lceil 2gP/K\rceil+g^2 B$. Its polynomial growth only adds $O_\ell(\log L)$ to the logarithm of the cost in the parent proof. One may need a different fixed level for the larger communication constants. Thus under (E) the conditional expected $O(p^{2/7}\operatorname{polylog}p)$ bound persists. The required clustering still fails at $L=61$. This is a proposed network proof without a Lean certificate. The formal obligations include the weighted path semantics, isolation and conditional stopping arguments. [pcc:unverified]

### What stays in the cold comparison

Keep the accepted polynomial seed fixed during retries. All auxiliary permutations are fresh, independent of the concealed row coefficients. A verified witness may differ from the least witness. The parent retry proof uses only that witness choice and dependency selection do not read the concealed coefficients, so the zero-denominator probability remains $1/r$. Charge rejected seeds, accepted table construction, random point draws, all evaluations on failures, all auxiliary trials, decoding, row verification, expected quadratic sparse dependency work, retries and final verification. None of the resulting call counts establishes a finite execution time. [pcc:unverified]

## Offline controls

The [Rust control](tiny.rs) exhausts every Boolean solution set on one through four bits and every odd affine permutation. Across 8,396,936 pairs it checks both isolation rates, the exact width, empty sets, singleton decoding and membership. There were 180,352 raw candidates outside their sets. At four bits the minimum narrow singleton count was 40 of 128 permutations, and the minimum first-interval singleton count was 86 of 128. The full-set answer 8,467 needs all 14 bits. Packing two fields uses shifts $b$ and $b+1$ to test the arithmetic. The probability argument requires independent draws for the actual batches. [pcc:unverified]

The [exact calculator](costs.cpp) reuses pinned [parent arithmetic](../p61_polynomial_labels_20261215/bounds.cpp). It reproduces the parent minima and minimizes both evaluation and output bounds over the full label range. The separate minimum output calculation was added after the call comparison. It favors 1,024 labels for the prefix rule and leaves the new rules' choices unchanged. [pcc:unverified]

Run `sha256sum -c SHA256SUMS` and `./replay.sh` with the parent directory alongside this one. The script checks the parent source hash, builds optimized and checked controls, and compares both CSVs byte for byte. Bash, GNU utilities, recent Rust, g++ and GMP development headers suffice. No S3 or external data are needed.
