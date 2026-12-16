# One coordinate parameter for a seven-sum witness

15 December 2026 · [PR #8383](https://github.com/isogeny-labs/crypto/pull/8383) · [Ledger](ledger.csv) · [Small groups](toy.csv) · [Weight checks](weights.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed deterministic reduction.** One ordinary count certifies a miss. For a hit we need weighted sums on four to seven slots. Every slot gets the same weight $1/(1-zd_i)$ on either sign of axis $i$. The only weight parameter is $z$. On the public P-61 alphabet at most **4.562431 calls per uniform nonidentity draw in expectation** suffice for one witness. No supported input is discarded. [pcc:unverified]

![Additional calls per distinct mixed row. Colors show the slot counts for the total bound. The one-row bar illustrates the length-seven case.](cost.png)

[Plot source](cost.svg) · [All 486 bounds](charge.csv) · With one row, at most eight additional calls suffice. The largest ratio in this accounting is 50.5 at 34 rows. The algorithm needs no advance knowledge of the row count. [pcc:unverified]

### The cost tradeoff

[PR #8382](../p61_dickson_buckets_20261215/REPORT.md) used independent signed weights and 10-bit answers, with some real hits lost. The new argument uses the coordinate field and wider answers. Two implementations checked the entire P-61 array of **3,303,828 weights**. Computing an endpoint sum with those weights remains the missing work. The tests of complete recovery use small cyclic groups. [pcc:unverified]

## Start with the shortest odd length

Use a supplied prime-order group of order $r>7$ with a symmetric alphabet of $q=2b\ge4$ distinct nonzero letters $\pm a_i$. The [P-61 test curve](../p61_dickson_m7_20261127/REPORT.md) has $p=2^{61}-1$, $r=2305843010027268529$, $b=486$ and $q=972$. The signed letters are the rational lifts of the Dickson-root abscissae. Use distinct nonzero tags $d_i=x(a_i)-c$ in $\mathbb F_p$, choosing $c$ outside the abscissae. Here $c=0$ works. Assume $q^6<p$ and $15b<p$, both true here and eventually for $q=O(p^{1/7})$. [pcc:unverified]

For a residual point $u$, including the identity, the requested response in $\mathbb F_p$ is
$$B_m(u,z)=\sum_{P_1+\cdots+P_m=u}\ \prod_{j=1}^m(1-zd_{i(P_j)})^{-1},\qquad 4\le m\le7.$$
The sum includes all ordered words, with repetitions and opposite pairs. Neither sign is preferred. Exclude parameters making any denominator zero. At $z=0$ this is an integer count without wrap, since the last letter is forced and $q^{m-1}<p$. [pcc:unverified]

### One screen and a smaller problem

1. For $t\ne0$ obtain $B_7(t,0)$. Subtract the pure word if $7a=t$ for some letter $a$. There is at most one. Zero now certifies absence of a mixed word. [pcc:unverified]
2. On a hit look for a length-one or length-three word, in that order. Store one pair per sum in a sorted dictionary and scan the first letter of a triple. If neither works, test $B_5(t,0)$ and use length five if positive. Otherwise retain length seven with its pure exclusion. [pcc:unverified]
3. Recover a word at this length. Shorter words become mixed seven-letter words by adding opposite pairs. Apply the [whole-word construction](../p61_chord_support_20261215/REPORT.md) to obtain a legal chord order, allowing replacement. Verify the actual word and use its actual row. [pcc:unverified]

A shortest word has **no opposite pair**, since removing it would give a shorter allowed odd word. This also holds for every completion of a prefix of such a word. It is the reason the number of different rows controls the work. [pcc:unverified]

## Why at least one coordinate survives

Keep a prefix with at least one valid completion, and let $m$ be its unfilled length. The residual point is the original input minus the prefix sum. Subtract the pure contribution at every parameter if the starting length was seven and the prefix still permits that pure word. Its remaining weight is $(1-zd_i)^{-m}$. No pure correction applies to a shorter starting length. [pcc:unverified]

Let $C$ be the positive remaining count at zero. The net of a word records positive occurrences minus negative occurrences on each axis. Write $k$ for the total number of different mixed seven-letter nets at the original input. The completion multisets inject into those nets. Indeed there is no internal cancellation, the prefix is fixed and padding by opposite pairs does not change the net. There can be many orderings per multiset. [pcc:unverified]

### The reduced fraction

For each remaining multiset $v$, write $e_i(v)$ for the unsigned count on axis $i$ within the remaining slots and $c_v$ for the number of remaining orders. Its corrected rational sum is
$$F(z)=\sum_v\frac{c_v}{\prod_i(1-zd_i)^{e_i(v)}}=\frac{P(z)}{Q(z)}.$$
Before cancellation a common denominator has exponents $\max_v e_i(v)$. Its degree is at most $m\min(k,b)$, by summing over the multisets or the axes. Each term has denominator degree exactly $m$. Hence in reduced form
$$F(0)=C\ne0,\qquad \deg P\le\deg Q-m,\qquad m\le\deg Q\le m\min(k,b).$$
Cancelling a common factor preserves the degree gap. The numerator cannot be zero. Therefore at least one pole remains, and **every** pole is $1/d_i$ for an axis actually used in some completion. Several other axes may disappear. [pcc:unverified]

If all completions have one multiset, the denominator has degree $m$ and the numerator is a nonzero constant. Factoring the denominator and trying its at most $2^m$ sign patterns suffices. Every candidate is checked for the residual sum and the pure exception. [pcc:unverified]

## Two ways the obvious decoder can fail

Take the cyclic group of order 1009 with axes $1,10,100,20,90$ and endpoint 111. The only shortest odd multisets are $(1,10,100)$ and $(1,20,90)$, each with six orders. The [test](poly.rs) enumerates all signed triples. Work over $\mathbb F_{1000003}$ and assign tags $1,2,3,4,e$ in axis order. Then
$$F(z)=\frac6{1-z}\left(\frac1{(1-2z)(1-3z)}+
\frac1{(1-4z)(1-ez)}\right).$$

### A missing axis

For $e=1/3$, the two terms in parentheses at $z=1$ are $1/2$ and $-1/2$. Both multisets use the first axis, yet its pole disappears. The other four poles remain. A recovery method that assumes that every used coordinate survives would fail here. [pcc:unverified]

### A larger gap

For $e=-3/2$, the leading quadratic coefficient after combining the terms in parentheses vanishes because $4e+6=0$. The numerator has degree one, and all five poles remain. Requiring a degree gap equal to three would reject the true interpolant. We only require a gap **at least** three. [pcc:unverified]

The first implementation also rejected a fully split denominator when its last constant factor was a unit different from one. The corrected checker accepts any nonzero constant. It reconstructs both examples for every covering trial through degree six. [pcc:unverified]

### Why work at the shortest length?

A single signed letter can be padded with three cancelling pairs to give the same seven-letter net on many different sets of axes. The common denominator of those presentations can use the entire alphabet even when there is just one net. Reducing the length before interpolation avoids paying for all such presentations. [pcc:unverified]

## Reconstruct and check a candidate

At each residual length $m\ge4$, start at $g=1$ and set $D=mg$. At a failed trial increase $g$ by $1+\lfloor(g-1)/32\rfloor$, capped at $b$. Use $N=2D-m+1$ distinct safe parameters starting with zero. Its answer is already known, so this takes $2D-m$ further calls **in total at that length**, reusing earlier samples. At most $14b-6$ nodes suffice, and at most $b$ field elements are excluded. [pcc:unverified]

### A stopped Euclidean algorithm

Let $A$ be the monic polynomial with these nodes as its roots and $S$ the degree-below-$N$ polynomial interpolating the answers. Run polynomial Euclid on $A,S$ until the first remainder
$$R=UA+VS,\qquad \deg R\le D-m,$$
allowing zero and starting with $S$ itself. The first multiplier $V$ is one. Each subsequent multiplier has degree $N$ minus the previous remainder degree, by the quotient recurrence. Thus $\deg V\le D$. This uses standard rational reconstruction, as in the [discussion of Euclidean sequences](https://www.texmacs.org/joris/gcd/gcd.pdf) and [#8381](../p61_dickson_moments_20261215/REPORT.md). [pcc:unverified]

If $\deg Q\le D$, then $QR-PV$ vanishes at every node. Its degree is at most $2D-m<N$, so it vanishes identically. Cancel the gcd **before** testing the sample denominators. The resulting fraction is precisely $P/Q$. At any trial reject zero, a bad fit, an insufficient gap or a denominator that fails to split on the allowed poles. A successful fit alone never certifies a witness. [pcc:unverified]

### Either finish or shorten

If the denominator has degree $m$, first try the sign patterns on its factors. When $g>1$ and this has not finished the word, try the first pole in axis order. Test each sign as next letter by a corrected unweighted count one length smaller. With three slots left, scan the dictionary instead. If the prefix permits a pure completion, require the first of the three letters to differ from the forbidden one. A mixed completion can always be reordered this way. [pcc:unverified]

Any verified continuation suffices. If neither works, increase the budget. By the first $g\ge\min(k,b)$ a pole must work or a direct fit already succeeded. For $k=1$ the direct trial suffices. Thus the retries do not require a supplied estimate of $k$. [pcc:unverified]

## Finite cost at P-61

The pair dictionary has [472,393 distinct sums](../p61_dickson_m7_20261127/REPORT.md) from 472,878 unordered proposals with repetition. Count setup separately. For a hit let $g$ be the first budget covering $\min(k,b)$ and $j$ its number of increases from one. The screen costs one call. For $k=1$ the worst total is eight extra calls, a five-slot count and seven samples at length seven. A shortest length of five uses six five-slot calls. Only the total in the first table row bounds all these cases. For $k\ge2$ the following bound on **additional** calls includes every residual length.
$$U(k)=1+\sum_{m=4}^7 m(2g-1)+6j.$$
The one is the initial five-slot check. Sign tests at three lengths can cost two calls each per increase, including on a trial with a spurious fit. Length four uses local triple checks. The first trial never spends sign-test calls. [pcc:unverified]

The [cost table](charge.csv) covers $k=1,\ldots,486$. From there $U$ is constant. Two [integer](ledger.rs) [checks](audit.cpp) give $U(k)\le\min(22011,50.5k)$. Put $D_0=r-1$ and use the [net upper bound](../p61_dickson_multiplicity_20261215/bounds.csv) $V=162661510119210228$ on $\sum_{t\ne0}k(t)$. Thus a uniform nonidentity draw costs at most $1+50.5V/D_0$ expected calls. [pcc:unverified]

### A block with one credit per hit

With independent draws and support size $H$, the mean number of draws to 487 credits is $487D_0/H$. Allow $487\cdot22011$ further calls. The last column includes the dependency retry multiplier $r/(r-1)$ and rounds up. [pcc:unverified]

| Support floor | Draws per block | Calls including retries |
|:---|---:|---:|
| [Census](../p61_dickson_multiplicity_20261215/REPORT.md), 390,292,604 | 2,877,188,894,626 | 2,877,199,613,983 |
| [Conditional](../p61_dickson_signs_20261215/REPORT.md), 3,000,000,000,001 | 374,315,182 | 385,034,539 |

These are upper bounds on expectations. The second line assumes the size hypothesis in #8380, since any sum on five different axes extends by an opposite pair. No independence of the actual endpoint multiplicities is used. [pcc:unverified]

## The public weight table

The [Rust path](weights.rs) uses the norm-one torus from #8355 and batch inversion. The [C++ path](weights.cpp) enumerates ten successive inverse images under $x\mapsto x^2-2$ from #8376 and uses individual inversions. Both restrict to lifting abscissae, sorted increasingly, and check each reciprocal. No group endpoint is used here. [pcc:unverified]

The consecutive parameters $0,\ldots,6797$ all worked. At each of them the Rust path also compared the product of $1-zx$ over **all** 1,024 Dickson roots with the recurrence
$$E_1=1,\qquad E_{2d}=E_d^2-2z^{2d}.$$
Indeed $E_d=z^dD_d(1/z)$ as a polynomial, including at zero. The two enumerators agreed on the [SHA-256 digests](weights.csv) of the axes, parameters and complete weights in row-major order, unsigned 64-bit big-endian. [pcc:unverified]

| Object | Entries | Storage as 64-bit words, bytes |
|:---|---:|---:|
| Abscissae | 486 | 3,888 |
| Parameters | 6,798 | 54,384 |
| Weights | 3,303,828 | 26,430,624 |

### Eager and incremental setup

An eager build writes more weight entries than $\lfloor p^{1/3}\rfloor=1321122$ at P-61. This comparison counts cells only. One may instead start with zero and seven more rows, 3,888 entries, sufficient for all first trials. Build further rows on demand, using one inversion and linear field work per row. No additional row is needed for a miss. The table can be shared between all lengths and all targets on that model. [pcc:unverified]

The full field reply budget averages at most 278.309 bits per draw. Using the separate [40-bit initial count](../p61_dickson_moments_20261215/REPORT.md) instead gives at most 257.309 bits if that interface is available. At P-61 a 13-bit row index and two arity bits suffice for each request, at most 68.437 bits on average, excluding endpoint encoding. These volumes say nothing about the internal cost of evaluating the sum. [pcc:unverified]

## Costs on a growing family

Let $h=\Theta(p^{1/7})$, $q=O(h)$ and $r=\Theta(p)$ be a supplied prime order. Assume the [model selection and coverage conditions](../p61_dickson_m7_20261127/PROOF_NOTE.md#an-observable-acceptance-rule-for-one-target) giving $O(h)$ expected uniform draws. Use fresh independent draws after choosing the model. The pole argument uses no injectivity census for short sums. [pcc:unverified]

### Charges outside the evaluator

- Sort the pair dictionary and the abscissae. Choose $c$ by testing the first $b+1$ field elements. Generate the shared nodes by avoiding the at most $b$ tagged poles. The entire weight array and dictionary cost $\widetilde O(q^2)$ bit work and storage, using indexed memory. [pcc:unverified]
- The first covering budget is $O(\min(k,b))$ on a hit. The increments equal $\lceil g/32\rceil$ before capping. The sum of all tried budgets is linear in the last one by geometric growth. There are at most four lengths. Ordinary polynomial interpolation, Euclid and gcd take $O(D^2)$ field operations per trial. Scan the allowed tags to split factors with multiplicity in $O(bD+D^2)$ operations by evaluation and division. Even a failed fit is fully charged. [pcc:unverified]
- Include table reads, sign trials, the triple scan, witness construction and group verification. Local work per draw is $\widetilde O(q(k+1))$, with $O(k+1)$ scalar calls. Uniformly over models the conditional mean of $k$ on each reached nonidentity draw is at most $q^7/(r-1)=O(1)$. Skip identity draws and charge their sampling. Summing over reached draws gives $O(h)$ expected scalar calls and $\widetilde O(h^2)$ local bit work. The tilde hides logarithms of $p$. [pcc:unverified]

### The full condition

Retain the original selector setup, sampling, [sparse linear algebra and replay](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost). Choose witnesses and a nonzero dependency independently of the hidden coefficients given the drawn points. Verify the dependency and the final result. The zero-denominator retry probability remains $1/r$. If **all** setup fits $O(h^{7/3})$ and each required scalar call including misses fits $O(h^{4/3})$ bit work, the conditional total is $O(p^{1/3})$. The scalar cost is open for the original Dickson alphabet. [pcc:unverified]

## Where the counting network applies

For the separate [degree-13 polynomial labels](../p61_polynomial_labels_20261215/REPORT.md), the new parameter needs no arbitrary weight lookup. Here is a proposed application of the [fixed-exponent Boolean lemma](../p61_fixed_exponent_20261215/REPORT.md) to that alternative. It uses $n=\lceil\log_2p\rceil$ and the same polynomial-cost address model. [pcc:unverified]

### Count exactly the requested words

Use accepted injective labels. Each slot chooses a label and an affine lift, allowing repetitions. The Horner steps and two curve equations of #8366 give canonical residues. Require **complete** group addition. The previous chord-only test would exclude terms. Add the new affine letter $(x,y)$ to a running sum with a point flag and coordinates $(X,Y)$. [pcc:unverified]

- If the flag indicates the identity, require zero input coordinates and return the new letter with its finite flag. Only a finite input uses the cases below. [pcc:unverified]
- For $X\ne x$ use the secant slope of #8366. For $X=x$ and $Y+y=0$ return the flagged identity with zero coordinates. Otherwise at $X=x$ the points coincide and $2y\ne0$. Enforce $(2y)l=3x^2+A$. For either slope set the finite flag and impose $X'=l^2-X-x$ and $Y'=l(X-X')-Y$. [pcc:unverified]

Use canonical equality checks and force every inactive auxiliary to zero. One may enumerate the constantly many branch lists separately and sum the disjoint counts. Pin the final point including its flag. For each slot compute $d=x-c$ and $s=1-zd$, then impose $sw=1\bmod p$ with canonical $w$. Exactly $w$ choices of a new integer satisfy $0\le v<w$. These independent choices give the product weight. Reduce the count modulo $p$. Before reduction the total is at most $q^{m-1}(p-1)^m<p^8$. [pcc:unverified]

There are constantly many quadratic checks with unique bounded quotients and digit comparisons. The [two-stage construction](../p61_fixed_exponent_20261215/REPORT.md#an-explicit-incident-budget) gives $O(n)$ total incident bits and $O(n^{3/4})$ maximum local width. Applying its lemma with exponent $1/7$ yields the earlier proposed $O(p^{2/7}\operatorname{polylog}p)$ total on the polynomial alternative. The constants need recomputing for these equations. The earlier [finite schedule](../p61_fixed_exponent_20261215/REPORT.md#which-branch-actually-runs-at-p-61) is prohibitive at 61 bits. Repeated squaring for the original growing Dickson predicate still costs quadratic incident bits in the literal construction. [pcc:unverified]

## Reproduction and negative controls

Run **sha256sum -c SHA256SUMS** and **./replay.sh** in this directory with the sibling studies present. The script verifies four pinned inputs and compares all five CSVs in two modes with Rust overflow checks and a second C++ build with undefined-behavior checks. It needs recent 64-bit Rust, Bash, GNU utilities, a C++20 compiler and OpenSSL and GMP development headers. Each executable has a 180-second and 2 GiB address-space limit. No S3 dependency. The [PDF builder](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### What the small examples verify

- The [cyclic checker](toy.rs) uses the eight fixed groups of [#8382](../p61_dickson_buckets_20261215/toy.csv), assigning axis tags in label order from one. It generated the ordinary sums by circular convolution and compared all **5,222,826 scalar cells** with signed multiset enumeration and multinomial weights. This fully tabulated oracle is only a control. [pcc:unverified]
- A separate enumeration of signed vectors through norm seven checked the supported inputs, their shortest odd lengths and the individual call bounds. Of 13,448 nonidentity inputs, 10,574 were exact misses. All 2,874 hits yielded a verified mixed word. The shortest lengths 1, 3, 5 and 7 occurred 50, 328, 906 and 1,590 times respectively. [pcc:unverified]
- The decoder made 3,826 trials. There were 2,439 direct completions, 688 reductions by a pole and 699 retries. The queries after the first counts totaled 30,768. The largest number of additional calls on one input was 73. The [two forced cancellation cases](poly.rs) are separate. These examples exercise mixed-word recovery. They do not execute a relation matrix or a cold curve solve. [pcc:unverified]

### Status

The P-61 component checks only the abscissae, nodes and reciprocal weights. No P-61 endpoint aggregate, matched one-target timing or speed ratio is reported. The proof depends on the cited selection, counting and sparse dependency arguments at the scopes stated. External review and formal certification are pending. The research-KB executable was unavailable. No benchmark record changed. [pcc:unverified]
