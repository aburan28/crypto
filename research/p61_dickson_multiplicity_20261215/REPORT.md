# Counting legal seven-term words on the P-61 Dickson base

15 December 2026 · [PR #8376](https://github.com/isogeny-labs/crypto/pull/8376) · [Census](spectrum.csv) · [Multiplicities](shapes.csv) · [Bounds](bounds.csv) · [Small groups](tiny.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Fixed-base result proposed for review.** Two independent computations find no repeated abscissa among **76,764,348** nonzero formal classes of norm at most three, paired by negation. This excludes every nontrivial signed relation of length at most six. Consequently the legal multiplicity of a *given* seven-term vector follows from two small integer lookups and a final-step test. The vector itself must still be found. [pcc:unverified]

![The range of counts per net vector before correcting the final step. Each point is a partition of the given norm. The pure sevenfold class has zero legal orderings and is shown separately.](shapes.png)

[Vector chart](shapes.svg) · [Definition of a legal word](../p61_chord_support_20261215/REPORT.md)

For an input uniform on the nonidentity points, the following expectations include misses. Orientations are counted separately. A row here means one signed coefficient vector. Rank can be smaller. [pcc:unverified]

| Per input | Lower bound | Upper bound |
|:---|---:|---:|
| Legal ordered words | 354.762522629574 | 354.762527227325 |
| Different legal rows | 0.070543184568 | 0.070543185036 |

A separate sumset argument gives at least **390,292,604** nonidentity outputs with legal words. Neither mean is the probability of a hit. The exact probability, the cost of finding a row and the matched cold timing remain open. No discrete logarithm or target query was evaluated. [pcc:unverified]

## One full ball, two computations

Use the public [Dickson fixture of #5289 and #8355](../p61_dickson_m7_20261127/REPORT.md), with $p=2^{61}-1$, equation $y^2=x^3-3x+B$, $B=$ 0x54aa66b458b77ec and supplied odd prime order $r=2305843010027268529$. There are 1,024 distinct roots of $D_{1024}(x)=0$, of which $b=486$ lift. Choose one orientation $P_i$ of each. Write $A=\{\pm P_i\}$ and $q=2b=972$. Let $\pi$ send the formal unit vector $e_i$ to $P_i$. Use integer vectors with norm $\|v\|_1=\sum_i |v_i|$. [pcc:unverified]

The [earlier pair census](../p61_dickson_m7_20261127/pair_spectrum.json) checks all norm-two classes up to sign. Extend the calculation by including the units and **all** net triples. Formal cancellations already appear at norm one. Fixing one sign on each support gives the following complete counts modulo negation. [pcc:unverified]

| Norm | Absolute magnitudes | Formula | Classes |
|:---|:---|:---|---:|
| 1 | 1 | $b$ | 486 |
| 2 | 2 or 1+1 | $b+2\binom b2$ | 236,196 |
| 3 | 3, 2+1 or 1+1+1 | $b+2b(b-1)+4\binom b3$ | 76,527,666 |

- [Quadratic construction](quadratic.cpp) takes ten inverse images under $x\mapsto x^2-2$. It checks the two quadratic roots for pairs of differing abscissae by construction, using the finite tangent value at a repeated label. Extend a distinct pair with a larger index. For repeated labels start with the double, then take all labels. With the same label discard the copy of the original unit. The two possible signs of the last point give both roots, irrespective of the chosen orientation of the pair.
- [Oriented construction](oriented.rs) uses the previous norm-one generator and its odd powers. For indices $k\le i\le j$ first orient the last two, with positive sign at $i$. Append either sign at $k$ unless $k=i$, when positive is forced. Every triple abscissa passes the earlier quadratic test. [pcc:unverified]

No pair abscissa is a root, so these extensions are finite. The nonzero ball has no repeated abscissa. Both digests in [the receipt](spectrum.csv) agree across the two programs. Points with the same abscissa are opposite or identical and no nonzero point is its own opposite. Thus the oriented radius-three ball including zero is injective. Any kernel vector of norm at most six can be split into the difference of two vectors in this ball. They must agree. [pcc:unverified]

## A multiplicity formula that retains the signed vector

A word is an ordered sequence of signed units. At each addition after the first, the new point must differ from both signs of the current sum. A legal prefix therefore stays nonzero. Define $F_j(v)$ to count walks ending at $v$ with the same rule in the free lattice. Begin with $F_0(0)=1$ and treat all missing coefficients as zero. To extend a prefix $z$ by a signed unit $a$, discard the step if $z=\pm a$. Otherwise add $F_j(z)$ to $F_{j+1}(z+a)$. [pcc:unverified]

Through length six group legality coincides with formal legality. Indeed a forbidden step in the group gives $\pi(z\pm a)=0$ with $\|z\pm a\|_1\le6$, and the census forces $z=\mp a$. At step seven the formal test never fails because the six-prefix has even norm. Put $t=\pi(v)$ and let $L(v)$ count legal seven-letter words with this **particular** signed net. Then [pcc:unverified]

$$L(v)=
\begin{cases}
0 & t=0,\\
F_7(v)-F_6(v-a) & t=2\pi(a)\text{ for a signed unit }a,\\
F_7(v) & \text{otherwise}.
\end{cases}$$

Zero means cancellation at the last step. At nonzero $t$ the only remaining risk is doubling. There is at most one such $a$ by odd order and distinct signed labels. Its forbidden words are exactly the legal six-prefixes of net $v-a$ followed by $a$. The last letter can be absent from the final net. [pcc:unverified]

### Computing the two weights

Sign changes and permutations preserve formal legality, so use the sorted partition of absolute nonzero magnitudes. With $k$ occupied axes, $2(b-k)$ letters add a new part one. On each occupied axis there is one increment and one decrement. Disallow both if the prefix is a unit. Track total words into each partition and divide by its orbit size, $2^k b! / ((b-k)!\prod_i m_i!)$, where $m_i$ counts parts equal to $i$. The [integer recurrence](shapes.cpp) has 72 states summed over lengths one through seven. [pcc:unverified]

For example the partition $6+1$ has seven unrestricted orders but only two legal formal orders. Each starts with the two distinct letters. A pure sevenfold multiple has none. Every norm-seven word uses its units without cancellation. A norm-seven partition with multiplicities $c_i$ has
$$F_7=\frac{7!}{\prod_i c_i!}\left(1-\frac{\sum_i c_i(c_i-1)}{42}\right)$$
because only the first pair can violate the formal rule. [pcc:unverified]

## How much can the last step change?

Suppose $t\ne0$ and the doubling correction for $a$ is positive. Then $v-2a$ is a nonzero kernel vector because $v$ has odd norm. It has norm at most seven since $F_6(v-a)>0$. Consequently its norm is **exactly seven**. For each of the 26 partitions of 1, 3, 5 and 7, [bounds.cpp](bounds.cpp) checks each sign on each occupied axis and one unused axis. Retain only $\|v-2a\|_1=7$ and $\|v-a\|_1\le6$. On each partition except the pure seven the largest possible subtraction is strictly below $F_7(v)$. Thus every such vector with nonzero image has a legal ordering, with cancelling pairs allowed. [pcc:unverified]

Write $Z$ for the number of oriented norm-seven vectors evaluating to zero and $J$ for their total $F_7$ weight. Flipping the final sign exchanges the zero and doubling failures bijectively. It preserves legality through step six and there is no formal seventh-step restriction. The failures are disjoint since no signed label is zero. Hence total legal mass equals $\sum_v F_7(v)-2J$. [pcc:unverified]

### Packing by four signed units

Two different vectors of norm seven evaluating to zero cannot share a signed submultiset of size four. Removing it from each would give equal images of two different vectors of norm three. Assign the following charges per distinct submultiset, counting indistinguishable copies of a unit only once. [pcc:unverified]

| Shape | Word charge | Vector charge |
|:---|---:|---:|
| 1+1+1+1 | 144 | 4 |
| 2+1+1 | 24 | 8 |
| 2+2 | 132 | 24 |
| 3+1 | 0 | 25 |
| 4 | 2 | 115 |

For each of the fifteen partitions of seven the sum of the first charges covers $F_7$. The sum of the second is at least 140 except on a pure seven, which cannot vanish since $r>7$. This finite check enumerates the multiplicity chosen at each coordinate from zero through its magnitude, requiring total four. For seven different units there are 35 choices, giving exactly 5,040 and 140. Multiplying by the signed orbit sizes of **all** four-unit shapes therefore gives [pcc:unverified]

$$J\le2304\binom b4+576\binom b3+528\binom b2+4b=5\,300\,844\,478\,344,$$
$$140Z\le64\binom b4+192\binom b3+296\binom b2+230b.$$

Rounding $Z$ down to an even integer gives $Z\le1\,075\,895\,726$. These are ceilings. The full set of norm-seven zeros has not been enumerated. [pcc:unverified]

## A lower bound on the number of outputs

Let $S=3A$ be the unrestricted threefold sumset. It includes the units by cancellation. The census gives $s=|S|=(q^3+8q)/6=153\,056\,304$. We show $|7A|>2.55s$ using the **integer** Freiman $3k-4$ theorem. If an integer set $X$ of size $k$ has $|2X|\le3k-4$, it lies in an arithmetic progression of length at most $|2X|-k+1$ ([statement and references](https://arxiv.org/pdf/1709.04501#page=1)). We first justify its application in the cyclic group. [pcc:unverified]

### From small support to an interval

Suppose $|7A|\le cs$, $c=2.55$. Write $f_X$ for the character average on a uniform member of $X$. The distribution of the sum of two independent uniform elements of $S$ and one of $A$ has squared mass at least $1/(cs)$. By Parseval this mass equals $r^{-1}\sum_\chi|f_S|^4|f_A|^2$. Since $\sum_\chi |f_S|^2=r/s$, some nontrivial character satisfies [pcc:unverified]

$$|f_S f_A|^2\ge(1/c-s/r)/(1-s/r)>0.626^2.$$

On sums with three distinct axes, the uniform law on $S$ and the law of three independent letters have the same conditional distribution. Their shared mass is at least $8\binom b3/s$, the smaller of the two probabilities. Thus $|f_S-f_A^3|\le 2(1-8\binom b3/s)<0.013$. If $|f_S|\le0.7001$ then $|f_A|^3<0.7131<0.894^3$, contradicting the product bound. [pcc:unverified]

Rotate the character images so their mean on $S$ is real positive. An open semicircle centered at angle $t$ selected with density $\cos(t)/2$ on $[-\pi/2,\pi/2]$ captures angle $\theta$ with probability $(1+\cos\theta)/2$ by integration. Thus some semicircle contains a subset $B_0$ of size $k>0.85005s$. A nontrivial character identifies this prime-order group with equally spaced points. Lift the arc to integers of diameter below $r/2$. Doubling preserves the sumset cardinality. [pcc:unverified]

Now $|2B_0|\le|2S|\le cs<3k-4$. Apply the theorem and normalize the progression by an affine change of coordinates so that $B_0\subset[0,L-1]$ with $L\le260\,188\,064$. Every $x\in S$ satisfies $(x+B_0)\cap 2B_0\ne\emptyset$ since otherwise $|2S|\ge k+(2k-1)>cs$. Hence all of $S$ lifts into $[1-L,2L-2]$. [pcc:unverified]

## Why the interval is too short

Apply the same integer theorem to the lift of $S$, as $|2S|\le cs<3s-4$ and doubling the lifted interval cannot wrap. Translate its minimum to zero and divide by the gcd of differences. The new integer set $S'$ has diameter $D\le |2S|-s$ since the progression difference divides the gcd. The changes are affine modulo $r$. Apply the same changes to $A\subset S$, giving $A'\subset S'$. [pcc:unverified]

In the group, $3A'$ is $S'$ up to a common translation. It is also a translate over the integers. Indeed matched differences between $3A'$ and $S'$ lie in $[-D,3D]$, shorter than $r$, so congruent differences coincide. Thus $D=3M$ for $M=\operatorname{diam}(A')$. Opposite pairs of original letters have a common integer sum after the changes, for the same reason. Center $A'$ at its midpoint. It consists of $b$ pairs of signs and the centered numbers may be half-integers. [pcc:unverified]

### Counting sums in the central interval

All of the following belong to the centered triple sumset and lie in $[-M/2,M/2]$. Here $a>b_1>c_1>0$ range over positive centered numbers.

- The $q$ letters themselves, using a cancelling pair.
- Both signs of $2b_1-a$ for each $a>b_1>0$.
- Both signs of $a-b_1+c_1$ and $-a+b_1+c_1$ for every descending triple.

They are distinct by the signed radius-three census, as affine translation of the letters shifts all triple sums equally. They lie on one unit-spaced lattice. Consequently [pcc:unverified]

$$M+1\ge q+2\binom b2+4\binom b3=76\,292\,442.$$

The set $2S'+A'$ contains translates of $2S'$ by both extreme letters, separated by $M$. In each occupied residue class of $2S'$ modulo $M$ this adds at least one new maximum. A translate of $S'$ already occupies at least $(s-1)/3$ residues, since in $[0,3M]$ only zero modulo $M$ can occur four times. There is no wrap since $7M<r$. We get [pcc:unverified]

$$|7A|\ge |2S|+\lceil(s-1)/3\rceil\ge s+3M+\lceil(s-1)/3\rceil\ge432\,952\,395>cs.$$

This contradicts the premise. The number 432,952,395 is internal to that contradiction. The unconditional conclusion is $|7A|>390\,293\,575.2$. Remove at most $q$ pure outputs and zero, then round up to even by negation symmetry. This gives **at least 390,292,604 legal outputs**. [pcc:unverified]

## What the bounds say about collection

The [shape ledger](shapes.csv) gives 162,661,510,119,211,200 oriented net vectors over all four odd norms. Remove the 972 pure sevens and $Z$ zero vectors. All remaining vectors are legal with their own net by the last-step test. The formal mass before that step is 818,026,693,626,733,983,360 words. Subtract $2J$ for the actual legal mass. Dividing each adjusted total by $r-1$ gives the first-page intervals, with the [integer calculation](bounds.cpp) rounding outwards in trillionths. [pcc:unverified]

Let $H$ be the number of legal outputs and $\delta=H/(r-1)$. For the fixed base and independent uniform nonidentity inputs, suppose every hit can be recognized and at least one legal row produced. Then [pcc:unverified]

$$\frac{390\,292\,604}{r-1}\le\delta\le
\frac{162\,661\,510\,119\,210\,228}{r-1}.$$

- **One credit per successful draw.** With replacement the expected draws through 487 credits equal $487/\delta$. The resulting interval is **6,903.572609 to 2,877,188,894,626** draws. Rounding is outwards. A repeated vector in another draw still counts. The upper endpoint assumes complete hit detection.
- **All vectors within a draw.** Repeats on later draws count again. The expected count per draw is at most 0.070543185036. The sum over draws through the stopping time has mean equal to the exact per-draw mean times the expected draws, by independence of each draw from reaching it. The total is at least 487 but may overshoot. The same lower bound using the unrounded ceiling applies. The one-credit policy still bounds the draws from above. [pcc:unverified]

### Where a practical method is still needed

Given a net vector and its image, legality counting uses its partition and at most one six-prefix weight, with a membership check against the doubled alphabet. Computing the image, building that dictionary and finding candidate vectors all cost work. The spectrum check alone sorts over 76 million keys per implementation. A direct vector scan would still examine over $10^{17}$ oriented classes. [pcc:unverified]

The formula does not locate a vector from a target, count completions of a specified prefix, or replace the retrieval and verification of witnesses. The collection bounds omit query cost, reconstruction, matrix work, failed scalar tests and final verification. They concern the 487-credit rule of [#8355](../p61_dickson_m7_20261127/REPORT.md). They do not apply unchanged to first dependency, independent affine positions or another seed. No measured end-to-end ratio follows. [pcc:unverified]

## Reproducing the checks

Keep the sibling directory **p61_dickson_m7_20261127**. Run **sha256sum -c SHA256SUMS** followed by **./replay.sh** from this directory. Use recent rustc, 64-bit g++ with C++20, GMP and OpenSSL development headers, GNU utilities and Bash. The script checks the earlier fixture hash, compiles two independent enumerations and reproduces the CSVs. Each executable runs separately with a 2 GiB address-space cap and a 180-second timeout. No S3 or stored spectrum is needed. Rebuilding the chart and PDF uses **./render.sh** with Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Census checks

- The C++ program uses the two finite abscissae for distinct $x_1,x_2$. Writing $f(x)=x^3-3x+B$, these are
$$\frac{(x_1+x_2)(x_1x_2-3)+2B\ \pm\ 2\sqrt{f(x_1)}\sqrt{f(x_2)}}{(x_1-x_2)^2}.$$
  This follows by expanding the chord slope. The tangent uses the finite root of the specialized quadratic. The Rust program uses the [earlier source](../p61_dickson_m7_20261127/p61_audit.rs) through its utility functions and its own enumeration. Both sort each complete list, test adjacent entries and hash the sequence of unsigned big-endian 64-bit abscissae. The earlier pair digest is reproduced. The main list has 614,114,784 bytes of payload before other storage. [pcc:unverified]
- A first C++ assertion used the final squared base in place of the original inversion argument. A separate Rust size assertion initially counted the units twice. These checks were corrected before the matching full runs. Neither change removed any input. [pcc:unverified]

### Counting controls

The [shape recurrence](shapes.cpp) agrees with direct signed-vector dynamic programming at every dimension and length from one through seven. An independent unrestricted interleaving count checks each per-vector raw multiplicity. The [cyclic checks](tiny.cpp) enumerate every ordered seven-letter word, including illegal prefixes, on eight small symmetric alphabets. [pcc:unverified]

On the four qualifying alphabets all 2,160 net counts match. The two final-step exclusions remove 380 words each. Omitting doubling gives 20 wrong counts. In the four alphabets with shorter relations the formula fails on 114 vectors. In the group of order 53 with letters $\pm2,\pm5$, net $(5,0)$ loses two candidates ending in 5, cancelling an earlier $-5$. Looking only at coordinates used by the final net misses this loss. See [tiny.csv](tiny.csv). [pcc:unverified]
