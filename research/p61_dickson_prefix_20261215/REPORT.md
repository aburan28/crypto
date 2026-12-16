# Exact counts after a prescribed P-61 prefix

15 December 2026 · [PR #8377](https://github.com/isogeny-labs/crypto/pull/8377) · [Cyclic controls](prefix.csv) · [Lattice controls](weights.csv) · [Query ledger](calls.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed result for review.** Given a legal start of a seven-letter word and any allowed subset for its next letter, count the legal ways to finish at a specified group element. The [radius-three census](../p61_dickson_multiplicity_20261215/REPORT.md) permits an exact reduction to ordinary sums, including sums with a restricted first variable or a coefficient two. No ordinary sum in the reduction has a running chord constraint. [pcc:unverified]

The simpler [mixed-word method](../p61_chord_support_20261215/REPORT.md) still costs fewer calls when the goal is *any* legal word. It can change the prefix. Both approaches need a way to compute the ordinary counts. [pcc:unverified]

![Upper schedules after a positive whole-word test. Each colored section counts calls by the number of variable slots. The first two rows cover any mixed word and an exact legal word at an ordinary endpoint. The last row covers an exact legal word at twice a signed letter.](calls.png)

[Vector chart](calls.svg) · The totals omit smaller lookups, setup and the initial test on **every** input. These are counts of queries of different kinds. No timing follows from adding them. [pcc:unverified]

### The setting

Use the [public Dickson fixture](../p61_dickson_m7_20261127/REPORT.md) on P-61. The group has supplied odd prime order $r=2305843010027268529$. Its alphabet $A$ has $q=972$ points in 486 opposite pairs. A letter $a$ also denotes its signed formal unit. The map $\pi$ takes a formal vector to its group sum. We suppress $\pi$ in group expressions. A letter after the first must differ from both signs of the running point. This avoids both cancellation and doubling. [pcc:unverified]

The hypothesis is **no nonzero formal kernel vector of norm at most six**, with norm the sum of absolute coefficients. In [#8376](../p61_dickson_multiplicity_20261215/spectrum.csv), two calculations found the same 76,764,348 nonzero radius-three nets modulo negation, with no repeated abscissa. Splitting a vector of norm at most six into a difference of two such short vectors, allowing zero, gives the hypothesis. It applies to this alphabet. Other alphabets need their own justification. [pcc:unverified]

## Removing the first forbidden step

Fix $k$ letters with net $z$, $0\le k\le6$. Return zero for an illegal prefix or endpoint $t=0$. With seven fixed letters just check the word and endpoint. Prune the requested next-letter subset to $B$ by removing both signs of the running point if $k>0$. Use actual group equality. In particular a length-six sum can be a letter by a length-seven relation. If $k=6$ this pruning finishes the legality test. [pcc:unverified]

Write $U_n(u)$ for the number of unrestricted ordered sums of $n$ letters equal to $u$, with $U_0(u)=[u=0]$. Put
$$G_i(u)=\sum_{b\in B} U_{i-k-1}(u-\pi(z)-b),\qquad i>k.$$
Let $W_j(a)$ count **legal** prefixes of length $j$ with our start and mask that have sum $a$. Use $j=1,3,5$ and set $W_j=0$ for $j\le k$. Write $M_j=\sum_a W_j(a)$. [pcc:unverified]

First count words to $t$ legal through length six. Their number is
$$C(t)=G_7(t)-\sum_{j=1,3,5}\left(M_j U_{6-j}(t)+
\sum_{a\in A} W_j(a) U_{6-j}(t-2a)\right).$$

Indeed a forbidden step after $j\le5$ letters requires their net to be a signed unit. The relation to that unit has norm at most six and is therefore formal. Only odd $j$ work by parity. At the first failure, the next letter takes the sum from $a$ to zero or $2a$. The remaining letters are unrestricted. This disjoint decomposition explains both subtractions. Already fixed or pruned moves need no subtraction. [pcc:unverified]

### The seventh move

For $k<6$ and $t=2s$ with $s\in A$, the final answer is
$$C(t)-G_6(s)+\sum_{a\in A}W_1(a) U_4(s-2a).$$
In every other case it is $C(t)$. The nonzero endpoint rules out final cancellation. Doubling requires a legal six-prefix summing to the unique $s$, then the last letter $s$. Apply the same first-failure count to $G_6(s)$. A failure at $j=3,5$ leaves two or zero letters to reach $s$ from zero or $2a$. Each would give an odd kernel vector of norm at most five, impossible. At $j=1$ the cancellation branch would require four letters to reach $s$, also impossible. Only the displayed add-back survives. At $k=6$ the mask already handled this case. [pcc:unverified]

## Counting the short visits without group searches

For $j>k$ and $j\in\{1,3,5\}$, $G_j(a)$ at a signed letter is a **formal** lattice calculation. Count walks of length $j-k-1$ to $a-z-b$ for each $b\in B$. Ending at the given letter in the group is equivalent because $j+1\le6$. An unrestricted walk of length $n$ to a vector $v$ has weight
$$\sum_{\substack{u_i\ge0\\2\sum_i u_i=n-\|v\|_1}}
\frac{n!}{\prod_i (|v_i|+u_i)!\,u_i!}.$$
The $u_i$ count cancelling pairs at each axis. The walk has at most four steps here. For fixed $v$, unused axes are equivalent. In summing over $b$, inspect both signs on axes of $a-z$, then count the other letters of $B$ together. [pcc:unverified]

For applicable rows only, the same first-failure partition now gives
$$\begin{aligned}
W_1(a)&=[a\in B],\\
W_3(a)&=G_3(a)-M_1-W_1(a),\\
W_5(a)&=G_5(a)-3qM_1-(3q-6)W_1(a)+2W_1(-a)\\
&\quad-M_3-W_3(a).
\end{aligned}$$

For a one-letter tail, $U_1(a)=1$ and $U_1(a-2c)=[a=c]$. For a three-letter tail, $U_3(a)=3(q-1)$. The values of $U_3(a-2c)$ at $c=a$, $c=-a$ and all other $c$ are respectively $3(q-1)$, 1 and 3. These follow by the same lattice argument including the two copies of $c$. Substitution gives the coefficients above. [pcc:unverified]

### Masks and work

Writing $m=|B|$ and $d_a=[a\in B]$, the $k=0$ row gives
$$W_3(a)=m+(q-3)d_a-d_{-a}.$$
For $k=1$ with prefix $x$ it becomes $m[a=x]+d_a$. For $k=2$ with prefix $x,y$ it is $[a=x]d_{-y}+[a=y]d_{-x}$. The two letters then use distinct axes. These examples show why both signs matter. [pcc:unverified]

The [closed forms](weights.rs) also give the individual and total weights at length five. For the cost bound, simply loop over all $q$ signed letters with the formulas above. This costs $O(q)$ small integer operations per mask with membership bits and $m$ available, including constructing that bit table. No independence of prefix values is assumed. [pcc:unverified]

## From masks to a complete word

### The dictionary

Retain a dictionary for every nonzero signed net of norm at most three, paired by negation. Each 16-byte record can store a 61-bit abscissa, one orientation bit for the representative, two bits for length and three 10-bit signed indices. Treat the identity separately. The sorted array alone takes **1,228,229,568 bytes**. The earlier digest cannot answer lookups. Construction requires generating the entries and sorting or indexing them, including workspace. A binary search costs $O(\log q)$ comparisons. [pcc:unverified]

Each unrestricted or first-masked sum with at most three ordinary slots needs only the unique net at its residual, if present, and formal walk counts. For up to three slots keep the same residual across **all** masks, including singletons. For a four-slot count with a singleton mask, translate by that letter first and look up the remaining three-slot residual. For the other correction terms, do the following once per successful input. [pcc:unverified]

- Look up $t$ and the $q$ values $t-2a$. This supplies $U_1,U_3$ at all these points, and recognizes a doubled endpoint. The $j=3,5$ sums then use local dot products. Test pruning at every stage by actual point comparison.
- Cache $U_5(t)$ once. It can contribute only for $k=0$. At that stage also charge a separate masked count $\sum_{a\in B}U_5(t-2a)$ for each test. A doubled endpoint adds $\sum_{a\in B}U_4(s-2a)$ at that stage. These have one slot with coefficient two. A counter supporting only coefficient one or only a full alphabet would need further work. [pcc:unverified]

### Which word is needed?

For a nonzero endpoint, the [whole-word criterion](../p61_chord_support_20261215/REPORT.md) guarantees a legal word exactly when $U_7(t)\ge2$. Charge this test once on **every** input. Given a hit, take a balanced binary tree on the 972 letters. At each position test the left subset, keeping it when its count is positive, or taking the other subset otherwise. After each position, fix the selected letter. There are two policies. [pcc:unverified]

- **Legal prefixes.** Use the corrected counts. They partition every parent count exactly and the retained start always has a legal completion.
- **Mixed word.** Keep unrestricted prefixes, with no pruning, and subtract the pure word if it obeys the mask and prefix. There is at most one since multiplication by seven is injective. Budget a dictionary of $q$ sevenfold multiples and a test. This recovers a mixed word. The constructive ordering and replacement argument of #8359 gives a legal word, potentially with different letters. In both policies replay the actual word and check its final sum. [pcc:unverified]

## What the call counts buy

A slot is one independently chosen letter, possibly restricted to a subset or doubled. Charge ten tests at each of seven positions, padding shorter paths. At test ten the left subset has at most one letter, so charge one fewer variable slot. For small calls retain the cached residual as above. Empty subsets can be charged as unused capacity. The [inventory](calls.rs) checks the depth and final split at every rank. [pcc:unverified]

| Per hit after the initial test | 7 slots | 6 | 5 | 4 | Total over 3 | Smaller |
|:---------------------------|------:|-----:|-----:|-----:|------------:|---------:|
| Any mixed word | 9 | 10 | 10 | 10 | 39 | 31 |
| Legal, ordinary endpoint | 9 | 19 | 12 | 10 | 50 | 31 |
| Legal, doubled endpoint | 9 | 28 | 31 | 21 | 89 | 62 |

The first row charges $G_7$ with $7-k$ slots before the singleton reduction. Row two adds the cached five-slot count and ten masked counts with six slots before reduction. Row three also adds $G_6$ for $k<6$ and ten masked counts with five slots before reduction. All three rows use the dictionary for the smaller calls. [pcc:unverified]

For $G_7$ the 31 smaller calls need at most four probes. One is for the final singleton at $k=3$, then one residual per $k=4,5,6$. For $G_6$ shift those indices down by one. Thus at most 4, 977 or 981 net probes suffice respectively, including the 973 extra lookups on the two legal paths. This excludes group arithmetic, other dictionaries, mask computation and any work inside the larger counts. [pcc:unverified]

### The 487-credit rule

Suppose independent uniform nonidentity draws, complete testing, and one credit for each successful draw with replacement. If $H$ is the number of supported inputs, the expected initial tests are $487(r-1)/H$. The [bounds from #8376](../p61_dickson_multiplicity_20261215/bounds.csv) leave **6,903.572609 to 2,877,188,894,626** expected tests. The doubled share of hits is at most $972/H$. With $H\ge390\,292\,604$, the expected additional large calls satisfy [pcc:unverified]

$$\begin{aligned}
\text{Mixed:}\quad &487\cdot39=18\,993\quad\text{(padded)},\\
\text{Legal:}\quad &487(50+39\cdot972/H)<24\,350.048\quad\text{(upper bound)}.
\end{aligned}$$

Even the cheaper schedule still needs the seven-slot test on misses. Neither the ledger nor the 487 credits price a cold solve. Setup, counting, witness checks, relation processing, linear algebra, possible retries and final verification all remain chargeable. [pcc:unverified]

## Replaying and trying to break the identities

Use **sha256sum -c SHA256SUMS** then **./replay.sh** in this directory. Rust with the 2021 edition, Bash and GNU utilities suffice. The tests have fixed cyclic groups or formal walks, with no random inputs, curve queries or network. The script checks all three CSVs twice, using optimized and debug builds with overflow checks. Each executable has a 180-second timeout and a 2 GiB address-space cap. Rebuilding this PDF with **./render.sh** uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Endpoints and masks

The [cyclic test](prefix.rs) first checks the radius-three hypothesis in each group. At each $k=0,\ldots,6$ it identifies legal prefixes having the same formal net and tracks how many were merged. Future legality depends only on the current point. It compares one value per reachable net, requested subset and endpoint. It includes empty subsets, the zero endpoint and starts where every allowed next move fails. Direct recursion uses group addition and checks the chord rule on every step. The other calculation uses ordinary convolution, formal coefficients and the displayed corrections. [pcc:unverified]

| Alphabet up to sign | Order | Checks | Wrong with correction | Wrong without final doubling term |
|:---|---:|---:|---:|---:|
| 2, 5 | 53 | 99,216 | 0 | 312 |
| 1, 7, 18 | 127 | 4,055,872 | 0 | 7,724 |
| 1, 7, 49 | 401 | 12,806,336 | 0 | 0 |

For the qualifying groups the two dictionary rules passed 107,300 separate checks, covering every residual and mask at lengths one to three and every singleton at length four. Unrestricted tails after pruning gave 3,518 false hits on nonzero endpoints in the prefix test. Separately, skipping the group pruning at $k=6$ would give 416 wrong nonzero answers. The three controls with shorter relations in [prefix.csv](prefix.csv) gave 7,696 mismatches across 4,238,944 checks. They demonstrate why the hypothesis matters. [pcc:unverified]

### Independent weight check

For two through four axes, direct legal lattice walks and the [separate weight formulas](weights.rs) agreed on **779,968** point values and **100,096** totals, over 91,824 prefix-net and pruned-mask cases. Of 306,336 tests on axes outside the prefix net, 35,930 had positive weight. Dropping those axes would lose legal contributions. [pcc:unverified]

The chord condition follows the distinct-abscissa check in [Kaarelson v2, §3.1](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf). Our mask concerns the next signed label in a fixed alphabet. The interval counting theorem for bit prefixes does not itself supply these masked Dickson counts. The research-KB wrapper lacked its executable. This review used the cited paper and repository records and makes no priority claim. [pcc:unverified]
