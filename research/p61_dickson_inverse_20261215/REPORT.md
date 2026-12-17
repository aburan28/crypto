# How large is a certificate for a seven-sum miss?

15 December 2026 · [PR #8389](https://github.com/isogeny-labs/crypto/pull/8389) · [Frozen inputs](PLAN.md) · [Curves](curves.csv) · [Exceptions](exceptions.csv) · [P-61 bounds](cost.csv) · [Replay](replay.sh)

**One natural certificate is expensive.** Invert the geometric test from [#8388](../p61_dickson_implicit_20261215/REPORT.md) on every nonconstant seven-tuple. Write the reciprocal as a sum of products, each reading three coordinates on one side and four on the other. On the fixed P-61 alphabet, **over 99.9% of misses require at least 179,479,600 products**, for a uniform nonidentity endpoint conditioned on a miss. This is a proposed bound on an explicit representation. [pcc:unverified]

**A specific miss needs a separate proof.** For the date point of [#8385](../p61_dickson_coefficients_20261215/panel.csv), a Cauchy matrix gives at least **71,479 products**. The much larger statistical bound need not hold at this particular input. [pcc:unverified]

![Each loss on a small curve was one dimension. The wide matrix uses all triples and all nonconstant four-tuples, modulo permutations.](losses.png)

[Chart source](losses.svg) · Two programs agree on all **4,369 misses**. There were 33 exceptions across four square tests per miss. All 4,369 wider matrices had full row rank. [pcc:unverified]

**Interaction changes the cost.** A separate protocol for two lists uses 984 bytes from the prover and 488 bytes of challenges. Its verifier still processes 2,506,856,850 keys. Additional interaction can move this work to the prover. Neither result establishes a fast decision or a cold timing. [pcc:unverified]

## What an inverse must represent

Use a nonsingular short Weierstrass curve over a prime field of characteristic $p>3$ with odd rational group order. Its cubic has no rational root and is irreducible. There is no nonzero two-torsion even over the quadratic extension. Let $T$ be any set of $h\ge2$ distinct finite rational abscissae. Both points above each coordinate belong to that extension. [pcc:unverified]

For seven coordinates $t$, let $F_t(z)$ be the homogeneous summation form of [#8388, page 7](../p61_dickson_implicit_20261215/REPORT.md#counting-geometric-signs-at-repeated-roots) evaluated at $(z:1)$. It has degree at most 64. The projective roots, counted with multiplicity, are the abscissae of signed sums, once per pair of globally opposite sign strings. A root at infinity lowers the affine degree. For an affine endpoint $Q$ over the quadratic extension and $z=x(Q)$, its multiplicity is the number of signings with sum $Q$, since $Q\ne -Q$. Each specialized form is nonzero. [pcc:unverified]

A **miss** means $F_t(z)\ne0$ for every nonconstant $t\in T^7$. Repetitions are allowed. On the original P-61 fixture with nonidentity rational endpoint this is exactly the absence of a legal seven-letter word, by #8388. The small controls test geometric misses directly. [pcc:unverified]

### The size measure

Fix the split into three coordinates $I$ and four $K$. A certificate of width $w$ satisfies
$$F_{I,K}(z)\sum_{j=1}^w a_j(I)b_j(K)=1$$
on all required cells. The factors may depend arbitrarily on the field, alphabet and endpoint. Work over any extension field. A matrix on a rectangular subset of required cells with entries $1/F_{I,K}(z)$ then has rank at most $w$. This also bounds below the monomial count of a polynomial inverse in the seven original variables. One monomial contributes one product. [pcc:unverified]

For a full grid, interpolation gives an inverse modulo the seven univariate grid equations if and only if the grid contains no zero. With the constants excluded one can fill those cells arbitrarily. This is the functional inverse viewpoint of [Forbes et al., Lemmas 3.11 and 5.1–5.2](https://theoryofcomputing.org/articles/v017a010/v017a010.pdf#page=43), with [Alon's grid identity, Theorem 1.1](https://web.math.princeton.edu/~nalon/PDFS/null2.pdf#page=1). The rank argument does not bound arbitrary circuits, other certificates or decision time. [pcc:unverified]

## A square minor from one anchor

Fix $d\in T$. Index rows and columns by the unordered triples from $T$ except $(d,d,d)$. Column $J$ stands for $(J,d)$. Thus no tested cell is constant. Put
$$M=\binom{h+2}{3},\qquad m=M-1,\qquad A_{IJ}(z)=1/F_{I,J,d}(z).$$
We will prove $\det A(z)\ne0$ as a rational function. The argument uses no assumption about the absence of short relations. [pcc:unverified]

Choose a point $D$ above $d$. Let $v_I$ be the integer vector indexed by extension points, recording the frequencies of all 16 signed sums on $(I,d)$. Its entries sum to 16. For the root order $e_{IJ}$ of $F_{I,J,d}$ at $z=d$,
$$2e_{IJ}=\langle v_I,v_J\rangle.$$
Indeed the dot product counts equal signed four-sums, equivalently eight-letter zero sums on $(I,d,J,d)$ after reversing one side. Fixing the last sign leaves half, exactly the number of seven-letter signings with sum $D$. This equality holds in the integers, even in small characteristic. [pcc:unverified]

### Distinct triples give distinct vectors

The vector $v_I$ is the signed triple distribution convolved with the sum of the two point masses at $\pm D$. This operation is injective on integer vectors. A vector in its kernel alternates sign under translation by $2D$, whose cycles have odd length. Hence that vector vanishes. [pcc:unverified]

To recover the original three axes from the triple distribution, choose orientations $a,b,c$. The four sums
$$a+b+c,\quad a-b-c,\quad -a+b-c,\quad -a-b+c$$
sum to zero. Their classes modulo negation are known with multiplicities. The triple distribution supplies each class in both orientations, so halve the total frequency of a class, including the identity. Any two orientations of the four classes summing to zero differ by reversing a zero subsum, since doubling is injective. A singleton changes nothing. A pair just swaps two opposite entries. Sizes three and four reduce to the previous cases by global reversal. [pcc:unverified]

Thus the unordered four values are determined up to simultaneous negation. Their six pair sums are $\pm2a,\pm2b,\pm2c$. Halving recovers the original triple of abscissae, including repetitions. [pcc:unverified]

## A rank bound that includes exceptional inputs

For different $I,J$, the positive squared distance of the two integer vectors gives
$$2e_{IJ}<e_{II}+e_{JJ}.$$
In the determinant expansion of $A$, the identity permutation has strictly larger pole order at $d$ than every other permutation. Its leading coefficient is nonzero. Consequently the determinant is nonzero, even over the original finite field. This reasoning uses valuations of rational functions, so a small characteristic never reduces the pole orders modulo $p$. [pcc:unverified]

Multiply by the product of all $m^2$ denominators. The numerator $N$ obtained is a nonzero polynomial of degree at most
$$D_0=64m(m-1),$$
because every permutation omits $m$ factors. At a miss $z$ the denominators are units locally. If $A(z)$ has rank $m-k$, constant invertible row operations make $k$ rows vanish at $z$. These rows contribute at least $k$ zeros with multiplicity to $N$. Therefore **the sum of rank deficiencies over distinct miss abscissae is at most $D_0$**. [pcc:unverified]

### Consequences for growing sets

If $h=\Theta(p^{1/7})$, the fraction of all nonidentity rational points which are misses with a singular minor is $O(h^6/p)=O(1/h)$ by Hasse's bound. If misses have positive density bounded away from zero, the same order holds conditionally. An explicit sum of products on these typical misses requires $\Omega(h^3)$ terms, exceeding both the $O(h^{4/3})$ per-draw allowance and the $O(h^{7/3})$ whole budget proposed in [#5289](../p61_dickson_m7_20261127/PROOF_NOTE.md#conditional-cube-root-algorithm-gate). [pcc:unverified]

For $h\le p^{1/7}$, as in the growing example of #5289, positive miss density follows directly under the odd-order assumption. There are at most $128\binom{h+6}{7}$ endpoints even before discarding constants. Each multiset has 128 sign strings. Thus the hit fraction among nonidentity points is at most $128/7!+o(1)$ by Hasse. P-61 uses a larger leading constant and needs the separate estimate below. [pcc:unverified]

The restriction also applies to a fixed split chosen by the evaluator after seeing the endpoint. The same minor occurs up to renaming positions. A sum whose terms use different splits need not have this property. A factored expression can represent many monomials with few operations, and a high-rank matrix can still be easy to apply. [pcc:unverified]

## What the bounds give at P-61

Use the [public curve and alphabet](../p61_dickson_m7_20261127/PROOF_NOTE.md) at scale one,
$$p=2^{61}-1,\quad r=2305843010027268529,\quad h=1024.$$
The curve has $A=-3$ and $B=\text{0x54aa66b458b77ec}$. Its supplied prime order $r$ is trusted. The set $T$ consists of the roots of $D_h$, where $D_1(X)=X$ and $D_{2j}=D_j^2-2$. The [pinned data](sources.sha256) give 486 lifting axes and 538 remaining axes. [pcc:unverified]

Each successful endpoint has a rational signed net of odd norm at most seven other than seven equal signed letters. This follows from the existence result of #8388. For $b=486$ there are at most
$$V=\sum_{j=1,3,5,7}\ \sum_{i=1}^j 2^i\binom bi\binom{j-1}{i-1}-2b
=162661510119210228$$
such nets. Choose the nonzero axes, their signs and a composition of $j$. Distinct nets can give the same endpoint. There are at least $L=r-1-V$ nonidentity misses. Each affine abscissa accounts for two points. [pcc:unverified]

| Quantity for one fixed anchor | Bound |
|:---|---:|
| Minor size $m$ | 179,481,599 |
| Degree ceiling $D_0$ | 2,061,673,228,807,372,928 |
| Fraction of nonidentity points that miss | At least 0.929456814 |
| Mean rank loss given a miss, at most $2D_0/L$ | At most 1.923937128 |
| Probability of losing 2,000 or more given a miss | At most 0.000961969 |
| Mean rank with hits charged zero | At least 166,820,393 |

The last row uses $(mL-2D_0)/(r-1)$. The preceding row divides the conditional loss ceiling by 2,000 before rounding. The [ledger](ledger.rs) uses integer arithmetic for every rounded entry. These statements concern a uniform draw on this one alphabet. They do not assert that the same density holds under a model selection rule. [pcc:unverified]

## A deterministic bound at a named miss

The [date point](../p61_dickson_coefficients_20261215/panel.csv), with abscissa 20261216, has no rational seven-sum by the two calculations of #8385. By #8388 it is a geometric miss on the nonconstant grid. The following bound works at **every** such miss of the fixed model. [pcc:unverified]

### Splitting the form without losing scale

Let $f_I$ be the monic polynomial with the four signed triple abscissae as roots up to global sign, retaining multiplicity. All are finite by the [two radius-three censuses](../p61_dickson_implicit_20261215/REPORT.md#why-the-fixed-p-61-set-passes). For a four-tuple $K$ take the 16 projective abscissae $y_j$ of $Q$ plus the signed four letters. With tildes denoting homogenization,
$$F_{I,K}(z)=c_I c'_K \prod_{j=1}^{16}\widetilde f_I(y_j),$$
where the two scalars are nonzero and depend only on their own side for fixed $Q$. Arbitrary cell-by-cell scaling would be insufficient. [pcc:unverified]

Here is a normalization argument over the algebraic closure. Regard all eight abscissae as variables. Both the seven-term form tested at the eighth variable and the homogeneous resultant of the three- and five-term forms vanish precisely on the affine locus of eight signed points summing to zero. The latter tests a common projective root. The projective recursion never returns the zero form, including at repeated coordinates, as in #8388. At a two-torsion leaf the repeated-input quadratic has only the infinity root twice, with nonzero remaining coefficient by nonsingularity. [pcc:unverified]

The locus is irreducible. It is the affine part of the image of $E^7$ under the seven abscissae and the abscissa of the negative sum. The image is closed by properness and has dimension seven by projection. On generic independent points the 64 signed final abscissae are distinct. A coincidence would make a nonempty signed subsum two-torsion identically, impossible on varying one member. Thus the irreducible equation has degree at least 64 in the final abscissa. [pcc:unverified]

Both polynomials have degree at most 64 there. For the split, use the final variable as the last added leaf of the five-term form, giving degree at most 16, then multiply by four in the resultant. Hence both polynomials are scalar multiples of the same irreducible equation. Specialize and factor the two forms to get the stated row and column factors. Permuting the inputs preserves the irreducible locus. The permuted equation is therefore proportional by a global scalar. [pcc:unverified]

## Recovering full rank before charging the cofactor

Choose two distinct lifting axes and two distinct nonlifting axes on the right. The signed pair sums in each part are distinct by the respective radius-three check. The two parts are uniquely determined by their total because Frobenius fixes the first part and negates the second, with no two-torsion. Translating by $Q$ preserves distinct points. Even discarding infinity and quotienting by sign leaves at least
$$8\binom{486}{2}\binom{538}{2}=136196066520$$
distinct finite nodes $y$. Every right tuple is nonconstant. [pcc:unverified]

Repeat columns as needed and mark one node $y$ in each. After removing separate scales, multiply each reciprocal entry by the product of the **other 15** evaluations. The resulting matrix has entries $1/f_I(y)$. All denominators are nonzero by the miss. [pcc:unverified]

### Independence by private poles

For each triple, orient identical axes consistently. The resulting norm-three net gives a simple root of its quartic that no other row has. Indeed norm through three is injective up to sign by the original and twist checks and Frobenius splitting. A sign choice with a cancellation has smaller norm. A norm-three choice determines its underlying triple, and the selected aligned signs are unique up to global reversal. [pcc:unverified]

A nontrivial linear combination of the rational functions $1/f_I$ has a private pole and cannot vanish identically. Clearing the product of all row denominators gives a numerator of degree at most $4M-4$. There are more than $4M=717926400$ distinct nodes. The evaluated matrix therefore has rank $M$. This is the polynomial argument underlying [Cauchy nonsingularity](https://arxiv.org/pdf/math/9902004#page=6), here with quartic denominators. [pcc:unverified]

### Rank cost of the removed factors

As a function of the four roots of $f_I$, the removed cofactor is symmetric and of degree at most 15 in each root. This space has dimension $\binom{19}{4}$ by symmetrizing monomials with exponents in $0,\ldots,15$ using distinct orbit terms. But every four-root tuple satisfies the four-point summation polynomial, by the four oriented sums on page 3. That polynomial is symmetric of individual degree four. Equivalently take the resultant of two symmetric quadratic pair forms. Its leading coefficient in one leaf is the square of the three-point polynomial on the others, which fixes the symmetry scalar. [pcc:unverified]

Its multiples by symmetric polynomials of individual degree at most 11 vanish on the rows. They give $\binom{15}{4}$ independent relations by polynomial multiplication. The cofactor matrix thus has rank at most $2511$. Entrywise multiplication multiplies rank bounds by expanding both outer-product sums. Therefore the original width is at least $\lceil M/2511\rceil=\mathbf{71{,}479}$. [pcc:unverified]

## Two small calculations per entry

The [input plan](PLAN.md) predates these tests. Take all primes $31\le p\le1023$ with $p\equiv-1\bmod16$. On $y^2=x^3-3x+B$ take the least positive $B$ with nonsingular cubic having no field root, separately for exactly two or four lifting axes among the four roots of $D_4(x)=x^4-4x^2+2$. Omit empty classes. This gives 35 curves at 19 primes. Test each rational affine abscissa once, covering both signs. [pcc:unverified]

- [Rust](serial.rs) uses the [pinned binary recurrence](../p61_dickson_implicit_20261215/forms.rs) in serial order. Group all $4^7$ ordered inputs into 120 multisets, dropping the four constants for the support count. Test root orders by repeated exact division. [pcc:unverified]
- [C++](split.cpp) adds signed points in the quadratic extension. It checks every one of 700 split products per curve against the 64 signed classes, including roots at infinity and all coefficients up to a nonzero scalar. Each product uses 32 quadratic factors for four triple classes times eight quadruple classes. For ranks it retains the raw split scale, which differs from the serial one by separate factors. It computes dot products from the individual signed frequencies. [pcc:unverified]

The two programs agree on every one of 50,540 anchor entries and on the nonconstant ordered support count at every abscissa. Both compute ranks in the base field. The [hashes](large.sha256) cover all entries, including the hit rows on which no inverse was requested. [pcc:unverified]

| Lifting roots | Curves | Abscissae | Misses | Square tests losing rank | Wide tests losing rank |
|---:|---:|---:|---:|---:|---:|
| 2 | 19 | 4,089 | 3,571 | 28 | 0 |
| 4 | 16 | 4,082 | 798 | 5 | 0 |

The [33 exceptions](exceptions.csv) have rank 18 of 19 at one anchor each. The first is $p=79$, $B=21$, $z=27$, at the smallest root. A follow-up check after seeing these exceptions used all 20 triple rows and 31 nonconstant four-tuple columns. All ranks reached 20. This is finite evidence only. The small tests do not assume rational equivalence on these curves. [pcc:unverified]

## A different certificate using the smaller list

Return to the rational split of [#8385](../p61_dickson_coefficients_20261215/REPORT.md#how-the-traversal-covers-every-multiset). Give each of the 486 axes a positive orientation. For an affine input $Q$ form two lists of abscissae, one per multiset. Keep repetitions. Use the integer $p$ for infinity. [pcc:unverified]

| List | Key | Number of keys |
|---|---|---:|
| $U$ | $x(Q-\text{signed triple sum})$ | $T_0=153527724$ |
| $V$ | $x(\text{positive quadruple sum})$ | $C=2353329126$ |

Let $J$ count equal-key pairs. A rational word has at least four letters of one orientation. Such a quadruple and the remaining triple give a pair. Conversely a pair yields a word by choosing the sign of the quadruple. No positive quadruple sums to the identity by the short-relation check, so the sign is unique. A pure sevenfold word gives exactly one pair. There is at most one pure word at $Q$ since multiplication by seven is invertible. Thus $J$ exceeds the pure indicator exactly when mixed support is present. The [mixed-word lemma](../p61_chord_support_20261215/REPORT.md#the-two-word-criterion) then gives legal support. $J$ counts splits, so it need not count words. The pure indicator can be checked on the 972 letters. [pcc:unverified]

### Deterministic verification for a raw miss

For polynomials over the field, replace the integer infinity tag by a fixed nonlifting coordinate. This avoids collision with the finite rational keys. Form
$$P(X)=\prod_{u\in U}(X-u),\qquad R(X)=\prod_{v\in V}(X-v).$$
Then $J=0$ exactly when there exists $W$ of degree below $T_0$ with $WR\equiv1\bmod P$. This follows from polynomial Euclid, including repeated roots. When a pure word exists, remove the unique pure pair from the join test by checking its two key frequencies first. If both are one, discard that occurrence in each list. Otherwise there is a mixed pair. [pcc:unverified]

A dense $W$ for a raw miss needs at most 1,228,221,792 bytes at eight bytes per coefficient. Build $P$ by a product tree and reduce $R$ in 16 blocks, the last of length 50,413,266. With regular polynomial multiplication cost $\mathcal M$, fast division and depth-first trees, verification takes $O(17\mathcal M(T_0)\log T_0)$ field operations plus key generation. The prover also needs inversion. The [toy check](ledger.rs) enumerates all 343 candidates modulo $(X-1)^2(X-5)$ over the field of seven elements. On a disjoint example seven pass at the two points and one passes divisibility. On an overlap none passes. [pcc:unverified]

## What fits in 984 prover bytes

Use the 61-bit keys, with the original infinity tag. Apply [Cormode, Thaler and Yi, §3.2, inner product](https://arxiv.org/pdf/1109.6882#page=5) and the [Boolean sumcheck](https://lance.fortnow.com/papers/files/mip2.pdf#page=8) of the [LFKN method](https://lance.fortnow.com/papers/files/ip.pdf#page=4). For a bit vector $u$ define
$$e(s,u)=\prod_i(s_i u_i+(1-s_i)(1-u_i)),\qquad H_U(s)=\sum_{u\in U}e(s,u).$$
Define $H_V$ similarly. On the Boolean cube these are the two key frequencies. Therefore the sum of $H_U H_V$ there equals $J$. The field value is exact since $0\le J\le CT_0=361301264537689224<p$. [pcc:unverified]

### Messages and randomness

The prover sends $J$. In each round its quadratic $g(t)$ sums the product over all remaining Boolean suffixes with the previous challenges fixed and current variable $t$. The verifier needs only the constant $a$ and quadratic coefficient $c$. From the current claim $s=g(0)+g(1)$ it recovers the linear coefficient $s-2a-c$. The verifier then sends a fresh uniform field element $r_i$, sets the claim to $g(r_i)$ and finally checks it against $H_U(r)H_V(r)$. [pcc:unverified]

The verifier may privately draw all challenges before streaming the two lists, revealing each after its message. It evaluates $H_U,H_V$ by adding one product per key. The prover can use sorted sparse histograms, grouping each pair of sibling keys, accumulating its quadratic and folding to a single suffix value after the challenge. A radix sort and 61 passes suffice in $O(61(T_0+C))$ arithmetic and key steps, with linear storage, besides producing the lists. This avoids a dense table indexed by all possible keys. [pcc:unverified]

An honest answer always passes. At a false running claim the sent polynomial differs from the true quadratic. A fresh challenge can hide that difference with probability at most $2/p$. Total soundness error is at most $122/p<5.3\cdot10^{-17}$. With eight-byte elements, $1+2\cdot61$ prover words cost 984 bytes and 61 challenges cost 488 bytes. These are payload sizes. They exclude the context, the key streams and transport overhead. A saved dialogue with known challenges gives no equivalent guarantee. [pcc:unverified]

## Checking the list evaluations with more interaction

The preceding verifier reads every key. One can instead request both final values from the prover, check their product, then certify each value. This is a separate proposed application of the data-parallel method of [Thaler, §§3.3 and 7](https://arxiv.org/pdf/1304.3812#page=31). Here the same circuit acts independently on each address. Its incoming data admit short multilinear evaluations. [pcc:unverified]

### Addressing and local work

Use $D_U=30$ bits for three signed indices and $D_V=36$ bits for four oriented indices. Mask invalid or decreasing address tuples to zero, redirecting invalid labels to a dummy before arithmetic. At each valid tuple compute the key and its weight $e(r,u)$. This gives an output gate whose sum over its address cube is the requested histogram evaluation. The output's multilinear extension at the point with all coordinates $1/2$ is this sum divided by $2^D$. [pcc:unverified]

A uniform polynomial-size circuit in $n=\lceil\log_2p\rceil$ suffices per address. Use Boolean gates implemented by arithmetic on bits, comparisons, complete case splits for point addition, canonical coordinate bits and the infinity tag. All unused branches must be total, for example using exponentiation with positive exponent for inversion and selecting only in a valid branch. The weight calculation uses field gates. The fixed endpoint and challenges are constants. Each input coordinate bit is a table on just one index. Its extension is computable by folding at most 1,024 entries. Unused address coordinates contribute a factor one. [pcc:unverified]

### Reduce a layer at a time

Process gates backwards, with all claims for a layer fixed before independent random weights $\rho_i$ are drawn. A claim $(g_i,s_i,v_i)$ says that the multilinear extension of gate $g_i$ has value $v_i$ at $s_i$. Verify the sum $\sum_i\rho_i v_i$ by sumcheck on
$$\sum_{b\in\{0,1\}^{D}}\sum_i \rho_i e(s_i,b)
\,\mathrm{op}_{g_i}\big(T_{l_i}(b),T_{r_i}(b)\big).$$
Here $T$ denotes a child extension. Operations have fan-in and degree at most two. The summand has individual degree at most three. At the final point ask for child evaluations, check the final equation and queue these claims for their own layers. Edges skipping levels wait until all parent claims have arrived. At input tables check directly. Extension uses each gate's values at Boolean addresses, so no multiplicativity of multilinear extension off the cube is assumed. [pcc:unverified]

## Soundness, prover cost and offline checks

A false product claim at the end of the key protocol forces at least one incorrect list evaluation if its product check passes. At a layer, any nonzero vector of errors survives random aggregation except with probability $1/p$. Cubic sumcheck loses at most another $3D/p$. Unless one of those events occurs, a passing false layer must give at least one false child claim. The input checks are exact. With $L_U,L_V$ active layers the total error is at most
$$\frac{122+91L_U+109L_V}{p}.$$
This is an upper bound, capped at one. With $G_U,G_V$ gates the prover can send at most $125+90L_U+108L_V+2(G_U+G_V)$ field elements by sending three coefficients per cubic and sharing child values. This variant also needs fresh challenges and aggregation weights. [pcc:unverified]

The verifier needs $O(h\,\mathrm{poly}(n))$ work, including lookup tables. Honest proving with explicit gate tables and successive folds costs $O((2^{D_U}+2^{D_V})\,\mathrm{poly}(n))$ plus the initial sparse sumcheck. At P-61 these cubes have **1,073,741,824 and 68,719,476,736** addresses before gate work. The full circuit was not built. No verifier here supplies the missing efficient prover. [pcc:unverified]

### Deliberate false claims

[Stream controls](stream.csv) exhaust 15,045 challenge strings across five examples over the field of 17 elements. All 44,812 messages agree with a dense calculation. Adding $\delta t(2-t)$ for a current error $\delta$ passes exactly if some challenge is 0 or 2. For three bits this happens on 1,538 of 4,913 strings. [Gate controls](gate.csv) exhaust two weights and two challenges over the field of 11 elements for a single product gate. Opposite unit errors cancel at 11 of 121 weight pairs. Changing just the cubic's value at 1 hides the discrepancy at 0, 2 or 3. Exactly 7,601 of 14,641 false trials pass in each example. All honest trials pass. These small fields deliberately make soundness errors visible. [pcc:unverified]

### Reproduction and scope

Use Bash, GNU utilities, Rust 2021 and a C++20 compiler with undefined-behavior sanitizer support. Keep the [pinned sibling files](sources.sha256) and run **sha256sum -c SHA256SUMS** then **./replay.sh**. The [replay](replay.sh) runs both build modes under 4 GiB and 600 seconds per executable without S3. It trusts the inherited panel and censuses. There is no one-target measurement of setup, unsuccessful queries, witness recovery, relation collection, retries, linear algebra or final verification, and no matched Pollard rho timing. The cube-root goal remains open. [pcc:unverified]
