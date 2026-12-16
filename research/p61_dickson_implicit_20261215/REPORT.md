# Can a seven-sum ignore the lift mask?

15 December 2026 · [PR #8388](https://github.com/isogeny-labs/crypto/pull/8388) · [Prior plan](PLAN.md) · [Twist](twist.csv) · [Control results](correction.csv) · [Conversion table](shapes.csv) · [Bounds](cost.csv) · [Replay](replay.sh)

**Yes for existence on the fixed P-61 alphabet.** For a nonidentity rational endpoint, a legal seven-leaf chord representation exists exactly when **some nonconstant multiset of seven Dickson roots** passes the geometric summation-polynomial test. Repetitions are allowed. The geometric test can use all 1,024 roots without imposing the 486-entry lift restriction. The eventual legal word may use different coordinates. This is a proposed reduction for review. [pcc:unverified]

**Counts need a correction.** Two independent methods agree on 3,290 small coordinate multisets. Over all curve points, lengths and two weighting rules, 1,106 of 2,352 counts change on restricting to rational lifts. In 16 of these cases a positive count drops to zero. The corrected counts agree with the rational calculation in every case. [pcc:unverified]

![The numbers above the bars count disagreements before correction. None remained after correction.](controls.png)

[Chart source](controls.svg) · Each bar covers a different curve $y^2=x^3-3x+B$. The height counts all cases tested on that curve. The controls are deterministic. [pcc:unverified]

**The main remaining cost.** The reduction avoids the explicit lift mask studied in [#8387](../p61_dickson_blocks_20261215/REPORT.md) by testing a bounded-degree equation on coordinates. A complete scan would still visit **239,087,463,231,051,776** nonconstant multisets per endpoint. No fast zero counter or cold speed comparison follows here. [pcc:unverified]

## Which extension points can contribute?

Let $E:y^2=f(x)=x^3+Ax+B$ be nonsingular over $\mathbb F_p$, $p>3$, with odd rational group order. Use a set $T$ of $h$ distinct rational coordinates and let $L$ be its lifting subset. The cubic has no rational zero. Its three roots form one orbit of length three, so $E(\mathbb F_{p^2})$ also has no nonzero two-torsion. Each coordinate supplies two signs over the quadratic extension. [pcc:unverified]

Write $O$ for the identity and $Q$ for a nonidentity rational endpoint. A coordinate multiset is **geometrically successful** if some signs sum to $Q$ in the extension. The solutions at $Q$ and $-Q$ correspond by global negation. For $O$ use the zero-sum test. Let $U_j(Q)$ count the successful multisets of size $j$ once each. [pcc:unverified]

Frobenius fixes each letter with coordinate in $L$ and negates each remaining letter. Split a successful sum into rational part $P$ and remaining part $N$. Then $P+N=P-N=Q$. Thus $2N=O$ and $N=O$. The rational subword still sums to $Q$. [pcc:unverified]

### Prior result and limits

[Semaev 2015, §4.1, Lemmas 1 and 2](https://arxiv.org/pdf/1504.01175#page=5) gives the extension-block argument at shortest length. See also [Semaev 2004, Theorem 1 and §3](https://github.com/isogeny-labs/crypto/blob/d79d13c7dac752f2b70601f45475de5907be3a67/research/semaev_source_audit_20261110/README.md) and [Diem 2011, Proposition 2.1 and Lemmas 3.4–3.5](https://doi.org/10.1112/S0010437X10005075). The underlying criterion is geometric. We use a projective version below to track multiplicities. The [repository's geometric theorem](https://github.com/isogeny-labs/crypto/blob/d79d13c7dac752f2b70601f45475de5907be3a67/research/theorem_census_20261109/lean/RecursiveSemaevGeometry.lean#L57) is a source reference. We did not run Lean. [pcc:unverified]

At minimum length across **all** positive lengths there can be no extension-only letter. Two sign choices at $Q$ on the same tuple would force their changed positions to sum to zero, since twice that subsum vanishes. Removing them gives a shorter solution. Changing every position would give $Q=-Q$. Thus at minimum length each ordered successful tuple supplies exactly one signing for $Q$. An odd-only search may miss a shorter even solution. [pcc:unverified]

Odd order matters. On $y^2=x^3-3x$ over $\mathbb F_7$, take only $x=5$. Neither sign is rational, yet doubling either gives $(0,0)$. This is the deliberate failure in [forms.rs](forms.rs). [pcc:unverified]

## One support question at length seven

For the support statement assume the rational group has odd prime order and $|L|\ge2$. A word is **legal** when each addition after the first uses a leaf whose abscissa differs from the running sum's. An unrestricted rational word is **mixed** if at least two signed letters differ. The [mixed-word theorem and construction in #8359](../p61_chord_support_20261215/REPORT.md#the-two-word-criterion) give legal support from mixed support at the same nonzero endpoint, with replacement allowed. [pcc:unverified]

### A sufficient test before any endpoint

Require $U_5(O)=0$. This rules out every odd zero word of length at most five, since opposite pairs extend such a word to five. For any $Q\ne O$, the following are equivalent. [pcc:unverified]

1. A legal rational word of length seven sums to $Q$.
2. Some geometrically successful coordinate multiset of length seven uses at least two distinct coordinates.

A legal word has two different initial coordinates. Conversely take any geometric signing in condition 2. Its extension-only letters sum to zero. There are at most six of them because $Q$ is nonzero. Their number is even by the five-term test. If none occur, the word is rational and mixed. Otherwise delete them and insert enough pairs of opposite rational letters to restore length seven. This gives a mixed rational word. Apply the cited construction. [pcc:unverified]

This establishes whole-endpoint existence. It does not preserve a given prefix or prove that a particular geometric tuple itself lifts. If a coordinate tuple is supplied, it suffices to check the rational coordinates and find signs on the retained positions, with at most $2^7$ sign choices. An empty oracle answer still requires a complete search or a certificate. [pcc:unverified]

### A stronger test for exact counts

Orient one letter at each of the $h$ coordinates. A signed net is the integer vector of positive minus negative occurrences. Its norm is the sum of absolute values. Say that the set has **no short relation** if no nonzero net of norm at most six sums to $O$. This is equivalent to
$$U_5(O)=0,\qquad U_6(O)=\binom{h+2}{3}.$$
The displayed six-term count is exactly the number of all-even multisets, which always succeed. If there is a short relation, halve its coefficients while all are even. This is valid by the absence of two-torsion. Pad the remaining nonzero relation with pairs to length five or six. An odd coordinate multiplicity survives, violating one of the two tests. The reverse implication follows by taking a signing of any extra multiset. [pcc:unverified]

## Why the fixed P-61 set passes

Use [#5289](../p61_dickson_m7_20261127/PROOF_NOTE.md) at scale one. The modulus is $p=2^{61}-1$, $A=-3$, $B=\text{0x54aa66b458b77ec}$, with supplied prime order 2305843010027268529. The 1,024 abscissae are the roots of $D_{1024}$ with $D_1(x)=x$ and $D_{2j}=D_j^2-2$. The set is stable under negation. [pcc:unverified]

Because $-1$ is nonsquare, the nonlifting points are $(x,iy)$ with $i^2=-1$ and $y\in\mathbb F_p$. Sending them to $(-x,y)$ identifies their sums with sums on the twist of constant $-B$. This is a Weierstrass isomorphism over the extension. The remaining 538 coordinates on that twist complement the 486 lifting coordinates after negating $x$. [pcc:unverified]

| Census modulo simultaneous sign | Rational | Twist |
|---|---:|---:|
| Axes | 486 | 538 |
| Norm exactly two | 236,196 | 289,444 |
| Norm one through three | 76,764,348 | 104,104,076 |
| Repeated abscissae in that list | 0 | 0 |

### Why radius three suffices

For $b$ axes the size of the final list must be
$$2b+b^2+2b(b-1)+4\binom b3.$$
These terms count units and triples on one axis, pairs, triples on two axes and triples on three. Every listed image is finite. Distinct abscissae give injectivity up to simultaneous sign. Odd order excludes a nonzero image equal to its negative. Splitting a short nonzero net into two parts of norm at most three would therefore contradict the census. A zero relation across both groups would split into zero relations in each by Frobenius. [pcc:unverified]

The [rational digest](../p61_dickson_multiplicity_20261215/spectrum.csv) and [twist digest](twist.csv) each agree between inverse-tree quadratic formulas and oriented torus additions. The [replay](replay.sh) pins the two implementations from [#8376](../p61_dickson_multiplicity_20261215/REPORT.md). The two full arrays alone take 614,114,784 and 832,832,608 bytes respectively, in separate runs. A general radius-three enumeration takes cubic work up to logarithms. It is an independent finite certificate, too costly to assume as general setup. [pcc:unverified]

## From geometric multisets to rational rows

Assume no short relation. Fix $Q\ne O$. For a given successful multiset of size $j\le7$ two signings giving $Q$ can differ only on a zero subsum. Its size is at most six since changing every sign would change $Q$. Its net is therefore zero. This gives a **unique net for that multiset**, even when the signing is not unique. The extension-only part also has size at most six and zero net. [pcc:unverified]

Let $R_j$ count signed rational nets of norm exactly $j$ with endpoint $Q$. Given one such net, every compatible multiset consists of its absolute multiplicities plus any pairs of equal coordinates. All $h$ axes can take pairs. The [padding test](padding.cpp) checks the first identity. Formal inversion gives the second.
$$U_j=\sum_{t=0}^{\lfloor j/2\rfloor}\binom{h+t-1}{t}R_{j-2t},
\qquad R_j=\sum_{t=0}^{\lfloor j/2\rfloor}(-1)^t\binom ht U_{j-2t}.$$
Equivalently multiply the ordinary series by $(1-z^2)^h$. For the odd nets through seven the coefficients on $(U_7,U_5,U_3,U_1)$ at $h=1024$ are $(1,-1023,522753,-177910271)$. These are counts of nets before asking for legal chord order. [pcc:unverified]

### A fixed conversion table for legal and ordinary counts

For the original P-61 curve, [#8385](../p61_dickson_coefficients_20261215/REPORT.md) also found zero rational seven-letter words at the identity. We rely on that [pinned row](../p61_dickson_coefficients_20261215/panel.csv). Hence a forbidden chord at any step up to seven is exactly a forbidden formal step. For each odd shape $\nu$ (the partition of a net's absolute multiplicities) the [prior table](../p61_dickson_multiplicity_20261215/shapes.csv) gives the ordinary and legal seven-word counts per net. All odd shapes except the single part 7 have legal orderings. [pcc:unverified]

Let $C_\lambda$ count geometrically successful multisets of shape $\lambda$. Write $A_{\nu\lambda}$ for the number of ways to add pairs to one fixed net of shape $\nu$ and obtain shape $\lambda$. Existing coordinates are distinguished, fresh coordinates are chosen without order, then assigned positive pair counts. This is unit upper triangular by size. To evaluate any desired count with weight $w_\nu$ per net, solve $Av=w$ and take $\sum_\lambda C_\lambda v_\lambda$. [shapes.rs](shapes.rs) checks all 26 rows of the [inverse weights](shapes.csv). Its global mass column sums over nonidentity rational endpoints, allowing the same multiset at different endpoints. No endpoint histogram was enumerated. [pcc:unverified]

## Recovering weighted words from support

Assign a weight $w_i$ to coordinate $i$, the same on both signs. Work through degree seven over the rationals or a field of characteristic greater than seven. For a fixed net on one axis with absolute multiplicity $k$ define
$$P_k(w)=\sum_{k+2j\le7}\frac{(wz)^{k+2j}}{(k+j)!\,j!},
\qquad D(w)=P_0(w)-P_2(w),\qquad L_k(w)=\frac{P_k(w)-P_{k+2}(w)}{D(w)}.$$
The sum is over $j\ge0$. The denominator has constant one and $L_0=1$. Products of the $P_k$ on rational axes count all sign allocations of a specified net in exponential generating form. A signed net already specifies the orientation when $k>0$. [pcc:unverified]

For each geometrically successful multiset with multiplicities $a_i$, take its weight to be $\prod_i L_{a_i}(w_i)$. Sum once per multiset through length seven at $Q\ne O$, then multiply by
$$\frac{\prod_{i\in T}D(w_i)}{\prod_{i\notin L}P_0(w_i)}.$$
Here the denominator ranges over $T\setminus L$. The coefficient of $z^j$ times $j!$ is the ordinary weighted **rational** count. Indeed, for a fixed net the allowed multiplicities on one axis are $k,k+2,\ldots$. Their $L$ weights telescope to $P_k/D$. Truncation by total multiset size loses no term because $L_a$ starts in degree at least $a$. The prefactor cancels the denominators and removes precisely the $P_0$ factors of the nonlifting axes. This uses the full no-short-relation hypothesis. [pcc:unverified]

The prefactor still needs lift information. It can be computed once per weighting rule in $O(h)$ field operations besides finding lifts. Weights originally specified only on lifts may be extended arbitrarily to the other coordinates. Any invocation of this identity must pay for multiset sums with the new weights. [pcc:unverified]

### A control with collisions

[padding.cpp](padding.cpp) uses groups of orders 1,009 and 997, each with steps 1, 7 and 49. The groups have no relation through norm seven, but $4=7-3$ already gives two different norm-four nets. At length seven, [224 nonzero endpoints](padding.csv) have support, 784 are missed, and 34 have multiple norm-seven nets. All coefficients agree with independent ordered-word counts for unit weights and weights 1 through 6. The identity check on these controls uses the absence of any nonzero relation through norm seven. [pcc:unverified]

## Counting geometric signs at repeated roots

For a fixed tuple define a binary form $F_j(X,Z)$ whose projective roots are the abscissae of its $j$-letter signed sums, one root per pair of opposite sign assignments. Use $(1:0)$ for $O$. Start with $F_1=X-x_1 Z$. To add coordinate $t$, homogenize Semaev's third polynomial in the previous abscissa $(U:V)$ and output $(X:Z)$. Write it as $q=aU^2+bUV+cV^2$ with
$$a=(X-tZ)^2,\quad b=-2tX^2-2(t^2+A)XZ-(2tA+4B)Z^2,$$
$$c=t^2X^2-2(tA+2B)XZ+(A^2-4tB)Z^2.$$
Take $F_{j+1}=\operatorname{Res}_{U,V}(F_j,q)$, of output degree $2^j$. For each linear factor in the first input the resultant contributes the two sum and difference roots, counting coincidences. At the previous infinity the factor is $(X-tZ)^2$. At a repeated finite abscissa $t$ the coefficient of $XZ$ is $-4f(t)\ne0$, so the two roots are infinity and the tangent result. At other finite inputs the leading coefficient is nonzero. Thus specialization loses no factor. [pcc:unverified]

Each sign orbit over an affine rational $x(Q)$ contributes exactly one assignment to $Q$, because $Q\ne -Q$. At infinity **both** assignments contribute. The geometric signed counts are therefore the multiplicity of $x(Q)$ or twice the multiplicity at infinity. Root multiplicity is taken in the projective form even if the affine degree drops. Degree at seven is 64. [pcc:unverified]

### Independent implementations

If $F_j=\sum_{i=0}^d f_i U^i V^{d-i}$, the diagonal contribution is $f_i^2 a^{d-i}c^i$. For $i<l$ the contribution is
$$f_i f_l a^{d-l} c^i S_{l-i},\quad S_0=2,\quad S_1=-b,\quad S_k=-bS_{k-1}-acS_{k-2}.$$
Expand at the two roots of the quadratic to obtain the identity when $a\ne0$. Polynomial continuation gives it also at $a=0$. [Rust](forms.rs) uses these formulas and repeated division. [C++](extension.cpp) independently enumerates signs and complete point additions in the quadratic extension. They agree on the entire [hashed ledger](forms.sha256), including the infinity column and all finite base-field abscissae. The finite columns record both endpoint signs combined. [pcc:unverified]

## A correction without any short-relation hypothesis

Keep the odd-order assumption. Let $G_j(Q)$ count ordered geometric sign words, $A_j(Q)$ rational words and $B_j$ extension-only words summing to $O$. Use symmetric weights and exponential series in $z$ with the empty word at $O$. In small characteristic use the integral recurrences below. By Frobenius the two types of positions contribute independently and the binomial coefficient counts their interleavings. Hence
$$G_Q=A_Q B,\qquad G_O=A_O B.$$
For the identity mark a rational first letter. Define $H_j$ as that weighted subcount of $G_j(O)$. In a geometric calculation this requires only one rational lift condition. The remaining word is unrestricted. In exponential series $H=\sum_{j\ge1} H_j z^{j-1}/(j-1)!=A'_O B$. [pcc:unverified]

For each $j=1,\ldots,7$ compute, in this order,
$$A_j(O)=H_j-\sum_{l=1}^{j-1}\binom{j-1}{l-1}A_l(O)B_{j-l},$$
$$B_j=G_j(O)-\sum_{l=1}^j\binom jl A_l(O)B_{j-l}.$$
Here $B_0=1$. The same triangular division of $G_Q$ by $B$ gives every rational count. No divisions are needed in the coefficient recurrences. At $Q\ne O$ the order-seven answer needs the identity corrections only through six. Computing $H_j$ by summing over all possible marked letters still incurs those calls. A single joint count would have to incorporate the mark. [pcc:unverified]

### Ten small curves

For $p=11,19$ take every nonsingular $y^2=x^3-3x+B$ with $B\ne0$, no rational two-torsion and at least two abscissae of each type. For each curve take the first two rational-lifting and first two nonlifting coordinates in increasing order within each class. The [correction check](correction.cpp) compares to separate dynamic programs on the curve and twist. It uses unit weights and weights 1, 2, 3, 4 in that order. [pcc:unverified]

There are 329 multisets through seven per curve. Of 2,352 endpoint, weight and length combinations, 698 rational counts vanish. Without correction, 106 identity counts and 1,000 later affine counts disagree. The [16 false hits](correction.csv) all occur at $p=19,B=9$. All 288 reached nonidentity endpoint and weight pairs agree at the first positive length. The other 28 pairs are misses throughout. [pcc:unverified]

## How often the coordinate tests fail

Use the [model family of #5289](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together). On the original curve use coordinates $x_i=s t_i$ with $s=u^{-2}$ and $u$ uniform nonzero. Here require $AB\ne0$, $0\notin T$. Also consider $x_i=s+t_i$ with uniform $s$, where these two restrictions are unnecessary. We bound the probability of a geometric zero for a fixed multiset with some odd multiplicity. [pcc:unverified]

### Why the specialized polynomial is nonzero

Work over the algebraic closure of the constants with indeterminate $s$. Each squarefree cubic $f(x_i(s))$ has a nontrivial square class. Distinct labels give different classes, since equal classes would have identical root sets. Under scaling compare the monic coefficients $A/t_i^2,B/t_i^3$. Under translation compare $3t_i$. [pcc:unverified]

In the multiquadratic compositum the different labels thus have distinct sign characters, even if dependent. A constant sum of these points would have zero signed multiplicity at each label. Indeed apply all automorphisms, weight by the character of a chosen label and sum in the group. Orthogonality kills the constant and all other labels. A nonzero integer multiple of the chosen varying point cannot be constant, since nonzero multiplication is finite. Therefore a tuple with some odd multiplicity cannot sum to zero identically with any signs. [pcc:unverified]

For $m$ labels the test $F_{m-1}(x_m,1)$ has degree at most $(m-1)2^{m-2}$ in $s$. Give $X,s$ weight one and $Z$ weight zero. In the recurrence on page 7, $a,b,c$ have weights at most 2, 3, 4. The multiplier of $f_i f_l$ has weight at most $2d+i+l$. If $F_j$ has weight at most $W_j$, then $f_i$ has weight at most $W_j-i$. Thus $W_{j+1}\le2W_j+2d$, with $W_1=1$ and $d=2^{j-1}$. This proves the degree bound. [pcc:unverified]

### Removing a known root at scale zero

The five-term test has at most 32 bad parameters. For six the initial bound is 80. In the scaling case all coordinates at zero are zero. Over $\overline{\mathbb F}_p[[s]]$ each ordinate has two series lifts since $B\ne0$. Among the first five letters ten sign orbits have a three-to-two split at zero, so their partial sums lie over zero. Each contributes a vanishing factor to $F_5(x_6,1)$. The linear factors can be normalized to have a unit coefficient. Their product and $F_5$ are primitive by the specialization argument on page 7, hence differ by a unit. At least ten zeros counted with multiplicity occur at $s=0$, leaving at most **70** nonzero bad parameters. [pcc:unverified]

## Conditional costs and the remaining bottleneck

Put $M_j=\binom{h+j-1}{j}$. For $T=-T$ and $p\equiv3\bmod4$, the bad event under scaling is invariant under $s\mapsto-s$. Thus the uniform nonzero square and uniform nonzero parameter give the same probability. Union bounds for the five-term test alone and both tests together are respectively
$$\eta_5=\frac{32M_5}{p-1},\qquad
\eta_{5,6}=\frac{32M_5+70(M_6-M_3)}{p-1}.$$
For arbitrary scaling without this symmetry allow twice these bounds. For translation replace 70 by 80 and $p-1$ by $p$. With $h=\Theta(p^{1/7})$ the bounds are $O(h^{-2})$ and $O(h^{-1})$. At P-61 the scaling bounds round up to **0.000131485** and **0.049458618**. These bounds apply before the model acceptance coin. Query misses are separate. [pcc:unverified]

### A cost for rejecting an unsuitable model

Suppose an earlier rule accepts with probability at least $1/c$. If the new test rejects probability at most $\eta$ before weighting, the combined rule takes at most $c/(1-c\eta)$ proposals in expectation when $c\eta<1$. The earlier expected draw ceiling grows by at most the factor $1/(1-c\eta)$, since restricting the accepted set can only decrease its unnormalized nonnegative cost. The [integer calculation](cost.rs) uses published rounded bounds. [pcc:unverified]

| Inherited rule and added test | Model trials | Uniform endpoint draws |
|---|---:|---:|
| [Scaled linear](../p61_chord_support_20261215/weights.csv), five | 14.026 | 123,073,416 |
| [Shifted linear](../p61_chord_support_20261215/weights.csv), five | 14.026 | 61,540,059 |
| [Scaled clipped](../p61_dickson_m7_20261127/PROOF_NOTE.md#an-observable-acceptance-rule-for-one-target), both | 1.326 | 183,149,756 |

These are conditional ceilings on expectations with $c=14,14,1.244$. They include the earlier model and dependency retry assumptions. They describe randomized models. Testing only after the coin still costs up to one or two additional support counts per proposed model, along with setup and lift tests. A naive five-term scan alone takes $M_5=9{,}474{,}438{,}804{,}480$ coordinate tests. [pcc:unverified]

### What would have to be fast

The desired whole-target decision is a zero test on the Dickson grid, with a nonconstant-coordinate restriction. If a decision also supports prefixes of a sorted coordinate encoding, at most $7\lceil\log_2 h\rceil$ additional decisions isolate a tuple after a hit. This uses geometric prefixes and applies replacement only after all coordinates are fixed. No fast prefix method is supplied. [pcc:unverified]

## Scope, work ledger and offline checks

For $h=\Theta(p^{1/7})$ the [proposed cost target in #5289](../p61_dickson_m7_20261127/PROOF_NOTE.md#conditional-cube-root-algorithm-gate) allows a total $O(h^{7/3})$ on its stated arithmetic model. Assuming $O(h)$ expected draws, all setup including the model tests has to fit within this total. Search and recovery together need $O(h^{4/3})$ per draw on average. Prefix recovery can introduce an extra logarithm, which must fit the bound. The fixed-degree resultant is cheap on one tuple. Exhausting all tuples takes order $h^7$ inspections even after removing permutations and constant inputs. [pcc:unverified]

**Preprocessing.** Building the lift list and signed points is separate from proving the model hypotheses. Page 4 uses large finite arrays. Pages 9 and 10 instead require counts over the coordinate grid. Neither procedure supplies a fast general model check. [pcc:unverified]

**Misses and witnesses.** A naive complete miss for seven terms at P-61 visits $M_7-h$ entries. The degree-64 output test is additional work per entry. Once coordinates are supplied, checking signs and reordering are bounded at fixed arity. The earlier [four-coefficient calculation](../p61_dickson_coefficients_20261215/REPORT.md) used a much smaller list traversal. No improvement in wall time is claimed. [pcc:unverified]

**End to end.** The prior conditional analysis also charges relation collection, sparse dependencies, retries and final verification. This study performs none of those stages on a target. The complete $O(p^{1/3})$ result and a matched one-target time against Pollard rho remain open. [pcc:unverified]

### Reproduction

Use a 64-bit host with Bash, GNU utilities, recent Rust, g++ with C++20, OpenSSL development headers and GMP C++ support. Keep the sibling studies identified by [sources.sha256](sources.sha256). Run `sha256sum -c SHA256SUMS` then `./replay.sh`. The algebraic and counting checks use the fixed [plan](PLAN.md). No network, S3 access, target or random input is needed. The [PDF build](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

The full replay recomputes both original and twist spectra twice, once by each method. The short mode `./replay.sh --small` uses the committed spectra. Both modes run the multiset, correction, weighting, shape and cost checks in optimized and checked builds. Each executable has a 4 GiB address-space limit and a 600-second timeout. The inherited seven-term identity count and model bounds are pinned inputs. Those expensive prior studies are not rerun here. No formal certification is claimed. [pcc:unverified]
