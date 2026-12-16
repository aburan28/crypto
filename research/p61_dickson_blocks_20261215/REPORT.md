# Splitting a P-61 label into blocks

15 December 2026 · [PR #8387](https://github.com/isogeny-labs/crypto/pull/8387) · [Prior plan](PLAN.md) · [Ranks and overlaps](ledger.csv) · [Second calculation](phases.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Where the compact representation works.** The original Dickson abscissae admit a sum of two products across any split of their exponent bits. The curve right side takes at most three. Recording which abscissae lift as a separate table changes the answer sharply. This matters when choosing a representation for the seven-sum problem of [#5289](../p61_dickson_m7_20261127/REPORT.md). [pcc:unverified]

![Ranks double at each grid line. The two series describe different matrices.](ranks.png)

[Chart source](ranks.svg) · The green matrices have 32 rows and columns. The orange matrices have 2,048 of each. The curve right side is the expression whose square root gives the vertical coordinate. [pcc:unverified]

**Even with arbitrary reordering**, a polynomial of total degree at most two on ten bits cannot list all 1,024 roots. A single zero count for sums of field elements forces at least **112 of 120 cubic coefficients** after choosing the origin. A related argument works for every full product representation of the 486 lifting abscissae with at least three nontrivial factors. [pcc:unverified]

**What remains open.** A curve equation can enforce a lift without ever writing down a mask. The finite rank bounds do not price that alternative. Pages 7 and 8 give a separate growing-family obstruction under an explicit assumption on which label bits interact. No target was solved or timed. [pcc:unverified]

## A two-product construction

Use $p=2^{61}-1$, $h=1024$, and $B=\text{0x54aa66b458b77ec}$. Let $D_k(u+u^{-1})=u^k+u^{-k}$. The root set $T$ of $D_h$ is closed under sign. For $x\in T$ put
$$R(x)=x^3-3x+B,\qquad W(x)=[R(x)\text{ is a square}],\qquad V(x)=x W(x).$$
Exactly 486 entries have $W=1$, forming the lifting list $L$. None has $R=0$. All ranks are over $\mathbb F_p$. The statements about arbitrary reorderings are separate from the following specific order. [pcc:unverified]

Take the [fixture generator](../p61_dickson_m7_20261127/p61_audit.rs) $g$ of order 4,096 in the norm-one subgroup of $\mathbb F_{p^2}$. For any odd $r$, set $a=g^r$, $H=a^2$, and
$$x(j)=aH^j+a^{-1}H^{-j},\qquad 0\le j<h.$$
The first $h$ odd powers give one representative from each inverse pair, so these are exactly the roots. In any partition of the ten bits, write $j=s+t$ with disjoint bit positions. Use one index for rows and one for columns. Define $aH^s=u+iv$ and $H^t=w+iz$ with $i^2=-1$. Then
$$x(s+t)=2uw-2vz,\qquad R(x(s+t))=B+a^3 H^{3s}H^{3t}+a^{-3}H^{-3s}H^{-3t}.$$
The last pair also descends to two products over the base field by taking twice the real coordinate. This uses only the identity $D_3(x)=x^3-3x$. [pcc:unverified]

### Exact ranks

For $x$ the two columns of each factor are independent over the extension because $H^2$ has order $h$ and the indices are distinct modulo $h$. The rank is two on every nontrivial cut. For $R$ the three columns have exponents $-3,0,3$. Scaling each row gives a Vandermonde matrix on distinct powers of $H^3$, which has order $2h$. The larger factor has full column rank three, and all three scalar weights are nonzero. Thus the rank is the smaller of three and the shorter side. Rank is unchanged by scalar extension. [pcc:unverified]

Tabulation on a five-bit split takes two lists of 32 torus elements, with two base-field coordinates per element. This is 128 field values for $x$. The same entries cubed give $R$. Indexing, products, testing lifts and subsequent sums still cost work. [pcc:unverified]

## What the lift condition changes

For a table $F$ and a specified partition, rank is the smallest number of products in $F(s,t)=\sum_i A_i(s)B_i(t)$. Unlike Boolean rank, this definition permits cancellation and arbitrary field values. Here are the [regenerated ranks](ledger.csv) for the exact fixture order. Every cut of the indicated size gives the displayed values. [pcc:unverified]

| Shorter side in bits | Cuts | $x$ | $R$ | $W$ | $V$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 2 | 2 | 2 | 2 |
| 2 | 45 | 2 | 3 | 4 | 4 |
| 3 | 120 | 2 | 3 | 8 | 8 |
| 4 | 210 | 2 | 3 | 16 | 16 |
| 5 | 126 | 2 | 3 | 32 | 32 |

### All generators and bit orders

Every odd multiplier modulo 4,096 is represented by an odd $r$ from 1 to 1,023 up to inversion and adding 2,048. Inversion fixes the trace. Adding 2,048 negates it, which is the same as sending $j$ to $1023-j$. Bitwise complementation permutes rows and columns separately, including for $W$ and $V$. No symmetry of lifting under negation is assumed. [pcc:unverified]

Across all $512\cdot126=64{,}512$ balanced cases **both** $W$ and $V$ have rank 32. Every order of the ten bits has a five-bit prefix. Consequently, for either table, a chain of matrix products reading the bits once in any fixed order needs an intermediate dimension at least 32. That dimension suffices by storing the first five bits and then successively selecting among the remaining suffixes. Explicitly the middle transition can use a $32\times16$ matrix with row the first five bits and column the last four, filled with the table values for the sixth bit just read. [pcc:unverified]

[Rust](cuts.rs) computes torus powers and uses elimination without division. [C++](minors.cpp) advances traces by a recurrence, reverses submask order, transposes wide row sets and normalizes pivots. The codes use a Legendre test and explicit square roots respectively. They give the same ranks. Both reconstruct the unordered roots. Their entire [hashed stream](cuts.sha256) agrees, including the extra 385 unbalanced cuts at $r=1$. For other multipliers the first two rank columns are unused and contain zero. [pcc:unverified]

A cut carrying $b$ bits of shared indices in a sum of products allows rank at most $2^b$ by summing over the settings. Here that gives only $b\ge5$ for a balanced mask cut. The rank calculation by itself gives no running time. [pcc:unverified]

## What happens for all cyclic shifts

Extend $j$ to $\mathbb Z/(2h)$ using the same trace formula. This repeats each root twice. For each function $F$ form the $2h$ by $2h$ matrix with entry $F(x(j+k))$. These are arbitrary shifts, with wraparound. They differ from the disjoint-bit sums on page 2. [pcc:unverified]

On the $h$ distinct roots there is a unique expansion
$$F(x)=b_0+\sum_{\ell=1}^{h-1} b_\ell D_\ell(x).$$
The positive-degree polynomials are monic of their indicated degrees. In the cyclic sequence the constant contributes frequency zero. A nonzero $b_\ell$ contributes exactly the two frequencies $\ell,-\ell$, with weights $b_\ell a^\ell,b_\ell a^{-\ell}$. These frequencies are distinct and omit $h$. The character matrix is invertible by the Vandermonde determinant. Factoring the shift matrix as that matrix times the diagonal weights times its transpose proves that its rank equals the number of nonzero frequencies. [pcc:unverified]

### Two exact calculations

The same orthogonality gives $b_0=\sum_T F/h$ and $b_\ell=\sum_T FD_\ell/(2h)$ for $\ell>0$. The [first check](ledger.rs) computes them by a forward recurrence and reconstructs all values by backward evaluation. The [second](phases.cpp) independently computes all 2,048 transform values in the quadratic extension. [pcc:unverified]

| Function | Nonzero basis coefficients | Degree | Cyclic rank |
|---|---:|---:|---:|
| Root $x$ | 1 | 1 | 2 |
| Curve right side $R$ | 2 | 3 | 3 |
| Lift mask $W$ | 1,023 | 1,023 | 2,045 |
| Masked root $V$ | 1,024 | 1,023 | 2,047 |

The only missing mask coefficient is $b_{512}$. Since $D_{512}^2=2$ on $T$, the two signs of this square root cancel exactly among the 486 lifts, 243 of each. Thus even the shorter description of $W$ still needs degree 1,023 as a polynomial in $x$. For both $W$ and $V$, any expression using constants, $x$, additions, subtractions and multiplications requires multiplication depth at least ten, since degree can at most double per layer. Direct square-root witnesses do not have to use such an expression. [pcc:unverified]

## A test that survives arbitrary reordering

Take $c$ to be the smallest lifting root whose negative does not lift, as [specified before the calculation](https://github.com/isogeny-labs/crypto/blob/ce9d2044dfba6a04d6dedace7a44bdde140bc027/research/p61_dickson_blocks_20261215/PLAN.md). The two calculations give
$$c=5876639130146854,\qquad -c=2299966370083547097\pmod p.$$
There is **no** sum of seven elements of $T\setminus\{-c\}$ equal to $-c$, even with repetition. This is addition of residues in $\mathbb F_p$. The seven-sum question for curve points in [#8385](../p61_dickson_coefficients_20261215/REPORT.md) is different. [pcc:unverified]

### Why the calculation suffices

Partition the 1,023 permitted letters into classes of 512 and 511. In any seven terms some four lie in one class. Generate all three-letter multisets and store their sums. Visit every four-letter multiset within either class and test its complement against that exact support. Duplicates among triples may be removed because the question is existence. An exact match gives a valid seven-term sum, even if its partition is not unique. [pcc:unverified]

| Work per traversal | Count |
|---|---:|
| Three-letter multisets | 178,956,800 |
| Different sums stored | 178,435,070 |
| Four-letter multisets in the larger class | 2,896,986,240 |
| Four-letter multisets in the smaller class | 2,874,485,376 |
| Complement tests | 5,771,471,616 |
| Matches | 0 |

[Rust](anchor.rs) reconstructs $T$ by ten levels of inverse images of zero, splits the sorted letters at the midpoint and probes a $2^{29}$-slot table of full 64-bit keys, using 4 GiB for the slots. [C++](face.cpp) starts with the torus, splits by parity of sorted index and sorts the triple sums. Its storage includes 178,956,800 eight-byte positions and $2^{27}$ buckets of 16 bytes in this build. The bucket masks only reject. Every surviving lookup compares full residues. [pcc:unverified]

On the seven letters 1 through 7, direct enumeration gives 1, 20,664 and 0 ordered words for targets 7, 20 and 50 respectively. The [first partition](anchor.csv) finds 35 matching quadruples at 20 and the [second](face.csv) finds 29. This illustrates why the existence test cannot be used as a multiplicity counter. [pcc:unverified]

## What a three-dimensional face forces

Let $F$ be a bijection from the ten-bit cube onto $T$. Flip individual bits so the origin maps to $c$. Write $F_S$ for its value with exactly the bits in $S$ set. The coefficient on any triple $\{i,j,k\}$ in the unique multilinear representation is the alternating difference on the face through the origin. A zero coefficient would give
$$-F_{ijk}+F_{ij}+F_{ik}+F_{jk}-F_i-F_j-F_k=-c.$$
All seven **signed** terms are roots by sign symmetry. The certificate on page 5 requires at least one of the signed terms to equal $-c$. None of the four negative terms can do so by injectivity. Thus the unique preimage of $-c$ has to be one of the three weight-two positions. A fixed pair occurs in eight triples. At least $120-8=112$ cubic coefficients are nonzero. This counts coefficients at the chosen origin. Flipping bits preserves the upper bound on total degree. [pcc:unverified]

A sum of functions of at most two bits has zero difference on every such face. More generally, if each summand reads at most $q\ge3$ bits, at least $\lceil112/\binom q3\rceil$ summands are necessary. A summand cannot contribute to a triple it does not contain. [pcc:unverified]

### Missing labels and other products

Suppose a formula has distinct valid outputs on selected labels including $c$. Call the remaining labels holes. Every full three-face through $c$ on which the difference vanishes has to contain the preimage of $-c$. If all differences vanish, choose one set bit from every hole and one from that preimage, if present. These bits meet every triple. Otherwise the unhit triple gives a complete face excluding the opposite. At least eight bits are needed to meet every triple of ten, hence at least seven holes, or eight if the opposite is absent. No bound of this type is claimed for lists omitting $c$. [pcc:unverified]

In a bijection onto $L$ the opposite is always absent. On any Cartesian product with at least three nontrivial factors, choose one alternative in each of three factors at the label of $c$. The same signed equation is impossible. Thus the table cannot be a sum of arbitrary functions each reading at most two factors, including on the full product of size $2\cdot3^5=486$. The argument uses no ordering within any factor. [pcc:unverified]

## A uniform bound for fractional linear changes

Here $p>2$, $1\le h<p$, and $T$ can include all geometric roots of $D_h$. We extend the shifted trace calculation in [#8386](../p61_dickson_parametrization_20261215/REPORT.md). For a fractional linear transformation $\psi$ other than $x\mapsto x$ and $x\mapsto -x$, the proposed bound is
$$|\{x\in T:\psi(x)\in T\}|\le
K=\max\{(108h^2)^{1/3},48h^2/p\}.$$

Work over the algebraic closure. Put $q(u)=u+u^{-1}$ and form the curve $q(v)=\psi(q(u))$ in $\mathbb P^1\times\mathbb P^1$. The two trace covers are finite flat of degree two and generically separable. The product has no vertical or isolated components and is generically reduced. On each normalized component the two projections have the same degree $m$ by comparing degrees of the common composite. Their degrees sum to two in each direction. By the genus bound for bidegree $(m,m)$, the genus is at most $(m-1)^2\le1$. [pcc:unverified]

### Independence and multiplicity

A multiplicative dependence modulo constants forces the two absolute exponents to agree, since $u,v$ have the same degree. Thus $v=d u^{\pm1}$ for a constant $d$. The rational identity $q(v)=\psi(q(u))$ is invariant under $u\mapsto u^{-1}$. Comparing coefficients gives $d=d^{-1}$ and $\psi(x)=\pm x$, excluded. [pcc:unverified]

Apply [Corvaja and Zannier, Theorem 2, p. 1929](https://ems.press/content/serial-article-files/31918#page=3) to $-u^{2h}$ and $-v^{2h}$. Each has degree $2hm$ prime to $p$, so its differential is nonzero. Their zeros and poles form a set $S$ with at most $4m$ points. Thus $\chi=|S|+2g-2\le4m$. The cited common-zero bound after subtracting one is at most
$$\max\{3(32h^2m^3)^{1/3},48h^2m^2/p\}.$$
Replace $m^2$ in the second term by $2m$ before summing. Both bounds are then linear in $m$. Every root has two distinct reciprocal lifts because $u^{2h}=-1$ excludes $\pm1$. Each good pair of roots therefore gives four lift pairs. Normalization reaches each pair, even at singularities, and each contributes at least one outside $S$. Divide the summed estimate by four to obtain $K$. [pcc:unverified]

## How many other bits must be visible?

Let labels form a full product $(a,b,z)$ with $s$ choices of $a$, $\ell$ choices of $b$ and $N$ labels altogether. Consider formulas
$$F(a,b,z)=\phi_{a,b}(t(b,z)),$$
where each $\phi$ is fractional linear or constant. Both the inner function and the dependence of $\phi$ on its indices can be arbitrary. The variables $b$ are visible on both sides. Count only defined outputs in $T$. Retain one label per distinct output up to sign, say $M$ labels, losing at most a factor two. [pcc:unverified]

At fixed $(b,z)$ count ordered pairs of distinct selected labels. By Cauchy–Schwarz the total is at least $M^2s/N-M$. Fix $a\ne a'$ and $b$. A constant slice permits at most one retained pair. Otherwise the second output is a fractional linear transformation of the first. The two sign identities cannot occur on any retained pair. Page 7 bounds all other cases by $K$, since the first outputs are distinct. Hence
$$M^2s/N-M\le s(s-1)\ell K,\qquad M\le N/s+\sqrt{N(s-1)\ell K}.$$

### Growing Boolean cubes

Let $h=\Theta(p^{1/7})$ and $N=2^d=\Theta(h)$. Then $K=O(h^{2/3})$. For a sum or product of univariate bit functions, any block can play the role of $a$ with $\ell=1$. Choose a power of two $s=\Theta(h^{1/9})$. The number of distinct root hits is $O(h^{8/9})$, even with failed labels. [pcc:unverified]

Conversely suppose $M\ge\delta N$ for fixed $\delta>0$. Choose a fixed $k$ with $s=2^k>2/\delta$. The inequality forces $\ell=\Omega(h^{1/3})$, so at least $(\log_2 h)/3-O_\delta(1)$ Boolean bits must be shared in any such decomposition for these $k$ bits. [pcc:unverified]

For a sum of local functions join every pair of bits occurring in one summand. For **any** $k$ bits take their outside neighbors as $b$. The terms touching the chosen bits give a translation and the other terms give $t$. The sum of the degrees of any $k$ vertices is at least their outside neighborhood size. Averaging over all choices gives $\Omega(d^2)$ edges. At fixed arity, this requires $\Omega(d^2)$ summands. It exceeds a linear incident-bit budget if each such term is wired separately. The bound leaves auxiliary variables, shared computations and more general compositions open. [pcc:unverified]

## Exact overlaps and the open cost question

For the fixed prime, [two](ledger.rs) [calculations](phases.csv) count ordered pairs of distinct roots with a specified nonzero difference or a specified ratio other than $\pm1$. The table counts how many such values have each multiplicity. No multiplicity exceeds two. The ratio $-1$ occurs for 1,024 ordered pairs on $T$ and 222 on $L$. [pcc:unverified]

| List | Difference once | Twice | Ratio once | Twice |
|---|---:|---:|---:|---:|
| $T$ | 1,024 | 523,264 | 0 | 523,264 |
| $L$ | 186,870 | 24,420 | 186,648 | 24,420 |

A complete additive table $A_i+B_j$ of distinct roots cannot have two rows and three columns, by comparing rows. In a rank-one table $A_iB_j$ there are no zero factors. With at least three columns every pair of rows must have ratio $-1$. Hence there are at most two rows. A full rank-one listing on $L$ with two nontrivial factors is impossible because $L$ lacks some opposites. On $T$, paired signs do realize a two-row table. For a balanced split the two-product construction on page 2 therefore achieves the minimum over all reorders. [pcc:unverified]

### Hits without requiring the chosen root

For a sum of ten one-bit functions, keep one input per distinct root hit. Group inputs by their last six bits. An unordered pair within a group gives one of $(3^4-1)/2=40$ nonzero signed differences of the first four bits up to reversal. Each fixes a field difference up to sign, so at most two pairs can use it across all groups. With 137 hits the 64 groups already require at least $55+9\cdot3=82$ pairs by balancing. Thus at most **136** roots can be hit. [pcc:unverified]

For a product of one-bit functions retain one input per sign class of hits. All factors there are nonzero. Each signed difference now fixes a ratio up to inversion, excluding $\pm1$. The only two ordered realizations of a ratio on $T$ are simultaneous negatives, so only one survives. At most 40 within-group pairs permit at most $64+40=104$ representatives and **208** distinct roots. Both ceilings allow arbitrary misses. [pcc:unverified]

### Cost and reproduction

With $n=\lceil\log_2 p\rceil$ and $d=\Theta(n)$ exponent bits, a chain multiplying one selected torus factor per bit with a separate full field element on each link routes $\Omega(n^2)$ bits. This literal solution exceeds the linear incident-size assumption of [#8369](../p61_fixed_exponent_20261215/REPORT.md). A compact multi-input predicate enforcing lifts implicitly remains open. No efficient seven-sum evaluator follows here. Preprocessing, unsuccessful curve queries, witness checks, relation collection, linear algebra and final verification have no new measured cost. There is no matched Pollard rho comparison. [pcc:unverified]

Run **sha256sum -c SHA256SUMS** then **./replay.sh** in this directory. Use a 64-bit host, Bash, GNU utilities, recent Rust and g++ with C++20. Each executable has a 12 GiB address-space cap, at most four workers and a 1,200-second timeout. **./replay.sh --small** uses the two committed full coefficient rows and runs all other checks. No service or S3 is required. The [PDF build](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

In the [second ledger](phases.csv), overlap rows list distinct differences, distinct nonexceptional ratios, negative pairs and singleton nonexceptional ratios. Cyclic rows list support, presence at 0 and 1,024, then the largest missing frequency in 1 through 1,023 or zero. The halves row lists the two counts at degree 512, with two unused zeros. All results are proposed for review. [pcc:unverified]
