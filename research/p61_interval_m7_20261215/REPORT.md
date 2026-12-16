# P-61 with a short interval of seven summands

15 December 2026 · [PR #8357](https://github.com/isogeny-labs/crypto/pull/8357) follows [#8355](https://github.com/isogeny-labs/crypto/pull/8355) and [#5289](https://github.com/isogeny-labs/crypto/pull/5289).

**Scope.** For a public prime-order test family including P-61, a fixed-arity counting theorem gives a route to expected $O(p^{2/7}\operatorname{polylog}p)$ bit work. The proof below depends on the precise imported counting statement and a geometric energy argument. It uses the short interval in Kaarelson's work. The Dickson-root question remains open. The counting theorem gives no usable constant at 61 bits. We have no timed P-61 solution, matched rho result or new PCC claim. [pcc:unverified]

![The interval argument. Purple marks the imported theorem, green the finite checks and orange the missing measurement.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector copy](pipeline.svg) · [Exact arithmetic](ledger.csv) · [Checksums](SHA256SUMS)

## What is being used

Let $p>3$ be prime and $E:y^2=x^3+Ax+B$ nonsingular with $AB\ne0$. Assume its public order $r$ is an odd prime, the input generator is nonzero and the public target is on the curve. The order is supplied as part of the test parameters. The bound is uniform for this class, with fixed $m=7$. The [public testbed](https://github.com/isogeny-labs/crypto/blob/main/docs/curves/testbed/testbed.json) labels P-61 as `icv1-fp61-tm813574577-a3b71255`. Here $p=2^{61}-1$, $A=-3$, $B=$ `0x54aa66b458b77ec` and $r=2305843010027268529$. The ledger trusts the order and its primality. [pcc:unverified]

The full [Kaarelson v2 preprint](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf) already states the $2/7+o(1)$ exponent and handles extra lifts at zero in §5.4. Our aim is to isolate a smaller imported result, give a separate rank-independent argument, and bound the actual number of calls required by a specified collector. See the [previous source audit](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/prime_cube_threshold_20261207/V2_COUNTING_STATEMENT_AUDIT.md). [pcc:unverified]

### Exact search from counts, including a refusal

Write $h=\lfloor p^{1/7}\rfloor$ and $H=h+1=\lceil p^{1/7}\rceil$. The [Lean specification](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean#L17-L70) counts distinct strings of ordered affine points with $x<H$. Each partial addition must be a chord with distinct abscissae, and the total must equal the supplied affine target. Each letter has the bit length of **$H$** for $x$, big-endian, and one bit for $y>(p-1)/2$. This encoding uniquely specifies a point. The string has $s=7(\operatorname{bits}(H)+1)$ bits, hence 70 on P-61. [pcc:unverified]

Use the [solution theorem](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L132_Final.lean#L132-L149) `ECDLP.L132.countingRate_all`. The challenge file admits the target statement. The [earlier comparator log](https://github.com/isogeny-labs/crypto/blob/d717322e6d7330796d6165703e1539d7b37e27f4/research/prime_cube_threshold_20261207/a0_isolated_replay_20261209/v2_counting_official_compare_0.log) records a separate check of the solution against that type. We inspected the source and receipt. We did not rerun Lean or formally check this reduction. [pcc:unverified]

Draw group elements uniformly, counting infinity as a failed draw with no count call. For each affine target, count at the empty prefix once. A zero count proves a miss. Otherwise append zero when that child has a positive count and one when it has none. The children partition the parent, so $s$ more calls give the least string. Decode from the signed lift table and verify every chord and the sum. The implementation controls below test these semantics. [pcc:unverified]

**Cost model.** For fixed arity the cited machine takes at most $C_k 2^{\ell/k}$ steps at each full encoded length $\ell$ for every fixed positive integer $k$. With $L=\lceil\log_2 p\rceil$, the modulus, four reduced integers, delimiters and prefix require $\ell\le6L+O(1)$ by §2.1. Taking $k=42$ gives $O(p^{1/7})$ machine steps per count, even on an empty prefix with no witnesses. On a random-access bit machine, simulating the stacks, reading counts, copying inputs and descending cost a polynomial in $L$ per step or bit. This gives $O(h\operatorname{polylog}p)$ per draw, below $O(h^{4/3})$ asymptotically. This uses only the counting statement and the stated encoding bound. [pcc:unverified]

## Why the expected draw count is linear in $h$

Draw $u$ uniformly in $\mathbb F_p^*$ and use the isomorphic model with coefficients $u^4 A,u^6 B$. Let $f$ be the number of signed lifts over $1,\ldots,h$ and $z\in\{0,1\}$ the lift indicator at zero. It is invariant since $u^6$ is a square. Odd prime order rules out a single lift. The matrix has $b=f/2+z$ columns, one per lifting abscissa, and uses $n=b+1$ rows. All searches include zero. Only the **coverage proof** discards it. [pcc:unverified]

### Restrict the proof to words with no opposite pair

For $f>8$, count at least
$$J(f)=f(f-2)\prod_{i=2}^{6}(f-2-i)$$
such generic words. Repetitions are allowed. The second leaf avoids both signs of the first. After $i$ leaves, exclude up to two points at the partial sum's abscissa and the opposites of the $i$ earlier leaves. Set $J=0$ through 8. Let $D$ count ordered equal-sum pairs of these words, and $S$ be the full number of successful targets. Then $S D\ge J(f)^2$ by Cauchy–Schwarz. [pcc:unverified]

Negate the right word in each equality. If all fourteen points pair off as opposites, the pairs must cross between words. The right word must permute the left one, giving at most $7! f^7$ ordered pairs. All other equalities contribute at most
$$R=\frac{14\cdot4^7 h^{14}}{p-1}$$
**on average** over $u$. This uses the [degree proof in #8355](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together). On the normalized product of the fourteen square-root covers over $u^{-2}$ each leaf map has degree $2^{13}$. The parallelogram identity and independent sign flips give total sum degree $14\cdot2^{13}$ across components. Distinct nonzero labels have distinct radical characters when $AB\ne0$, so a constant component must pair by label. A geometric zero on a moving component has at most two parameter preimages. This proves the displayed allowance after summing over labels. [pcc:unverified]

### Choose the model without measuring its energy

Put $X=\min(f,h)$ and $W(x)=J(x)^2/(x/2+z+1)$. Accept the parameter with probability $W(X)/W(h)$, repeating independently until accepted. This is a rational coin with $O(\log h)$ expected random bits by integer rejection. Retain the model across all later blocks. Let $c=\lceil\sqrt p\rceil$. The first and second moments satisfy
$$|\mathbb E f-h|\le e=\frac{h(5c+1)}{p-1},\qquad
\mathbb E(f-h)^2\le V=h+\frac{h(h-1)(11c+5)}{p-1}.$$
For the first bound sum the quadratic characters of $t^3+Atu^4+Bu^6$ for each positive label $t$. These degree-six polynomials are squarefree. Apply the Weil bound and remove zero. The second bound follows by expanding the square as in [#8355](../p61_dickson_m7_20261127/PROOF_NOTE.md#from-collisions-to-coverage). [pcc:unverified]

Hence $\mathbb E X\ge h-(\sqrt V+e)/2$. The weight is increasing and convex above 8, being a product of nonnegative increasing convex factors including $2x^2/(x+2z+2)$. Its zero extension is convex. For any $a>8$ below this mean, acceptance is at least $\alpha=W(a)/W(h)$ by Jensen. For P-61 take $a=409$. Asymptotically $a=h/2$ suffices, and $\alpha$ stays bounded away from zero. Use exhaustive finite computation for the finitely many small exceptions. [pcc:unverified]

For a fixed accepted model the expected draws to $n$ hits are $nr/S\le rD/W(f)$. Weighting by acceptance bounds the unconditional mean per block by
$$\frac{r\,\mathbb E[D W(X)/W(f)]}{\mathbb E W(X)}
\le\frac{r(7!h^7+R)}{W(a)}.$$
Set $W(X)/W(f)$ to zero for $f\le8$. It never exceeds one. For $f>h$, $W(f)/f^7$ is increasing, as seen by factoring each $f-j$ as $f(1-j/f)$. Thus $f^7 W(X)/W(f)\le h^7$. The energy bound applies to the weighted numerator. Since $r=\Theta(h^7)$, $R=O(h^7)$ and $W(h/2)=\Theta(h^{13})$, the mean is $O(h)$. [pcc:unverified]

## Completing the matrix and recovery argument

For a generator $P$ and public point $Q=[d]P$ on the accepted model, sample fresh independent uniform coefficients $a_i,c_i$ modulo $r$. Give the search only the point $a_i P+c_i Q$. Keep one signed row per hit, with entries accumulated by abscissa and opposite signs cancelling. Write $M$ for the $n$ by $b$ matrix over $\mathbb F_r$. Even duplicate rows may carry different coefficients. We need only a single verified nonzero vector $\lambda$ with $M^\top\lambda=0$. [pcc:unverified]

### A sparse dependency without a full-rank hypothesis

This is a scalar [Wiedemann](https://doi.org/10.1109/TIT.1986.1057137) argument. Sample a diagonal $D_0$ of $b$ independent uniform nonzero field elements and apply $C=MD_0 M^\top$ implicitly. If $k=\operatorname{rank}M$, choose $k$ independent rows $I$ for the proof. By Cauchy–Binet the corresponding principal minor of $C$ is
$$\sum_{|J|=k} \det(M_{I,J})^2 \prod_{j\in J}(D_0)_{jj}.$$
The monomials are distinct and at least one coefficient is nonzero. Thus except with probability at most $k/(r-1)$, rank is preserved and $\ker C=\ker M^\top$. This includes rank zero. [pcc:unverified]

Draw independent uniform vectors $v,w$ of length $n$. With probability at least $1-1/r$, $v$ lies outside the image of $C$. Its monic vector minimal polynomial $F$ then has zero constant term, since otherwise $F(C)v=0$ puts $v$ in that image. Compute $2n$ terms $w^\top C^i v$ from $i=0$. Use [Berlekamp–Massey](https://doi.org/10.1109/TIT.1969.1054260) for their monic forward recurrence $g$. Preserve the reported degree even when the last backward connection coefficient vanishes. Any fitted recurrence of degree at most $n$ has at least $n$ consecutive zero residuals from index zero. Cayley–Hamilton propagates these zeros forever. [pcc:unverified]

Thus $g$ divides $F$. If it is a proper divisor it divides $F/\pi$ for some irreducible factor $\pi$ of $F$. Each such event requires $w^\top(F/\pi)(C)v=0$ for a nonzero vector by minimality. The union costs at most $n/r$. No factorization is performed. When $g=F$ and $t$ divides $F$, the vector $(g/t)(C)v$ is nonzero and killed by $C$, including when $t^2$ divides $F$. Reject missing factors, zero vectors and failures of the direct $M^\top$ test. Retry with fresh randomness on this matrix. Success per trial is at least
$$1-(n-1)/(r-1)-(n+1)/r>1/2\quad(r\ge4n+1).$$
A row has at most seven nonzeros. Streaming the sequence, finding the recurrence and applying its quotient by Horner's rule take $O(n^2)$ field operations and $O(n)$ field elements. [pcc:unverified]

### Recovery and total cost

Keep coefficients hidden from all witness and dependency choices. Given the transcript of points, rows and matrix randomness, the retained $c_i$ remain independent and uniform, even after the stopping rule. Thus $\lambda^\top c$ vanishes with probability exactly $1/r$. Otherwise $d=-\lambda^\top a/(\lambda^\top c)$ follows by summing the rows. Verify the result on the original curve. A zero denominator starts a fresh block on the same model, multiplying expected block costs by $r/(r-1)$. [pcc:unverified]

Setup tests $O(h)$ lifts in expectation using modular square roots and builds the signed table once accepted. Uniform coefficient generation, point arithmetic, mapping the model, row handling, witness replay, scalar recovery and the final check cost polynomially many bits per field operation. Charging this work, every prefix count including misses and every matrix retry gives expected $O(h^2\operatorname{polylog}p)=O(p^{1/3})$ bit work in the stated model, because $1/3-2/7=1/21>0$. There is no target-independent cache assumed free. This paper argument relies on the imported theorem. The controls do not implement its fast machine. [pcc:unverified]

## What those costs allow at P-61

[The ledger](interval_ledger.cpp) uses exact rational arithmetic. Directly testing $x=0,\ldots,420$ by Euler's criterion and by squaring the candidate square root gives **202** columns at $u=1$, including zero. Two distinct experiments follow. All bounds below concern expectations. [pcc:unverified]

| Cost | Fixed model, first block | Weighted model, all retries |
|---|---:|---:|
| Lift tests | 421 | at most 597 |
| Whole-group draws | above 1,342,112 | 689,028 to 82,175,062 |
| Misses including infinity | above 1,341,909 | above 688,803 |
| Prefix counts | above 1,356,322 | 689,028 to 82,190,812 |

**Fixed lower bound.** After cancellation a signed row has norm $j=1,3,5,7$. The total number of potential vectors is at most
$$\sum_j\sum_{i=1}^j2^i\binom{202}i\binom{j-1}{i-1}=348768274955584.$$
Each vector maps to a single target, so divide $203r$ by this number for the lower bound on draws. Earlier dependency stopping could change that bound. [pcc:unverified]

**Weighted lower bound.** Cauchy–Schwarz gives $\mathbb E[b\mid\mathrm{accepted}]\le h/2+z+\sqrt{V/\alpha}/2\le224$. Each block requires at least $r(b+1)/\binom{2b+6}7$ expected draws by the signed multiset count. Cancelling the factor $2b+2$ leaves a positive multiple of six reciprocal affine factors, decreasing and convex. Jensen therefore gives a lower bound at 224. Charge the block multiplier above. Subtract the upper bound on expected rows to lower-bound misses. For either experiment the expected prefix count is $(1-1/r)\mathbb E[\mathrm{draws}]+70\mathbb E[\mathrm{rows}]$, since reaching a draw is decided before sampling it. The displayed weighted lower bound discards the positive row term. [pcc:unverified]

**Comparison of proofs.** Using unrestricted generic words, $J_0=f(f-2)^6$ for $f>2$, the analogous weight and $13!!(2h)^7$ for matchings gives a draw ceiling of 5,566,897,847. Expanding $f^7$ around $h$ gives $\mathbb E f^7\le h^7+7h^6e+120h^5 V$ since $|f-h|\le h$. This lowers that ceiling to 128,027,321. Clipping the weighted matching term gives 115,763,764. Restricting the proof words and changing the acceptance weight gives the table above. These are changes in bounds. No speed ratio follows. [pcc:unverified]

## Deterministic checks and remaining evidence

- [Interval control](interval_control.cpp) · [CSV](interval.csv). Enumeration and prefix dynamic programming agreed on 1,023 affine targets across three fixtures, 715 misses and 308 replayed witnesses. Both child counts were checked at every visited bit, giving 13,855 prefix-target checks including roots. The methods share chord arithmetic, labels and the point catalogue. On $y^2=x^3+x+1$ over $\mathbb F_{503}$, **218 of 278** reachable targets required zero. This is why dropping a zero label after search would be unsound. [pcc:unverified]
- [Matrix control](kernel_control.cpp) · [CSV](kernel.csv). All 729 matrices of size $3\times2$ over $\mathbb F_3$, four nonzero diagonals and all 729 vector pairs per diagonal gave 2,125,764 trials. Each matrix had at least 848 successful trials out of 2,916. Enumeration checked minimal recurrences and orthogonality. Projection losses overlap the outcome columns. The large-field probability guarantee does not apply at three. [pcc:unverified]

Run `./replay.sh` with Bash, GNU utilities, C++20 and GMP development headers to compare optimized and undefined-behavior-sanitized outputs with the CSVs. Check the archived files with `sha256sum -c SHA256SUMS`. The [print script](render.sh) uses Graphviz, Ghostscript, ImageMagick, Pandoc and pdfLaTeX with txfonts. Generated metadata can change on a rebuild. [pcc:unverified]

The missing finite evidence is an executable counting engine with a measured cost on empty and successful P-61 queries, followed by one verified public target and a matched cold rho comparison with setup and online phases separated. The fixed Dickson selector still has no corresponding theorem here. No benchmark series changes. [pcc:unverified]
