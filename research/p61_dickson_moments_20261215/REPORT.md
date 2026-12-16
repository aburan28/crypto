# How much must a seven-sum counter return?

15 December 2026 · [PR #8381](https://github.com/isogeny-labs/crypto/pull/8381) · [Ledger](ledger.csv) · [Toy groups](toy.csv) · [Rational checks](rational.csv) · [Replay](replay.sh) · [Manifest](SHA256SUMS)

**Proposed reduction.** On the public P-61 Dickson alphabet, one 40-bit count decides emptiness. When there is a hit, a sequence of 63-bit weighted sums can recover **every distinct signed row**, without prescribing prefixes or knowing the number of rows. Under the slow growth schedule the mean is at most **1.145496 answers and 49.167 returned bits per uniform nonidentity draw**, including misses. [pcc:unverified]

![The curves give sufficient answer counts. At 42 codes the slow schedule uses at most 87 answers and doubling uses at most 129. Both reuse earlier moments.](schedule.png)

[Chart source](schedule.svg) · These are exact bounds on the information requested from an evaluator. Creating the weights and evaluating the sums also take work. The construction leaves the cost of the evaluator open. [pcc:unverified]

### The remaining question

For a finite signed alphabet $A$ in an additive group, assign one weight $w_a$ to each letter. All seven slots use the same table. Given an input $t$, return the single coefficient
$$B_t(w)=\sum_{a_1+\cdots+a_7=t}\prod_{j=1}^7 w_{a_j}.$$
The sum includes repetitions, cancellations and illegal orderings. The reduction needs an unweighted count and this same operation with small field weights. Page 7 states what cost would suffice in a growing family. There is no measured P-61 time. [pcc:unverified]

## Counting mixed words without listing them

Use the [P-61 test fixture](../p61_dickson_m7_20261127/REPORT.md) of #5289 with $p=2^{61}-1$ and prime group order $r=2305843010027268529$. Its 486 lifting axes supply $q=972$ signed letters. Write $a_i$ for a chosen orientation of axis $i$. The [radius-three census](../p61_dickson_multiplicity_20261215/REPORT.md) gives injectivity on signed integer vectors of norm at most three. The norm is the sum of absolute coordinates. Here and below $t$ is nonzero. [pcc:unverified]

After cancelling opposites, a word has net vector $v$ of norm 1, 3, 5 or 7. Call a word mixed if it contains at least two different signed letters, otherwise pure. Exactly the pure words have net $\pm7e_i$. The whole-word [support criterion](../p61_chord_support_20261215/REPORT.md) equates mixed support with legal chord support. For this fixed alphabet the stronger [multiplicity result](../p61_dickson_multiplicity_20261215/REPORT.md#how-much-can-the-last-step-change) gives a legal order with the same net, using cancelling pairs if needed. [pcc:unverified]

### An integer certificate of completeness

Let $R_j(t)$ count all ordered $j$-letter words. Triples giving a unit have multiplicity $d=3(q-1)$, from one cancelling pair. All other sums have multiplicity at most six by the census. With two or four starting letters fixed, the number of prefixes leaving a unit as residual equals $R_3(t)$ or $R_5(t)$ respectively. Therefore
$$R_5(t)\le 6q^2+(d-6)d=14136795,$$
$$R_7(t)\le 6q^4+(d-6)14136795=5396796503001.$$
Remove any pure words and divide by seven, calling the result $C$. Each mixed orbit under cyclic rotation has length seven. Thus $C$ is an integer in $[0,770970929000]$. It suffices to request $R_7(t)$ modulo $2^{40}$, subtract the pure count and multiply by seven's inverse there. A scan of the $q$ pure images suffices, or index them once. [pcc:unverified]

A miss gives $C=0$. Otherwise let $c_v$ be the raw ordered multiplicity of a mixed net divided by seven, independently of the input. The [ledger](ledger.rs) recomputes all such multiplicities by interleaving the choices on each axis. They are positive integers. A set of distinct verified mixed nets for $t$ is complete exactly when its integer mass $\sum_v c_v$ reaches $C$. [pcc:unverified]

## Coding a net into one field element

Work in $K=\mathbb F_{491}[\theta]$ with $\theta^7=2$. The prime 491 is one modulo seven, and $2^{70}=138\bmod491$ is not one. Indeed Frobenius sends $\theta$ to $138\theta$, where 138 has order seven. The orbit has length seven, proving irreducibility. Base-491 packing fits one field element into 63 bits since $491^7=6879714958723010531$. The checkers use unpacked coordinates. [pcc:unverified]

Assign index $i=1,\ldots,486$ to the positive letter on each axis and use
$$\lambda(v)=\prod_i(\theta-i)^{v_i},\qquad
h(v)=\left(7+\sum_i v_i\right)/2.$$
The integer $h$ counts positive letters before cancellation. The code $\lambda$ is nonzero. Within each fixed $h$ the code determines the net. [pcc:unverified]

### Why there are at most eight possibilities

A word gives monic polynomials $A,B$ with degrees $h,7-h$, one factor $X-i$ for each positive or negative letter respectively. The code is $A(\theta)/B(\theta)$. For two solutions at the same $h$, the cross difference $AB'-A'B$ has degree at most six by monicity. It vanishes at $\theta$, so is zero. Thus the reduced ratio is unique. [pcc:unverified]

Given a code, try all eight values of $h$. Solve $A(\theta)=\lambda B(\theta)$ for the seven lower coefficients using seven scalar linear equations. Any solution works. The denominator cannot vanish at $\theta$, since then so would the numerator, impossible for their degrees. Remove the monic gcd. Require a complete factorization on the allowed indices, admissible norm, a mixed word and the correct group sum. Missing pairs can always be padded as opposite letters. [pcc:unverified]

Two different $h$ can really give the same code. The seven seventh roots of unity modulo 491 all occur as indices. Taking each once, all positive or all negative, gives code one because $\theta^7-1=1$. This is a code tie. It need not occur within one input. The [toy check](toy.rs) forces both decodings. [pcc:unverified]

## Preventing cancellation between rows

For moment $j\ge0$ request $B_t(w)$ with the two weights on axis $i$ set to
$$w_{a_i}=\theta(\theta-i)^j,\qquad w_{-a_i}=(\theta-i)^{-j}.$$
Subtract the actual pure contributions $w_a^7$ where $7a=t$, and divide by seven in $K$. All orderings with a given net have the same product, even when different opposite pairs cancelled. The returned moment becomes
$$s_j=\sum_v c_v\theta^{h(v)}\lambda(v)^j
=\sum_{\lambda} b_\lambda\lambda^j.$$
The positive-letter factor $\theta$ stays outside the power $j$. Accordingly $s_0$ is a separate weighted answer. It cannot in general be read off from the unweighted count. [pcc:unverified]

### No occupied code disappears

In a fixed code there is at most one net per $h$. The [integer checker](ledger.rs) verifies $c_v\ne0\bmod491$ for all 25 mixed shapes using the [raw census](../p61_dickson_multiplicity_20261215/shapes.csv) and an independent recurrence. A term with $1\le h\le6$ has its own coordinate and survives. The only possible tie of coordinates is between $h=0$ and $h=7$. Both are norm seven. The possible mixed weights at these endpoints reduce to
$$D=\{1,3,5,6,15,20,30,60,90,120,180,229,360\}.$$
All 169 pairs have $a+2b\ne0$ modulo 491. Thus $b_\lambda$ never vanishes for a code actually present. [pcc:unverified]

### If only scalar weights are available

Replace each field weight by its polynomial representative of degree at most six. Before reduction a product of seven has degree at most 42, as does the desired sum. Evaluate the weights at 43 distinct base-field scalars, request the scalar sums, interpolate and reduce at $\theta$. This recovers the extension answer. Each of those 43 outputs needs nine bits. This still requires a separate unweighted count modulo $2^{40}$. Input tables and their construction remain separate. [pcc:unverified]

## Recovering an unknown number of codes

Let $t_0$ be the number of occupied codes and $k$ the number of mixed nets for this input, so $t_0\le k$. The series of moments is a reduced rational function
$$S(X)=\sum_\lambda\frac{b_\lambda}{1-\lambda X}=P(X)/Q(X),
\qquad Q(X)=\prod_\lambda(1-\lambda X).$$
Each pole survives by the preceding argument. Thus $\deg P<t_0=\deg Q$ on a hit. This is the algebra behind [Prony interpolation](https://arxiv.org/pdf/1506.00450#page=2). Only field identities are needed here. [pcc:unverified]

### Try a budget $m$ without assuming it is correct

Keep the first $2m$ moments as $S_m$, including $s_0$. Run extended polynomial Euclid on $X^{2m},S_m$ through the first remainder $R=U X^{2m}+V S_m$ of degree below $m$, allowing zero. Then $\deg V\le m$. The first candidate remainder is $S_m$ itself, with Bézout multiplier $V=1$. By the quotient recurrence, subsequent multiplier degrees equal $2m$ minus the previous remainder degree. Skip an all-zero prefix. [pcc:unverified]

If $m\ge t_0$, then $QR-PV$ vanishes modulo $X^{2m}$ and has degree below $2m$, so vanishes identically. Cancel common factors and normalize the denominator at zero. This gives exactly $P/Q$. In particular the all-zero prefix cannot occur here. Factor the denominator, invert its roots, and try every compatible net as on page 3. [pcc:unverified]

On any earlier guess, discard an invalid fraction or a denominator that does not split into distinct nonzero roots. Never accept merely because an equation fits the prefix. Even cancelling a common power of $X$ can lose precision. Accept only verified distinct candidates reaching the **integer** mass $C$. Each test is safe, and the first budget covering $t_0$ suffices. [pcc:unverified]

The small cyclic controls instead test every $m$ by the Hankel system for a monic degree-$m$ annihilating polynomial. At $m=t_0$ the matrix $(s_{i+j})_{0\le i,j<m}$ is a Vandermonde matrix times $\mathrm{diag}(b_\lambda)$ times its transpose, so is invertible. The polynomial is then $\prod_\lambda(X-\lambda)$. Singular earlier systems are skipped. [pcc:unverified]

## Answer volume and the cost of a block

Start with $m=1$ on a hit. Unit steps add one. Slow growth adds $1+\lfloor(m-1)/32\rfloor$. Doubling replaces $m$ with $2m$. Reuse earlier moments. Under slow growth the first budget covering $t_0$ is at most $k+(k-1)/32$, by looking at the preceding budget, which is below $k$. Thus the number of weighted answers is at most $ak$ for $a=2,33/16,4$ respectively. Misses use none. [pcc:unverified]

Let $D=r-1$ and $V=162661510119210228$, an upper bound on the [sum of net counts](../p61_dickson_multiplicity_20261215/bounds.csv) over this domain. Each net has just one image. A uniform nonidentity input therefore costs at most $1+aV/D$ answers on average. The corresponding bit bound is $40+63aV/D$. The scalar variant uses $1+43aV/D$ and $40+387aV/D$. [pcc:unverified]

| Schedule | Answers | Bits | Scalar answers | Scalar bits |
|:---|---:|---:|---:|---:|
| Unit steps | 1.141087 | 48.889 | 7.066714 | 94.601 |
| Slow growth | 1.145496 | 49.167 | 7.256299 | 96.307 |
| Doubling | 1.282173 | 57.777 | 13.133428 | 149.201 |

Rounded up from the [exact ledger](ledger.csv). These averages are unconditional for the fixed alphabet given the census. They exclude requests, local arithmetic and storage. Unit steps can spend far more time trying candidate sizes than the other schedules. [pcc:unverified]

### Why the hit probability still matters

For $H$ supported inputs and independent sampling with replacement until 487 hits, one credit per draw, the expected number of answers is at most $487(D+aV)/H$. Each reached draw is fresh, and the expected draw count is $487D/H$. With slow growth the [earlier support floor](../p61_dickson_multiplicity_20261215/REPORT.md) gives a ceiling of **3,295,806,411,063** answers. The [statistical size hypothesis](../p61_dickson_signs_20261215/REPORT.md) gives $H\ge3\,000\,000\,000\,001$ since $0\in X$, hence a conditional ceiling of **428,776,289**. Neither is a prediction. [pcc:unverified]

## What would suffice on a growing family?

Let $p$ grow and $h=\Theta(p^{1/7})$. Take the odd prime-order family with supplied $r=\Theta(p)$, a symmetric nonzero alphabet of $4\le q=O(h)$ distinct letters and the [weighted coverage hypotheses](../p61_dickson_m7_20261127/PROOF_NOTE.md#an-observable-acceptance-rule-for-one-target) giving $O(h)$ expected reached draws. Use fresh uniform draws after choosing the model. This step depends on the proposed coverage proof. It does not assume a radius-three census on the family. [pcc:unverified]

### A sufficient scalar interface

Use the prime $r$ as coefficient characteristic and any degree-seven element over that field. Eventually $r>q^6$. The last letter is forced by six others, so $R_7(t)\le q^6<r$. The total raw mass needs no division by seven, and every occupied code's grouped positive mass survives. Omit the marker, use the same monic argument, and take the mixed count as $s_0$. The 43 projections now request only ordinary weighted sums modulo $r$. [pcc:unverified]

Since $q^7=O(r)$ uniformly, the mean number of nets on each reached draw is $O(1)$, even conditional on its model. Skip the identity. Summing conditional bounds gives $O(h)$ expected aggregate calls, using doubling. A recovered mixed net gives a mixed word by padding. Apply the [whole-word construction](../p61_chord_support_20261215/REPORT.md) to obtain and verify a legal word, allowing replacement. Use its actual row, which need not be the initially decoded net. [pcc:unverified]

### Charges outside the evaluator

- Build weights by advancing powers in $O(q)$ operations per answer. Allow $O(q)$ work to check every decoded candidate, including factoring the two small polynomials by scanning labels, verifying the group sum and computing its integer mass by shuffling. There are at most eight candidates per root. Geometric schedules have total tried degree $O(k)$ per hit. [pcc:unverified]
- With fast polynomial arithmetic, page 8 gives expected decoding overhead $\widetilde O(k+1)$ before label scans, where the tilde hides logarithmic factors in $p$. Thus setup for labels and all local decoding fit $\widetilde O(h^2)$ in expectation under the stated setup assumptions. [pcc:unverified]
- Retain the [sparse dependency, verification and retry charges](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost). Choose witnesses and dependencies independently of the hidden coefficients given the drawn points. Verify each dependency. A fresh block is needed with probability $1/r$ for a zero denominator. Include the evaluator's entire setup and every attempted draw. If setup fits $O(h^{7/3})$ and each scalar call costs $O(h^{4/3})$ in the same units, the conditional total is $O(p^{1/3})$. The needed scalar running time remains open. [pcc:unverified]

## Cost of the polynomial steps

Work in the bit model with indexed storage. A random monic polynomial of prime degree seven over $\mathbb F_r$ is irreducible with probability $(r^7-r)/(7r^7)$ by counting degree-seven elements. Test divisibility into $X^{r^7}-X$ and exclude linear factors by gcd with $X^r-X$. This takes polynomial time in $\log r$ by repeated squaring. The fixed field uses the explicit polynomial on page 3 instead. [pcc:unverified]

For length $m$ polynomials over this extension, represent coefficients by seven base-field digits. Integer packing with radix exceeding $7m(r-1)^2$ and positions $13i+j$ for outer index $i$ and inner index $j$ makes convolution carry-free. Reduction in both coordinates is local. Fast integer multiplication therefore gives $\widetilde O(m)$ bit work. Fast division follows by reversing polynomials and doubling inverse precision via $u\mapsto u(2-fu)$. Use the standard [half-gcd algorithm, including irregular degree drops](https://www.texmacs.org/joris/gcd/gcd.pdf) to obtain the indicated Euclidean transformation in quasilinear time. This fast arithmetic is a theoretical dependency. [pcc:unverified]

### Splitting an attempted denominator

Test that the denominator divides $X^{|K|}-X$ and has nonzero constant term. This also certifies distinct roots. At a surviving factor of degree $d>1$, draw a uniform polynomial of degree below $d$. Its values on the roots are independent uniform by interpolation. Split by gcd with its $(|K|-1)/2$ power minus one. Distinct roots separate with probability $(1-|K|^{-2})/2$ in one round. Fresh independent choices and a union bound over pairs give $O(\log(m+1))$ expected rounds. Total degrees per round are at most $m$. This proves the expected cost with modular powering and fast gcd. Verify all factors. Randomness affects work only. [pcc:unverified]

Alternatively in the fixed extension, project each root onto coordinate $j$ by $\mathrm{Tr}(\theta^{-j}X)/7$. Conjugation multiplies $\theta$ by every seventh root of unity, so all other coordinates vanish in this trace. For each of seven coordinates, split by gcd against the 491 possible projected values. This gives a deterministic method with a large constant. The cyclic controls on page 9 use a much smaller finite universe. [pcc:unverified]

## Reproducing the controls

Use **sha256sum -c SHA256SUMS** and **./replay.sh** here with the sibling multiplicity study, recent 64-bit Rust, Bash and GNU utilities. The [script](replay.sh) checks two prior file hashes, compiles in two modes with overflow checking and compares all CSVs. Each executable has 180 seconds and 2 GiB of address space. No S3 access or external point input. The [PDF builder](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Finite controls and failure cases

- The [ledger](ledger.rs) computes raw multiplicities independently by assigning $d+2u$ letters to an axis of magnitude $d$, choosing its $u$ cancellations and interleaving with preceding axes. It includes empty axes. Integer checks compare all 26 shapes, including the pure exception, and the total word count. [pcc:unverified]
- The [cyclic controls](toy.csv) compare direct enumeration of 7,164,032 ordered words with cyclic convolution. All 63,114 moment comparisons and 5,334 monic decodings matched. With 43 projections the first three moments matched at all 40,368 endpoints counted with repetitions. Dropping the last projection produced 708 discrepancies. This tests the interpolation rule, without claiming a lower bound on different methods. [pcc:unverified]
- The [integrated check](toy.rs) tried successively larger Hankel systems, testing roots over the tiny alphabet's entire code universe. Candidate lists used the [eight monic systems](field.rs) and a separate multinomial mass calculation. At all 2,874 nonempty nonidentity endpoints it recovered the exact set of mixed nets. It rejected 2,404 early fits. Some toy alphabets have short relations. The comparison there checks mixed nets and legal support. It does not establish legality for each net with its own letters. [pcc:unverified]
- The [rational approximation check](rational.rs) separately uses scalar coefficients modulo 1009. All [3,128 cases](rational.csv) reconstructed the correct reduced fraction at the first covering power of two. In 437 earlier trials gcd cancellation lost prefix precision. This is why an early fit needs independent verification. [pcc:unverified]

### Review status

The argument needs external mathematical review. There is no Lean build of the field coding, reconstruction or family reduction. The research-KB executable was unavailable. Earlier [integer-weighted recovery](../p61_weighted_recovery_20261215/REPORT.md) used a different evaluator, as did the [prefix reduction](../p61_dickson_prefix_20261215/REPORT.md). Their call counts are not comparable timings. No P-61 aggregate was evaluated, no full solve or matched cold timing is reported and no performance record is changed. [pcc:unverified]
