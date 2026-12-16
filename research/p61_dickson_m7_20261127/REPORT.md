# P-61 Dickson seven-sum audit and end-to-end cost gate

15 December 2026 · [PR #8355](https://github.com/isogeny-labs/crypto/pull/8355) follows [#5289](https://github.com/isogeny-labs/crypto/pull/5289) · canonical curve `icv1-fp61-tm813574577-a3b71255` (label P-61, also called M61-1 here)

**Standing.** The original selector and pair census have a deterministic native replay and await independent certification. The arbitrary-selector coverage lemma below is a **proposed, unrefereed proof sketch**. The cube-root attack is conditional on an exact seven-sum oracle whose cost includes failed queries. There is no complete P-61 target solve or measured end-to-end speed in this audit. No `PCC-*` result is claimed. [pcc:unverified]

![Finite P-61 component (green), proposed random-model bound (yellow), and missing complete seven-sum query (orange).](pipeline.png)

The visual's editable [diagram source](pipeline.dot) and [SVG](pipeline.svg) are beside this report. [pcc:unverified]

## Question and scope

Can the norm-one-torus roots of $D_{1024}(x)$ support an index-calculus solution of ECDLP in $O(p^{1/3})$ operations on curves like P-61? This audit records a concrete factor-base census and a precise **conditional** cost reduction. It does not identify a competitive complete decomposition algorithm or infer a finite speedup from an asymptotic exponent. [pcc:unverified]

The public curve is

$$p=2^{61}-1=2305843009213693951,\qquad
E/\mathbb F_p:y^2=x^3-3x+\mathtt{0x54aa66b458b77ec},$$

with prime order $r=2305843010027268529$ and cofactor one. These parameters come from the repository's [canonical testbed record](https://github.com/isogeny-labs/crypto/blob/main/docs/curves/testbed/testbed.json). The public point checked in the finite audit is $G=(\mathtt{0x112c917afe3d4fd3},\mathtt{0x0ef721929b08bfaa})$, for which $[r]G=O$; Hasse plus primality of $r$ identifies the full group order. This is a published synthetic test curve, not a production target. [pcc:unverified]

## Sources and prior work checked

| Source | Consequence for this audit |
| --- | --- |
| [Kaarelson v2, Theorems 1–3, §§3–4, 10–11](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf) | Claims $p^{2/m+o(1)}$ end-to-end for a short-interval $x$ base and an exact $p^{o(1)}$ decomposition count. Its oracle theorem and Lean network count only the interval predicate. Section 11 leaves analogous root-of-unity network compression open. The interval-to-arbitrary-selector coverage adaptation below is proposed separately. |
| [P-61 testbed record](https://github.com/isogeny-labs/crypto/blob/main/docs/curves/testbed/testbed.json) | Fixes $p$, coefficients, prime order, cofactor, and curve identity. |
| [Kaarelson coverage reproduction](https://github.com/isogeny-labs/crypto/blob/main/research/kaarelson_coverage_20261118/RESULT.md) | Reproduces the paper's engine-free coverage mechanism at small primes for interval bases; it does not validate this P-61 selector adaptation. |
| [Equal-size torus comparison](https://github.com/isogeny-labs/crypto/blob/main/research/norm_one_torus_base_compare_20261126/REPORT.md) | In a Prime31 streamed $2+3$ collector, the torus and ordinary bases incurred equal full-scan work. Structure alone did not accelerate the query. |
| [Exact $m=7$ torus PR #5254](https://github.com/isogeny-labs/crypto/pull/5254) and [cold Dickson/Semaev PR #5259](https://github.com/isogeny-labs/crypto/pull/5259) | Adjacent native relation work on Prime31; neither establishes a P-61 seven-sum speed. |
| [Target-specialized norm-gcd PR #5275](https://github.com/isogeny-labs/crypto/pull/5275) and [four-leaf follow-on PR #5287](https://github.com/isogeny-labs/crypto/pull/5287) | An exact **subquadratic pair-query primitive exists** through depth six, but #5275 reports it 245–298 times slower than a batched direct scan at depth six and stops before $m=7$. This supersedes any blanket claim that no subquadratic pair query exists. |
| [Xylouris, Theorem 1.1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/150/1/83078/on-the-least-prime-in-an-arithmetic-progression-and-estimates-for-the-zeros-of-dirichlet-l-functions) | Linnik exponent $5.18<7$ supplies the proposed growing-field torus-selector family below. |

The shared research-KB MCP was absent in this runtime. The repository wrapper was present but its `research-kb` executable was unavailable. This review used those primary sources and repository records. It is not a claim that all prior art has been exhausted.

The cited repository outcomes retain their source's unverified standing; the present PR introduces no PCC claim. [pcc:unverified]

**Known asymptotic route, distinct from this structured selector.** Kaarelson v2 Theorem 1 claims expected $p^{2/7+o(1)}$ bit operations on every eligible prime-field curve when $m=7$, using the short-interval base. In particular, choosing the theorem's exponent slack $1/21$ gives an asymptotic $O(p^{1/3})$ bound if its paper-level ECDLP argument stands. P-61 satisfies its stated size hypothesis: $\lfloor p^{1/7}\rfloor=420\ge300$. The theorem's constants are not explicit, and §10 places its proved engine crossover far beyond a 61-bit field. It therefore supplies no measured or bounded finite P-61 attack time. This audit asks separately whether the **Dickson-root** base has a fast complete query and a useful cold one-target cost. [pcc:unverified]

## Exact fixed-model finite results

Let $T=\{x\in\mathbb F_p:D_{1024}(x)=0\}$. Its 1,024 elements are distinct and nonzero. Let $A$ be the signed rational curve points with $x\in T$. The deterministic census finds 486 lifting $x$-coordinates, hence $|A|=972$ signed points. The complete unoriented pair-chart set has $486^2=236196$ members, all nonzero with distinct $x$-coordinates. Its $x$-image is disjoint from $T$, so no three signed leaves sum to zero. For every $j=0,\ldots,10$, the Dickson fold $D_{2^j}$ is injective on all 236,196 pair abscissae. Thus none of the selector's ten direct folds compresses this fixed pair spectrum; an implicit joint elimination could still differ. [pcc:unverified]

The exact pair census implies $|2A|=2(236196)+1=472393$. Cauchy–Davenport in the prime-order group then gives $|7A|\ge 1418148$, or a uniform-target hit fraction of at least $6.1502366\times10^{-13}$. This counts **unrestricted** seven-sums. It does not certify a generic chord-only decomposition or give a practical yield estimate. [pcc:unverified]

There are at most $\binom{972+7-1}{7}=\binom{978}{7}$ signed seven-leaf multisets. For a uniformly random nonidentity target, the expected number of represented multisets is below $0.072071846$. This upper bound is independent of a decomposition implementation; it does not measure the true success probability. [pcc:unverified]

The native Rust replay source and exact output are [p61_audit.rs](p61_audit.rs) and [pair_spectrum.json](pair_spectrum.json), including all eleven fold-image sizes. The sorted 64-bit big-endian pair-$x$ list has this SHA-256 digest:

```text
319d587d42bc0846929749fa065005baea993fbc49f8fc16a9585c4075efac2f
```

A second implementation can check the entire set rather than only the counts. These are correctness counts, not a timing experiment. [pcc:unverified]

### Bounded four-sum scalar-norm control

A separate native control tests a proposed shortcut through the four-leaf summation polynomial $S_5$ on the **nested** $D_n$ fibres of this same P-61 curve. Let $N=\binom{n+1}{2}$ be the number of unordered pairs of all $n$ selector roots, including nonlifting roots. The tested row-wise scalar norm multiplies $S_5$ over both pair schemes. A nonzero product certifies an algebraic miss; a zero product still needs rational lifts, signs, and direct group replay. The producer snapshots a frozen $n^2$ target-dependent $S_5$-call budget, then continues the full product only as a correctness diagnostic. [pcc:unverified]

| $n$ | Lifted $x$ | $N$ | $n^2$ call budget | Full diagnostic calls $N^2$ | Control result |
| ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 0 | 10 | 16 | no query | No rational planted target |
| 8 | 2 | 36 | 64 | 1,296 | Budget reached in second pair row |
| 16 | 10 | 136 | 256 | 18,496 | Budget reached in second pair row |
| 32 | 23 | 528 | 1,024 | 278,784 | Budget reached in second pair row |

At each eligible size, the deterministic planted target has one algebraic zero and one replayed signed rational four-sum; $G$ and $[17]G$ have neither. The full $n=32$ **dual-determinant diagnostic** counted 445,953,552 field multiplications on a miss, including both Gaussian and Bareiss evaluations of each $S_5$. A naive rational pair-table comparator counted 130,272 setup and 130,134 online multiplications for the same miss, including the multiplication work inside per-entry inversions. These are charged operation counts for the named implementations, not a matched wall-time speed ratio or a bound on a compressed resultant. The two reported norm accumulators exclude determinant scratch and the target-independent pair catalogue. [pcc:unverified]

The deterministic [native source](p61_four_sum_norm_preflight.rs) and [raw JSONL](four_sum_norm_preflight.jsonl) record the cutoff, diagnostic, algebraic zeros, signed witnesses, and direct pair-index control. Strict Rust builds and a second run match all output fields. The control checks rational four-sums, **not** generic chord-only decompositions, and reuses the producer's field arithmetic rather than providing an independent PCC replay. It rejects this row-wise scalar product only; a nested scalar resultant or gcd that skips the pair-pair product remains an open component, and no seven-sum oracle follows. [pcc:unverified]

## How many targets admit a chord decomposition?

The [December proof](PROOF_NOTE.md) counts collisions by tracking **all signs together**. It also gives a result for the original P-61 coordinates. Of the unrestricted seven-sums above, at least **1,418,146 distinct nonzero targets** admit a sequence of legal chord additions. An ordering argument handles a nonconstant representation, with replacements if needed. A polynomial interpolation bound on $A\times B_6$, for $B_6\subset 6A$, guarantees enough such representations. This uses the November pair census and the prime group order. [pcc:unverified]

For a stronger average bound, vary one public parameter. **Scaling** holds $T$ fixed on $E_u$ and pulls it back to $u^{-2}T$ on $E$. **Translation** uses $T+v$ directly on $E$, so a query must support $D_{1024}(x-v)=0$. These are separate experiments. Let $f$ be the number of signed leaves, and $E_m$ the number of ordered pairs of $m$-tuples with equal sums. [pcc:unverified]

For fixed labels, the normalized product of $2m$ square-root covers carries a sum map to $E$. The degree parallelogram identity and sign flips give total degree $m4^m$. Components on which the sum is constant consist of opposite pairs, by projection onto distinct quadratic characters. The resulting proposed average bound, including repetitions and branch fibres, is [pcc:unverified]

$$\mathbb E E_m\le \mu=(2m-1)!!(2h)^m+d\,m4^m h^{2m}/N.$$

Here $h=|T|$, $(d,N)=(2,p-1)$ for scaling and $(1,p)$ for translation. Generic means each step after the first starts from an affine point and adds a leaf of different abscissa, as in Kaarelson v2 Definition 3.1. At most two leaves are forbidden at each step. With $L(f)=f\max(f-2,0)^{m-1}$, Cauchy–Schwarz gives at least $L(f)^2/E_m$ generic targets whenever $f>2$. [pcc:unverified]

### P-61 with 1,024 labels and seven leaves

A good parameter has $f\ge960$ and $E_7\le4\mu$. The first two rows concern uniform parameters. The last two rows describe a separate randomized collector. All are proposed bounds from [exact arithmetic](coverage_degree.json). [pcc:unverified]

| Quantity | Scaling | Translation |
| :--- | ---: | ---: |
| Fraction good, at least | 0.514920 | 0.514921 |
| Generic targets per good parameter, at least | 865,524,689,994 | 1,534,105,047,173 |
| Expected lift tests, at most | 1,274 | 1,274 |
| Expected queries including misses and retries, at most | 171,881,188 | 96,973,420 |

**Choosing a model without measuring its energy.** Put $W(f)=L(f)^2/(f/2+1)$. Test all lifts and keep the parameter with probability $W(\min(f,h))/W(h)$. This rule depends only on $f$. On the accepted model, collect one witness for each successful uniform whole-group query until there are $f/2+1$ rows. A fresh block is needed if the dependency has zero recovery denominator. The proof bounds both the acceptance probability and the weighted mean of the reciprocal hit rate. It accounts for the dependence between model size and energy. [pcc:unverified]

The earlier [November calculation](coverage_bound.json) gave 5,029 targets on at least 74.6% of scalings, with a different definition of a good scaling. The stronger support guarantees above apply to a smaller guaranteed fraction. Neither a support bound nor a ceiling on expected calls measures the time to find a witness or decide a miss. A shifted selector requires its own query implementation. [pcc:unverified]

**Finite checks.** The [native control](coverage_control.cpp) tests $m=2,3,7$ over four small fields with four labels. All 18 [cases](coverage_control.csv) agreed between sign enumeration and the sum histogram. At $m=7$, the largest nonpaired zero counts per label tuple were 10,300 over scalings and 9,390 over translations, against degree budgets 229,376 and 114,688. The checks include repeated labels and single lifts. Both enumerations share the curve arithmetic. These toy cases test individual inequalities and do not establish the general proof. [pcc:unverified]

A separate [ordering control](ordering_control.csv) covered every symmetric eight-point base of nonzero elements in the cyclic group of order 61 and three sparse examples at orders 257 and 1009. All 122 represented nonzero base-target pairs that lacked a chord word had only seven-copy representations. This tests the exception in the fixed-model proof. [pcc:unverified]

### Exact-count network transfer gate

Kaarelson v2 Proposition 3.7 proves that its Boolean network value equals the number of generic decompositions for every **interval** $x$/sign prefix, including zero-count targets. Its engine analysis needs total shared information $U=O(mL)$ and clustered setting budget $gP=O(mL)$, where $L=\lceil\log_2p\rceil$; Proposition 3.7 supplies those bounds for its $6m-4$ group-law identities. Neither its count theorem nor its bounds include the predicate $D_q(x)=0$. [pcc:unverified]

The direct transfer has a quantifiable obstruction. For $q=2^k$, checking $D_q(x)=0$ by $t_0=x$, $t_{i+1}=t_i^2-2\pmod p$ adds $mk$ modular-square identities for $m$ unknown leaves. Appending the *same* multiplication gadget used in the paper's §3.1 to each identity gives, from its equations (1)–(2) and Lemma 3.2(S3), at least $16mk(L+2)$ extra unclustered shared bits and $8mk(L+2)$ extra held bits. The paper's product-setting clustering preserves those held bits, so this literal construction has $gP=\Omega(mkL)=\Omega(mL^2)$ when $q\asymp p^{1/7}$. At P-61, $m=7,k=10,L=61$: the 70 additional gadgets bring the 38 group-law identities to 108, and their gadget terms alone are 151,900 shared and 77,280 held bits. These are **network-size counts, not runtime measurements or a lower bound on every Dickson encoding**. Root testing on a supplied coordinate remains cheap; the missing step is an exact low-width count over all unknown coordinates and all misses. [pcc:unverified]

Section 11 of the same paper leaves an $O(L)$ shared-bit network for $x^k=1$ open. The Dickson trace recurrence is related but distinct, so that observation is a warning about the direct construction, not an impossibility result. At $L=61$, Proposition 3.7's condition $g^4\le L$ permits only $g\le2$, while the cited engine's first recursive case requires $g=3K^8\ge768$ for $K\ge2$; its asymptotic bound thus cannot be read as a finite P-61 oracle timing. A candidate transfer must prove an exact count for every target and prefix, including empty answers, and report $U,P,B,\tau$ with scalable clustering bounds. Using full 61-bit $x$ labels would require 435 prefix-count calls to recover one seven-leaf witness; a shorter index label needs its own exact network proof. [pcc:unverified]

For a proposed explicit growing family, let $p_k$ be the least prime $-1\pmod{2^{k+2}}$ and $q_k=2^{\lfloor(\log_2p_k)/7\rfloor}$. Xylouris's exponent gives $p_k\ll2^{5.18k}$, so eventually $4q_k\mid p_k+1$ and $q_k=\Theta(p_k^{1/7})$. The norm-one torus supplies $q_k$ rational roots of $D_{q_k}$; $y^2=x^3-3x+1$ has both coefficients nonzero. This is a proposed selector/coverage family, not a prime-order family or an algorithm without the oracle below. [pcc:unverified]

## Conditional end-to-end speed and finite P-61 ledger

Let $C_7(q)$ be the cost of a **complete exact seven-sum query**, charged for successes, misses, signs, exceptional charts, and witness recovery. Let $N$ count all attempted uniform targets. The cold one-target cost is

$$C_{\rm E2E}=C_{\rm count/factor}+C_{\rm setup}+N(C_{\rm mix}+C_7+C_{\rm replay})+C_{\rm relation}+C_{\rm matrix}+C_{\rm recovery}.$$

The proposed size weighting gives $\mathbb E N=O(q)$ on odd prime-order families. The ledger charges mixing and witness replay separately. **If** an oracle has $C_7(q)=O(q^{4/3})$ field operations per call, setup and sparse matrix work fit $O(q^2\operatorname{polylog}p)$, and point-count/factor work fits the cube-root budget, then $\mathbb E C_{\rm E2E}=O(q^{7/3})=O(p^{1/3})$ field operations for $q=\Theta(p^{1/7})$. The relation argument uses uniform mixed targets and a left kernel after at most $q+1$ rows; no full factor-base rank assumption is needed. These are conditional reductions, not a proof that the oracle exists or runs at that rate. Bit operations carry additional polylogarithmic factors. [pcc:unverified]

| P-61 quantity | Value | Scope |
| --- | ---: | --- |
| $p^{1/3}$ reference count | 1,321,123 | Mathematical scale, not measured time |
| $q^{4/3}$ for $q=1024$ | 10,321 | Hypothetical per-query scaling reference |
| Canonical $x$ columns at $u=1$ | 486 | Exact finite count |
| Fixed row target for the simple collector | 487 | Sufficient for a dependency, which may arise earlier |
| Expected uniform nonidentity target queries | at least 6,903.57 | Fixed base, 487 rows, one credit per distinct coefficient vector within each draw |
| Full pair entries inspected over those calls | at least $1.6305\times10^9$ | Only if every call scans all 236,196 entries; remaining five-sum work excluded |
| Triple residuals inspected on empty calls in explicit $3+4$ | at least $9.8512\times10^{11}$ | Only if each empty call exhausts all $\binom{974}{3}=153{,}527{,}724$ signed triples; four-sum work excluded |
| Ideal negation-quotient rho | about $1.346\times10^9$ group steps | Random-walk model; not a matched benchmark |

For the fixed collector, cancel opposite signed leaves within each equation. The remaining vector has $\ell_1$ norm 1, 3, 5 or 7, giving at most 162,661,510,119,211,200 vectors. Each maps to one target. Uniform nonidentity draws therefore give at most 0.070543186 distinct rows per call on average. The [stopping-time argument](PROOF_NOTE.md) gives more than 6,416.57 expected empty calls. A different miss certificate can avoid the triple scan. Compared to the ideal rho reference, this collector would need to average below about 194,933 rho-step equivalents per call including setup and matrix work. The counts of inspections, field operations and group steps have different units. [pcc:unverified]

## Reproduction and remaining checks

Run from the study directory. The first two builds reproduce the December checks. The remaining commands replay the November evidence. [pcc:unverified]

```sh
g++ -std=c++20 -O2 -Wall -Wextra -Werror coverage_control.cpp -o /tmp/p61-control
/tmp/p61-control > /tmp/p61-control.csv
cmp /tmp/p61-control.csv coverage_control.csv
/tmp/p61-control --ordering > /tmp/p61-ordering.csv
cmp /tmp/p61-ordering.csv ordering_control.csv
g++ -std=c++20 -O2 -Wall -Wextra -Werror coverage_degree.cpp \
  -lgmpxx -lgmp -o /tmp/p61-degree
/tmp/p61-degree > /tmp/p61-degree.json
cmp /tmp/p61-degree.json coverage_degree.json
sha256sum -c SHA256SUMS
rustc --edition=2021 -D warnings -O p61_audit.rs -o /tmp/p61_audit
/tmp/p61_audit | jq . > /tmp/pair_spectrum.replay.json
/tmp/p61_audit --pair-x-u64be | sha256sum
g++ -std=c++20 -O2 -Wall -Wextra -Werror p61_bounds.cpp \
  -lgmpxx -lgmp -o /tmp/p61_bounds
/tmp/p61_bounds 486 236196 > /tmp/coverage_bound.replay.json
cmp /tmp/pair_spectrum.replay.json pair_spectrum.json
cmp /tmp/coverage_bound.replay.json coverage_bound.json
rustc --edition=2021 -D warnings -O p61_four_sum_norm_preflight.rs \
  -o /tmp/p61_four_sum_norm_preflight
/tmp/p61_four_sum_norm_preflight > /tmp/four_sum_norm_preflight.replay.jsonl
cmp /tmp/four_sum_norm_preflight.replay.jsonl four_sum_norm_preflight.jsonl
```

The coverage proof awaits external review and formalization. A complete $O(q^{4/3})$ query must handle misses and avoid listing 153,527,724 triple residuals per target. The remaining measurement requires relation collection, a matrix solve, scalar verification and a matched cold rho run on the same public target. No performance series changes. [pcc:unverified]
