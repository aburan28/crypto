# One scalar test for a mixed seven-sum

15 December 2026 · [PR #8382](https://github.com/isogeny-labs/crypto/pull/8382) · [Exact costs](ledger.csv) · [Small groups](toy.csv) · [Independent checks](audit.csv) · [Replay](replay.sh) · [Hashes](SHA256SUMS)

**Proposed reduction for one witness.** On the public P-61 Dickson alphabet, use one 10-bit weighted answer on a miss. A real hit survives the randomized test with probability at least $624/631$. Every surviving draw yields a verified mixed word. For uniform nonidentity draws, the full procedure requests at most **4.252995 scalar answers and 42.530 returned bits in expectation per draw**. This includes the fallback. [pcc:unverified]

![The upper bound on extra calls per row peaks at 16 rows. The procedure needs one witness even when the same input has many rows.](cost.png)

[Vector plot](cost.svg) · [Data](envelope.csv) · The curve bounds additional answers conditional on a nonzero test, divided by the number of genuine rows. The total cost of computing those answers remains open. [pcc:unverified]

### What changed since #8381

[The preceding method](../p61_dickson_moments_20261215/REPORT.md) certifies emptiness and recovers all rows using a 40-bit count and 63-bit weighted answers. A zero here **discards the draw**. It does not certify emptiness. The new method needs a single scalar field, permits losses and verifies one row. Every call still has to evaluate a weighted seven-sum, even on an unsuccessful draw. [pcc:unverified]

## A small field with a one-sided test

Work in an additive group of supplied odd prime order $r$. Use a symmetric alphabet $A$ of $q=2b$ distinct nonzero letters, written $\pm a_i$ for $1\le i\le b$. The public [P-61 fixture](../p61_dickson_m7_20261127/REPORT.md) has $p=2^{61}-1$, $r=2305843010027268529$, $b=486$ and $q=972$. Its scalar test field here is $\mathbb F_{631}$. The group, coordinate field and test field play different roles. [pcc:unverified]

Fix $t\ne0$. A word is an ordered seven-tuple of letters adding to $t$. It is mixed unless all seven letters agree. The required operation returns one scalar for a table of $q$ weights. Define
$$B_t(w)=\sum_{x_1+\cdots+x_7=t}\prod_{j=1}^7w_{x_j},
\qquad F_t(w)=B_t(w)-\sum_{7a=t} w_a^7.$$
Use ordinary sums over **all ordered words** with the same table in all slots. Compute the pure correction with the actual modified weights on every call. A scan of the alphabet suffices. [pcc:unverified]

### The first answer

Draw independent uniform weights, one per signed letter, over a prime field $\mathbb F_L$ with $L>7$. If no mixed word exists then $F_t$ is identically zero. Otherwise a mixed multiset contributes a distinct monomial with coefficient $7!/\prod_a n_a!$, nonzero in this field. Thus
$$\Pr[F_t(w)=0\mid t\text{ supported}]\le 7/L.$$
This is the polynomial identity test of Schwartz and Zippel. To see the bound, expose all but one variable. If the highest power of the last variable is $d$, its leading coefficient has total degree at most $7-d$. Apply induction to its vanishing, then the univariate bound $d/L$ when it survives. [pcc:unverified]

Use fresh weights on each draw. On a nonzero result keep those weights. Each word has a signed row, or net, $v_i=n_{a_i}-n_{-a_i}$. Write $\beta_v$ for the sum of products of the original weights over all mixed words with this net. The total is nonzero, so at least one $\beta_v$ is nonzero. This remains true even when other nets disappear. Let $k$ count **all** genuine mixed nets at $t$. [pcc:unverified]

## How seven more answers reveal an isolated row

Consider any bucket of nets. Its base answer is $Y_0=\sum_v \beta_v$ in that bucket. For seven distinct scalars $T$ outside the axis indices, modify the weights on $a_i$ and $-a_i$ by factors $T-i$ and $(T-i)^{-1}$ respectively. Use $T=487,\ldots,493$ for P-61. Each word with the same net acquires the same factor. A bucket with exactly one visible net therefore satisfies
$$Y_T/Y_0=\prod_i (T-i)^{v_i}.$$
Here visible means $\beta_v\ne0$. Try every bucket with $Y_0\ne0$, including the initial bucket containing every net. The next page explains how to obtain these answers. [pcc:unverified]

### Monic interpolation with a removable factor

For each possible number $h=0,\ldots,7$ of positive letters, solve the seven equations
$$Y_0 A(T)=Y_T B(T),\qquad \deg A=h,\quad\deg B=7-h$$
for the seven lower coefficients of **monic** polynomials. For the correct $h$ in an isolated bucket, the products of $X-i$ over the positive and negative letters give a solution. Any two solutions at that same $h$ have cross difference $AB'-A'B$ of degree at most six by monicity. It vanishes at seven distinct points, so the reduced ratios coincide. [pcc:unverified]

Cancel the monic gcd **before** checking denominators. A singular system can return a common factor $X-T$ vanishing at a sample. Reject invalid ratios and require complete splitting over the allowed indices. Subtract negative multiplicities from positive multiplicities, check odd norm at most seven and exclude pure nets $\pm7e_i$. Opposite pairs restore length seven. Independently check the group sum and mixed word. A fit to a nonsingleton bucket is accepted only if it also passes these checks. [pcc:unverified]

By the [whole-word argument](../p61_chord_support_20261215/REPORT.md), a mixed word gives a legal chord witness for the stated alphabets with $q\ge4$, allowing replacement. Replay the actual legal word and use its actual row. The tiny controls check mixed words in abstract groups. [pcc:unverified]

## Isolating one row by cyclic hashing

The finite schedule uses $m=5,15,35,63,105$ buckets in succession. All divide 630. At each stage draw fresh independent uniform residues $c_i$ modulo $m$. The bucket of $v$ is $\sum_i c_iv_i\bmod m$. For a primitive $m$-th root $\zeta$ in the test field and each $j=0,\ldots,m-1$, use weights
$$w_{\pm a_i}\,\zeta^{\pm j c_i}$$
on the base channel and apply the same phases to the seven modified channels. The product of the phases is constant on each bucket. The inverse transform, multiplying the $j$-th reply by $\zeta^{-ju}/m$ and summing over $j$, gives the answer for bucket $u$. All eight $j=0$ answers are shared across stages. This use of small roots is related to [Arnold, Giesbrecht and Roche, §2](https://arxiv.org/pdf/1401.4744#page=6). Here the exponents encode signed rows, and a verified witness allows early stopping. [pcc:unverified]

### Exact pairwise collision probability at P-61

The [radius-three census](../p61_dickson_multiplicity_20261215/REPORT.md) gives injectivity on integer vectors of norm at most three. Consequently there is no nonzero kernel vector of norm at most six, since such a vector can be split into the difference of two radius-three vectors. If $v\ne v'$ give the same $t$, their difference has norm at most fourteen. [pcc:unverified]

No odd prime divisor of $m$ divides every component of that difference. Otherwise divide through by that prime. It is invertible modulo $r$, giving a nonzero kernel vector of norm at most four. Thus the dot product against the difference maps onto the entire cyclic group, even for composite $m$. Its zero probability is exactly $1/m$. [pcc:unverified]

Fix one visible net after the screen and before the hashes. Isolation from all other nets guarantees recovery. Conditional on reaching the stage, the failure probability is at most
$$u_m(k)=\min(1,(k-1)/m).$$
This union bound needs fresh stages. It does not need joint independence of distinct pairs, or knowledge of $k$ by the procedure. [pcc:unverified]

## A deterministic fallback on every pass

Write $T_t(u_1,\ldots,u_7)$ for the multilinear mixed-word sum with the weight table $u_i$ in slot $i$. It is symmetric because the condition on the word is permutation invariant. Its diagonal is $F_t$. In characteristic above seven,
$$T_t(u_1,\ldots,u_7)=
\frac{1}{2^6\,7!}\sum_{\epsilon_1=1,\ \epsilon_2,\ldots,\epsilon_7=\pm1}
\left(\prod_i\epsilon_i\right) F_t\left(\sum_i\epsilon_i u_i\right).$$
Expanding over all signs kills terms unless every index occurs an odd number of times. There are seven slots, so each occurs once. Global reversal gives two equal contributions and permits fixing the first sign. [pcc:unverified]

### Narrow five slots, then check a pair

Start with the nonzero result $F_t(w)$. Narrow the next unrestricted slot to a singleton by halving its current set of letters. Compute the mixed sum for one half by masking the slot's weights to zero outside that half. If it vanishes, take the other half, whose sum equals the nonzero parent by linearity. Otherwise keep the tested half and its new nonzero sum. Repeat for five slots. [pcc:unverified]

While narrowing slot $d$, the remaining $7-d$ suffix tables are identical. Group equal sign sums for this suffix and weight by their signed binomial multiplicities. Each test costs at most $2^{d-1}(8-d)$ scalar replies. The five bounds are $7,12,20,32,48$, giving
$$119\lceil\log_2 q\rceil=1190\quad\text{at P-61}.$$
Scan the sixth letter and look up the forced seventh in a sorted dictionary. Check that the result is mixed. A nonzero masked value guarantees at least one such completion. No further scalar query is needed. [pcc:unverified]

Masking, adding tables and subtracting pure words all cost local work. This fallback uses the same prime field and the same target as the first call. There is no negative certificate on a discarded draw. [pcc:unverified]

## What the finite protocol costs

Let $D=r-1$ and let $H$ count supported nonidentity inputs. The [census ledger](../p61_dickson_multiplicity_20261215/bounds.csv) gives $\sum_{t\ne0} k(t)\le V=162661510119210228$. Conditional on a pass, start with seven extra answers. The first attempt always works for $k=1$. For $k>1$ set $z=1$. At stage $m$ add $8(m-1)z$ to the expected upper bound and replace $z$ by $zu_m(k)$. Finally add $1190z$. Denote the resulting upper bound by $C(k)$, with $C(1)=7$. [pcc:unverified]

The [finite search](search.csv) ranked all increasing subsequences of $3,5,9,15,21,35,63,105$, including the empty one. It minimizes $\max_{k\ge1} C(k)/k$ **within this menu and bound**. It suffices to test through $k=106$ because from there every failure bound is one. The selected mask 234 gives $C(k)\le\min(2941,46.113521k)$ with the peak ratio at 16. The full eight-stage menu gives 53.390910 per net. [pcc:unverified]

### Uniform draws and a block of 487 passes

Sampling with replacement, a fresh uniform nonidentity draw needs at most $1+46.113521V/D$ expected answers. The pass probability is at least $\alpha H/D$ with $\alpha=624/631$. Thus the expected number of draws increases by at most a factor $631/624\le1.011218$ compared with exact support testing. Every pass spends at most 2,941 extra calls, so the expected block cost is at most $487(D/(\alpha H)+2941)$. [pcc:unverified]

| Assumption for $H$ | Draws, upper | Scalar calls, upper |
|:---|---:|---:|
| [Census](../p61_dickson_multiplicity_20261215/REPORT.md), at least 390,292,604 | 2,909,465,052,098 | 2,909,466,484,365 |
| [Size hypothesis](../p61_dickson_signs_20261215/REPORT.md), at least 3,000,000,000,001 | 378,514,231 | 379,946,498 |

The second line uses five distinct axes as in #8380. Each sum there extends by an opposite pair. Both lines are ceilings on expectations with fresh draws and one credit per pass. A materialized input table has $972\cdot10=9720$ bits per call before target encoding. The [independent calculation](audit.csv) bounds the corresponding mean by 41,340 input bits per draw. These logical volumes exclude local work, evaluator time, and any new block required after the dependency check. [pcc:unverified]

## A prime-field version for growing alphabets

Take $h=\Theta(p^{1/7})$, $r=\Theta(p)$ and $4\le q=O(h)$ with the setup and [weighted coverage assumptions](../p61_dickson_m7_20261127/PROOF_NOTE.md#an-observable-acceptance-rule-for-one-target) giving $O(h)$ expected draws. No short-relation census is assumed here. Use a power of two $M$ just large enough to reach $\lceil\log_2 q\rceil$. Take a prime
$$N<L<2N,\qquad N=\max(q+7,14M).$$
Bertrand's postulate suffices. Even trial division throughout this interval costs $\widetilde O(q^{3/2})$ bit work. The seven evaluation nodes can start at $b+1$. [pcc:unverified]

### Integer buckets without roots of unity

For $m=2,4,\ldots,M$ sample independent $c_i$ in $\{0,\ldots,m-1\}$ afresh. Use the integer $J(v)=\sum_i c_iv_i$ in $[-d,d]$ for $d=7(m-1)$. For any pair $v\ne v'$, conditioning on all but one differing coordinate leaves at most one possible value for a collision. Thus its probability is at most $1/m$. [pcc:unverified]

For each of the eight tables multiply the signed weights by $z^{\pm c_i}$, for $2d+1$ distinct nonzero $z$ in the field. Multiply each reply by $z^d$ and interpolate the polynomial of degree at most $2d$. Its coefficient at index $d+J$ is the requested bucket sum. This costs $O(m)$ ordinary scalar calls. Try all buckets, then use the same fallback if necessary. [pcc:unverified]

The geometric sum of widths through the first $m\ge4(k-1)$ is $O(k+1)$, stopping at $M$ if earlier. Charge the envelope $112m$ for the $8(14m-13)$ evaluations at a stage. Beyond that threshold the expected envelope halves or better at each step, since continuation has probability at most $1/4$. The fallback costs $O(\log q)$ multiplied by a probability at most $\min(1,(k-1)/M)$. The expected **total scalar calls** on a draw are $O(k+1)$, including the screen. No value of $k$ is an input. [pcc:unverified]

## The end-to-end cost condition

Under the preceding assumptions the mean of $k$ on a fresh uniform nonidentity draw is at most $q^7/(r-1)=O(1)$ uniformly in the chosen model. A fresh screen preserves the expected draw bound within a constant factor. Whether a draw is reached depends on the past. Its conditional mean charge is still bounded, so summing over reached draws gives $O(h)$ expected scalar calls. [pcc:unverified]

### Work that remains outside the scalar operation

- Build the dictionary and weights. Scan letters to subtract pure words and find linear factors of the two small polynomials. There are eight monic systems per nonzero bucket. Check each resulting mixed word and the actual legal replacement. These operations cost $\widetilde O(q)$ per call or bucket. Even ordinary polynomial interpolation at these widths costs only a power of $\log q$ per stage. [pcc:unverified]
- Skip the identity when sampling, retaining its sampling cost. Use indexed storage and charge bit operations, including addresses, field arithmetic and random bits. The tilde hides polylogarithmic factors in $p$. Sampling a bounded integer by rejection has constant expected trials. The new local charges total $\widetilde O(h^2)$ in expectation. Keep the original alphabet setup, sampling, [sparse dependency and verification](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) charges. [pcc:unverified]
- Conditional on drawn points, all screens, witness choices and dependency choices must ignore the hidden coefficients. Each pass contributes one checked row. Verify a nonzero dependency and the final result. Under the cited prime-order sampling argument a zero denominator costs a new block with probability $1/r$, a mean block multiplier $r/(r-1)$. [pcc:unverified]

### The missing operation

If the whole setup fits $O(h^{7/3})$ bit work and **every weighted scalar call**, including a miss, costs $O(h^{4/3})$ in the same model, the resulting conditional bound is $O(h^{7/3})=O(p^{1/3})$. An amortized substitute must cover the adaptive sequence of weights and targets including failed draws and retrials. We have no such cost bound for the Dickson alphabet. [pcc:unverified]

## Can translated replies use a short sum of products?

Consider either the raw or mixed reply with the original random weights, before conditioning on a pass. Write $f(t)$ for that reply. Suppose one wants the exact values $f(x-y)$ for **all** $x\ne y$ in the group as a sum of $s$ products $g_i(x)h_i(y)$ over the scalar field. This imposes rank at most $s$. The functions may depend on the entire weight table. The following statements apply to each choice of reply separately. [pcc:unverified]

### Any single common value at the identity

Use cyclic indices for the proof. Over a splitting field with primitive $r$-th root $\xi$, the matrix with the natural diagonal is diagonal in the Fourier basis, with eigenvalues $\lambda_j=\sum_t f(t)\xi^{jt}$ up to reindexing. For $j\ne k$, $\lambda_j-\lambda_k$ is a nonzero polynomial in the weights. Four copies of $a$ and three of $-a$ give the coefficient $35(\xi^{ja}-\xi^{ka})\ne0$ for their monomial. Thus a tie has probability at most $7/631$, also when evaluating a polynomial over the larger field on base-field samples. [pcc:unverified]

A common diagonal change shifts all eigenvalues by the same base-field scalar. A removable eigenvalue must satisfy $\lambda_j=\lambda_{631j}$ by Frobenius. The [order certificate](rank.rs) factors $r-1$, tests a full-order witness 23 and checks the order of 631 by successive prime divisions. It gives $\mathrm{ord}_r(631)=(r-1)/16$. Each nontrivial orbit shares this tie event. A union bound over 16 orbits gives probability at least $1-112/631$ that **every** common fill has rank at least $r-1$. [pcc:unverified]

### Even arbitrary diagonal changes

For any completion $A$, let $Z$ be diagonal with entries $\xi^x$. The commutator $ZA-AZ$ ignores the entire diagonal. In the Fourier basis $Z$ shifts by one, so the commutator has rank equal to the number of unequal adjacent eigenvalues. This rank is at most twice the rank of $A$. Taking expectations gives
$$\mathbb E s\ \ge\ r(1-7/631)/2.$$
These results restrict a literal separated table. They give no general lower bound on the time for one coefficient, a Boolean decision or a method using different weights at different targets. [pcc:unverified]

## Reproducing the finite controls

Run **sha256sum -c SHA256SUMS** and **./replay.sh** in this directory with the sibling studies present. The script pins two source receipts, compiles four Rust programs in optimized and checked modes, enables overflow checks and compares all six CSVs. Each execution is limited to 180 seconds and 2 GiB of address space. Use Bash, GNU utilities and recent 64-bit Rust. The [PDF builder](render.sh) uses Inkscape, ImageMagick, Pandoc and pdfLaTeX with txfonts. [pcc:unverified]

### Checks that can fail

- The [ledger](ledger.rs) propagates upper probabilities forward. A separate [backward recurrence](audit.rs) starts with the fallback and verifies all 256 scores and the selected 106-row curve. It also compares the supported endpoint counts with the [earlier controls](../p61_dickson_moments_20261215/toy.csv). [pcc:unverified]
- The [toy experiment](toy.rs) uses eight fixed small cyclic alphabets. The weights are $1,\ldots,q$ in signed order. The base screen agrees between direct convolution with pure subtraction and mixed multinomial enumeration. Of 2,874 nonempty nonidentity inputs, **two screened to zero**. Varying only the first weight from 1 through 630 gave 1,476 losses among 1,810,620 tests. These are fixed tests, with no probability inferred from them. [pcc:unverified]
- One representative multiset for each of 5,278 nonidentity nets passed isolated reconstruction. Both types of transforms matched 12,016,448 scalar cells against direct bucketing. The cyclic tests use the initial bucket and the five selected widths. Integer tests use widths 2, 3, 4, 8 and 9. The codes $(1,7,29,101)$ are deliberately reused modulo each width. This leaves 32 passes unresolved by the cyclic tests. [pcc:unverified]
- A zero hash repeats the initial bucket. All 970 passes left after that first attempt, including the 32 above, had a mixed completion by the fallback. Its 323,059 scalar terms were checked at the level of each masked sum by direct slot convolution. The [rank checks](rank.csv) compare elimination with the spectra and commutators on orders five and seven for 5,048 matrices. [pcc:unverified]

Two independent readings checked the mathematical reductions. External review and formal certification remain outstanding. The research-KB executable was unavailable. No P-61 weighted aggregate or matched cold solve was timed. No benchmark record changed. [pcc:unverified]
