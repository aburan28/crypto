# What do the lift counts tell us about P-61?

15 December 2026 · [PR #8400](https://github.com/isogeny-labs/crypto/pull/8400) · [Plan](PLAN.md) · [Lean](Moments.lean) · [Proof map](PROOF_MAP.md) · [Checks](replay.sh) · [pcc:unverified]

**One moment suffices for the asymptotic setup estimate.** For the [short interval in #8357](../p61_interval_m7_20261215/REPORT.md), two applications of Hasse's theorem give the required first moment. Lean checks the ensuing weight and cost inequalities using [#8397](../p61_interval_expectation_20261215/REPORT.md). The separate geometric collision bound and the local work assumptions remain inputs. [pcc:unverified]

**Two moments give stronger finite bounds.** The P-61 family has even lift counts. Checking a quadratic at those counts raises the acceptance guarantee from 70.50% to 75.12%, rounded down. The weighted rule and the implementation being priced stay unchanged. [pcc:unverified]

![The bound agrees with the weight at 404, 446 and 448. The inset shows the failure at the excluded value 447. The 421 allowed values are checked exactly.](bounds.png)

| Expected counts, all retries | Previous | This analysis |
|---|---:|---:|
| Setup lift tests | at most 597 | at most 561 |
| Draws | 689,028 to 82,175,062 | 955,958 to 76,680,574 |
| Misses | above 688,803 | 955,742 to 76,680,362 |
| Retained rows | at most 226 | 212 to 216 |
| Counting calls | 689,028 to 82,190,812 | **971,057 to 76,695,600** |

These are outward integer bounds on means. They do not bound every individual run. No P-61 target or matched Pollard rho was timed. [pcc:unverified]

## The first moment from two traces

Use the [public test family](../p61_interval_m7_20261215/REPORT.md) over a prime $p>3$. Write $F(X)=X^3+AX+B$, $AB\ne0$ and $4A^3+27B^2\ne0$. Put $h=\lfloor p^{1/7}\rfloor$. Let $\chi$ denote the quadratic character, with $\chi(0)=0$. For a uniform nonzero $u$, count both signs of the lifts over labels $t=1,\ldots,h$ on the scaled model. Write $f$ for that count. Odd prime group order rules out affine points of order two, so $f$ is even. Zero is counted separately with indicator $z$. [pcc:unverified]

Pulling a label back gives $x=t/u^2$ on the original model. For fixed nonzero $x,t$ this has $1+\chi(t)\chi(x)$ solutions in $u$. Write $L=\sum_{t=1}^h\chi(t)$. Summing $1+\chi(F(x))$ with these multiplicities gives
$$(p-1)(\mathbb E f-h)=h\sum_{x\ne0}\chi(F(x))+L\sum_{x\ne0}\chi(xF(x)).$$
The first sum is $-a-\chi(B)$ for trace $a=p+1-r$, where $r$ is the supplied group order. For the second sum substitute $X=B/x$. Then
$$\frac{B^2}{x^4}x F(x)=X^3+AX^2+B^2.$$
The multiplier is a square. This new cubic has discriminant $-B^2(4A^3+27B^2)\ne0$. With $a'$ the trace of the curve defined by the new cubic, the omitted value at zero contributes $+1$. Hence [pcc:unverified]
$$\mathbb E f-h=\frac{h(-a-\chi(B))-L(a'+1)}{p-1}.$$

By [Hasse's theorem](https://doi.org/10.1007/978-0-387-09494-6) (Silverman, *The Arithmetic of Elliptic Curves*, V.1.1), both traces are bounded in absolute value by $2\sqrt p$. As $|L|\le h$, the relative error is at most $(4\sqrt p+2)/(p-1)$. For $h\ge32$ we have $\sqrt p\ge 32^{7/2}>1024$, so $120(4\sqrt p+2)\le p-1$. This yields $\mathbb E f\ge119h/120$. These character identities and the application of Hasse are paper arguments. [pcc:unverified]

## A setup guarantee without a variance bound

Take $0\le z\le1$, $n(y)=y/2+z+1$ and $I=\{0,2,4,5,6,7,8\}$. For $y>8$ put
$$J(y)=\prod_{i\in I}(y-i),\qquad W(y)=J(y)^2/n(y).$$
Below or at 8 take both as zero. Let $w=W(\min(f,h))$. The acceptance probability at a given parameter is $w/W(h)$. It lies in $[0,1]$ by monotonicity on the active interval. For the integer support this follows directly from the [previous clipping theorem](../p61_interval_expectation_20261215/Interval.lean#L277). [pcc:unverified]

For $h\ge32$ all seven factors at $h$ are at least $3h/4$ and $n(h)\le h$. Thus $h^{13}\le64W(h)$. If $9h/10\le f\le h$, each factor satisfies
$$f-i\ge (h-i)-h/10\ge(13/15)(h-i).$$
Since $n(f)\le n(h)$ and $11(13/15)^{14}\ge1$, we have $W(h)\le11W(f)$. Therefore for the entire support $0\le f\le2h$,
$$(10f-9h)W(h)\le11h\,w.$$
Indeed the left side is nonpositive below $9h/10$. It is at most $hW(h)$ up to $h$. Above $h$ we have $w=W(h)$ and $10f-9h\le11h$. [pcc:unverified]

Average and use the first moment. Since $10(119/120)-9=11/12$,
$$\mathbb E w\ge W(h)/12\ge h^{13}/768.$$
Independent repeated model selection thus needs at most 12 trials in expectation. This still charges each failure. In particular the mass assumption in [#8397](../p61_interval_expectation_20261215/REPORT.md) follows with $w_0=W(h)/12$. Neither a second moment nor convexity of the clipped weight is needed for this step. [pcc:unverified]

## Which cost assumptions remain?

[The Lean module](Moments.lean#L196) works with the finite rational records of #8397. The lift and row data must match those in the energy estimate. The setup multiplier times the sum of weights must be at most the population size times $W(h)$. For exact uniform proposals with independent acceptance coins this is equality. The formal implication uses the inequality as an input. It derives the numerical multiplier 12. [pcc:unverified]

Since $f\le2h$, each row count is at most $h+2$. The same is true after averaging over the accepted models. With $H=h+1$ and $t$ a fixed polynomial power of one plus the input bit width, a price at most $cHt$ per setup trial contributes at most $12cHt\le cH^2t$. The earlier energy scale needs only $h^{13}\le4^{14}w_0$, which the new bound supplies. [pcc:unverified]

The [assembly theorem](Moments.lean#L225) still assumes a valid finite book, the correct pairing of models, per-model coverage and collision inequalities, an upper bound on the **mean** residual energy and the local prices. The old coarse assumptions $r\le256h^7$ and $R\le28\cdot4^7h^7$ suffice. For the intended family, $r\le 2p+1$, $p<(h+1)^7$ and $p-1\ge h^7$ give these once the residual formula on page 6 holds. [pcc:unverified]

[The endpoint](Moments.lean#L244) applies the prior uniform theorem. For fixed $c,k$, a single $K$ works for every admissible size and finite list. The expected charge has an upper bound $U$ with $U^3\le Kp$. The P-61 specialization still takes the conditions as hypotheses. The statement for $h\ge32$ does not supply a method for smaller sizes. [pcc:unverified]

The geometric argument in [#8355](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together), the external counting result used in #8357, the sampling and price assumptions, correctness, and the extension from finite prefixes to the full unbounded process are outside this formalization. The original [Dickson-root counting problem](https://github.com/isogeny-labs/crypto/pull/5289) remains separate. [pcc:unverified]

## P-61 and the effect of parity

Here $p=2^{61}-1$, $r=2305843010027268529$, $h=420$, $z=1$ and $B=$ `0x54aa66b458b77ec`. Set $x=f-420$. Then $x$ is even and $-420\le x\le420$. The [exact checks](moments.cpp) give $\chi(B)=1$ and $L=14$. With $T=\lfloor2\sqrt p\rfloor=3037000499$, let $m,M$ be the lower and upper ends obtained from the trace identity,
$$[m,M]=\frac{420(813574577-1)-14+[-14T,14T]}{p-1}.$$
Thus $1.29\cdot10^{-7}<m\le\mathbb E x\le M<1.67\cdot10^{-7}$. The order is taken from the supplied public instance. For the finite analysis retain the previous second-moment assumption with $C=\lceil\sqrt p\rceil$,
$$\mathbb E x^2\le V=420+\frac{420\cdot419(11C+5)}{p-1}\approx420.001275.$$
This is centered at 420, without subtracting the actual mean. [pcc:unverified]

Let $g(x)=W(\min(420+x,420))/W(420)$. Put
$$d=\frac{1-g(-16)}{1848},\qquad q(x)=1-d(x-26)(x-28).$$
The [ledger](moments.csv) checks $q\le g$ at all 421 possible values. Equality holds exactly at $x=-16,26,28$. Consequently
$$\mathbb E g\ge1-d(V-54m+728)\approx0.751294689676.$$
There is a probability law on these three contacts with those two moments. Using the earlier lower mean $-420(5C+1)/(p-1)$ gives $0.751294671979$ to twelve decimals rounded down. Most of the gain over $0.705091928427$ comes from the quadratic bound. [pcc:unverified]

**Negative control.** At $x=27$ the quadratic exceeds $g$ by $d$. The law on $-16,26,27$ matching $m,V$ is feasible without parity. Its acceptance is lower by $d$ times its mass at 27, about $0.00002016$. Thus evenness matters for the mean guarantee itself. [pcc:unverified]

## Comparing the same models across charges

Let $A=\mathbb E g$, $b=f/2+1$, $n=b+1$ and $\eta=(r-1)/r$. For an accepted model the intended rule keeps exactly $n$ hits per block. It draws fresh uniform targets, skips the identity and pays 70 additional counts per hit. A block restarts on the same model with probability $1/r$ under the independence assumptions for the final check. The expected block multiplier is $\tau=1/\eta$. These are the assumptions in [#8357](../p61_interval_m7_20261215/REPORT.md), stronger than the finite-prefix inequalities alone. [pcc:unverified]

Let $D(f)$ denote expected draws for one block, averaged over accepted models with that $f$. Values on zero-weight models are immaterial. Reaching each draw is decided before sampling it. The expected number of counting calls over all blocks is therefore
$$P=\tau\frac{\mathbb E[g(\eta D(f)+70n)]}{A}.$$
This uses the same lift count in both terms. It includes misses and all hit prefixes. [pcc:unverified]

For a lower bound, each net signed vector specifies at most one target. Cancelling opposite signs leaves odd norm $j\le7$. Choose $i$ nonzero positions, their signs and a positive composition of $j$. Thus the number of distinct targets is at most
$$N(b)=\sum_{j=1,3,5,7}\sum_{i=1}^j 2^i {b\choose i}{j-1\choose i-1}.$$
A uniform draw succeeds with probability at most $N(b)/r$. Thus $D_-(f)=rn/N(b)$ is a lower bound. The looser multiset count $\binom{2b+6}{7}$ gives a separate comparison $D_0(f)=rn/\binom{2b+6}{7}$. Neither count asserts that every vector gives a distinct feasible target. [pcc:unverified]

For the upper bound set $G(f)=f^7 w/W(f)$ for $f>8$, zero elsewhere, and
$$R=\frac{14\cdot4^7 h^{14}}{p-1},\quad S=5040h^7,\quad U(f)=\frac{5040G(f)+R}{S}.$$
The prior collision estimate gives $\mathbb E[gD(f)]\le r S\,\mathbb E U/W(h)$. Indeed the residual on a model is multiplied by $w/W(f)\le1$ before averaging. Only its unweighted mean needs to be at most $R$. We use $R$ inside $U$ for bookkeeping after this averaging. It need not bound every model. [pcc:unverified]

## Six finite optimizations with exact witnesses

For each row maximize $\lambda=\mathbb E T/\mathbb E B_0$ over all laws on the even support with $m\le\mathbb E x\le M$ and $\mathbb E x^2\le V$. In the table use $F(D)=g(\eta D+70n)$ and $F_+=\eta r S U/W(h)+70ng$. Prefix objectives exclude the common multiplier $\tau$ here. [pcc:unverified]

| Quantity | $T$ | $B_0$ | Mean | Contact values of $f$ |
|---|---:|---:|---:|---|
| Negative acceptance | $-g$ | $1$ | $m$ | 404, 446, 448 |
| Accepted shift | $xg$ | $g$ | $M$ | 388, 390, 434 |
| Collision allowance | $U$ | $g$ | $m$ | 404, 446, 448 |
| Negative multiset cost | $-F(D_0)$ | $g$ | $M$ | 376, 378, 430 |
| Upper prefix cost | $F_+$ | $g$ | $m$ | 404, 446, 448 |
| Negative signed cost | $-F(D_-)$ | $g$ | $M$ | 376, 378, 430 |

Subtract 420 from each contact to obtain the three deviations. For deviations $i,j,k$ and the indicated mean $\mu$, assign
$$\pi_i=\frac{V-(j+k)\mu+jk}{(i-j)(i-k)}$$
and cyclically permute. The [verifier](ratios.cpp) checks that all three masses are positive, sum to one and give moments $\mu,V$. Evaluate the ratio at this law and interpolate $T-\lambda B_0$ at these contacts by $a_0+a_1x+a_2 x^2$. [pcc:unverified]

Every quadratic is a majorant at all 421 values, with equality only at the three contacts. The checks give $a_2>0$ and $a_1<0$ for $\mu=m$ or $a_1>0$ for $\mu=M$. Thus the expected residual is at most $a_0+a_1\mu+a_2 V=0$. Since $\mathbb E B_0>0$, this proves optimality. [Lean checks the averaging implication](Moments.lean#L275). The [exact coefficients and gaps](ratios.csv) come from the native checker. [pcc:unverified]

**Scope of sharpness.** Each row has its own extremizer. They need not agree, have masses attainable by uniform parameters or describe a real curve. These are sharp bounds for the six specified moment problems. Sharpness for actual calls, misses or elapsed time is unresolved. [pcc:unverified]

## What tightened the accounting?

The [acceptance ledger](moments.csv) and [six objectives](ratios.csv) isolate what each estimate contributes. Each step uses the same weighted selection and the same block rule. Both endpoints below are rounded outwards after including retries. [pcc:unverified]

| Information used | Lower calls | Upper calls |
|---|---:|---:|
| Previous estimates from #8397 | 689,028 | 82,190,812 |
| Refined acceptance alone | 689,028 | 77,137,250 |
| Separate bounds on rows and draws | 901,633 | 76,695,674 |
| Joint pricing with multisets | 925,803 | 76,695,600 |
| Joint pricing with signed vectors | **971,057** | **76,695,600** |

The accepted row mean is $212+\mathbb E[xg]/(2A)$. Since $xg\ge x$ and $m>0$, it is at least $212+m/2$. The second objective gives a ceiling below 215.711 per block. For separate pricing, $D_0$ reduces to $2520r$ divided by the product of $2b+i$ for $i=0,1,3,4,5,6$. Its logarithm is convex and decreasing, hence the function is convex and decreasing. Jensen at the upper mean column bound gives a draw floor. The third objective supplies the ceiling. [pcc:unverified]

For the final draw floor, subtract 70 times the upper expected row count over all retries from the **unrounded** signed prefix floor, then divide by $\eta$. Subtract the upper row count once more to lower-bound misses. The analogous subtraction of the lower row count from the draw ceiling bounds misses above. Setup tests cost $1+420/A$ in expectation, since the zero indicator is invariant. Matrix pricing, verification and the other cost assumptions in #8397 are unchanged. [pcc:unverified]

### Reproduction without S3

Use the [pinned files](sources.sha256) with Lean 4.35.0 and a C++20 compiler with GMP, Bash and GNU core utilities. Run from this directory. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

This compiles both Lean sources, checks the [printed dependencies](axioms.log), performs the [axiom audit](audit.log) and runs the kernel replay. Omitting the flag checks the new module against its imports. The script compares optimized and checked C++ outputs and twelve exact quantities between programs. The Lake configuration also supports the repository proof gate. The outstanding measurements require an implementation meeting the counting specification, one verified cold P-61 result and a matched baseline. [pcc:unverified]
