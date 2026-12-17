# How close is the P-61 lift mean to 420?

**Within five millionths.** For each nonzero scale $u$, take the labels $1,\ldots,420$ and count all their ordinates on the scaled [public P-61 curve](../p61_signed_extensions_20261216/P61Field.lean). Call the count $V_u$. Lean [bounds the mean](P61Population.lean) over all $p-1$ scales, where $p=2^{61}-1$. [pcc:unverified]

$$|\frac{1}{p-1}\sum_{u\ne0} V_u - 420|
\le \frac{10{,}204{,}321{,}673{,}280}{p-1}<0.000005.$$

The [earlier lift calculation](../p61_lift_mean_20261215/MeanPopulation.lean) used two Hasse inequalities as hypotheses. A direct polynomial estimate now bounds both corrections. For **any cubic** $f$ over a prime field with $p\ge10{,}000$, including cubics with repeated roots, [Lean proves](SquareRoot.lean) [pcc:unverified]

$$|\sum_{x}\chi(f(x))|+1\le 8\lfloor\sqrt p\rfloor.$$

Here $\chi$ is the quadratic character, including $\chi(0)=0$. The key step is to construct a nonzero polynomial vanishing many times at each input of a chosen sign. Counting its free coefficients is only enough when we can rule out cancellation. [pcc:unverified]

![The gap between the two degree ranges matters.](bias.png)

**Consequence for the interval population.** Combining the lift and [collision bounds](../p61_signed_extensions_20261216/ProjectedCount.lean) yields a [positive total weight](WeightedPopulation.lean) with full capacity at most twelve times that weight. This says nothing about the cost of evaluating the exact seven-sum query. [pcc:unverified]

## Counting one sign at a time

Fix $s=1$ or $-1$, put $m=(p-1)/2$, and let $N_s$ count inputs with $\chi(f(x))=s$. For integers $A,B,T>0$, take a linear combination $P$ of the following $2AB$ [polynomials](LeadingDegrees.lean). [pcc:unverified]

$$f^{em}X^{i+pj},\qquad 0\le e\le 1,\quad 0\le i<A,\quad 0\le j<B.$$

**Independence.** Modulo $p$, the leading degrees are $i$ and $(p-3)/2+i$. When $2A+3\le p$ the two intervals are disjoint. The residue determines $e,i$ and the full degree then determines $j$. A nonzero coefficient vector has a [unique highest nonzero term](DistinctSum.lean). [pcc:unverified]

**Derivatives.** Set $J_0=X^i$ and $J_{k+1}=fJ'_k+(em-k)f'J_k$. Multiplying the $k$th derivative of each term by $f^k$ gives $f^{em}J_k X^{pj}$. The $p$th power has derivative zero. At the selected inputs, $x^p=x$ and $f(x)^m=s$. The [remaining polynomial](WeightedJets.lean) $s^eJ_kX^j$ has degree at most $i+2k+j$. [pcc:unverified]

**Multiplicity.** For each $k<T$ require the combination of these smaller polynomials to vanish identically. There are at most $T(A+B+2T)$ scalar conditions. If this is less than $2AB$, [pigeonhole](Constraints.lean) gives a nonzero solution. Since $f(x)\ne0$ and $T<p$, ordinary derivatives certify [multiplicity at least $T$](JetOrder.lean). Thus [pcc:unverified]

$$T N_s\le\deg P\le A-1+p(B-1)+3m.$$

**Combining the signs.** Repeat for the other sign with its own polynomial. Write $S=\sum_x\chi(f(x))$. Counting the zero class separately gives $|S|+p=2\max(N_+,N_-)+N_0$, where $N_0\le3$. Choose $B=\lfloor\sqrt p/5\rfloor$, $A=10B^2$ and $T=2B-1$. For $p\ge10{,}000$, [integer arithmetic](SquareRoot.lean) gives [pcc:unverified]

$$T(|S|+1)\le 2p+2A+4T\le 40BT\le 8T\lfloor\sqrt p\rfloor.$$

To see why this choice works, $2B-T=1$ leaves $A$ spare coefficients after the first $TA$ conditions. The remaining $T(B+2T)$ conditions cost fewer than $10B^2=A$. We also have $B\ge20$ and $25B^2\le p<(5B+5)^2$. These inequalities keep the degree intervals separate and give the last two comparisons. [pcc:unverified]

The auxiliary polynomial is an existence proof. No large matrix is formed on P-61. [pcc:unverified]

## From two cubics to all scales

For coefficients $a,b$ with $b\ne0$ and a nonzero label $t$, count solutions of $y^2=t^3+u^4at+u^6b$ as $u$ varies over the nonzero field elements. Write $S_1,S_2$ for the character sums of $X^3+aX+b$ and $X^3+aX^2+b^2$ respectively. The [exact total](../p61_lift_mean_20261215/Mean.lean) is [pcc:unverified]

$$(p-1)+S_1-\chi(b)+\chi(t)(S_2-1).$$

Each correction has absolute value at most $8\lfloor\sqrt p\rfloor$. Summing over $h$ labels gives a [total error](Fluctuation.lean) at most $16h\lfloor\sqrt p\rfloor$. On P-61, $h=420$ and $\lfloor\sqrt p\rfloor=1{,}518{,}500{,}249$. Individual scales can deviate more than the mean. [pcc:unverified]

**A second parameter choice** proves the [weaker margin](CubicEstimate.lean) $240(|S|+1)\le p-1$ for $p\ge32^7$, with $A=2^{20}$, $B=256$ and $T=511$. It suffices for the [mean and mass](LiftMargin.lean) estimates used in the population. This part uses the full list of scales, including repeated models and those receiving zero weight. [pcc:unverified]

**Independent checks.** Enumerating square roots and using Euler's criterion agreed on 1,246,567 evaluations across 52,199 monic cubics. For five further primes, five cubics each and both signs, the [controls](controls.rs) solved one system per sign with $A=27,B=2,T=3$. Direct division checked all 2,990 selected inputs. An [independent calculation](evaluation.rs) reproduced the ranks. [pcc:unverified]

| Prime fields | Cubics | Systems | Matrix rank |
|:---|---:|---:|---:|
| 7, 11, 13, 17, 19, 23, 29 | 52,199 | 0 | n/a |
| 59, 61, 101, 127, 257 | 25 | 50 | 82 to 86 |

**What remains.** The [prepared model](P61Population.lean) still takes matrix and exit rates of at least one half. The proof gives no measured values for these rates. The exact query, its cost and the cold comparison with matched rho remain open. [pcc:unverified]

**Replay** from this directory with the pinned public packages, Lean 4.35.0, Rust, Git and GNU/Linux. Preserve the sibling paths in the [proof map](PROOF_MAP.md). S3 is unnecessary. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
