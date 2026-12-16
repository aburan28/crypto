# When does an ordinary sum admit legal chords?

15 December 2026 · [PR #8359](https://github.com/isogeny-labs/crypto/pull/8359) · Follow-up to [the finite counter audit](../p61_interval_cost_20261215/REPORT.md).

**Proposed result.** In a prime-order group, an unrestricted ordered count truncated at two suffices to decide whole-target chord support under the hypotheses below. There is also a test using distinct sums across a split. These statements do not give the number of legal words with a prescribed prefix. Computing either decision efficiently on P-61 remains open. [pcc:unverified]

![Equivalent whole-target conditions and their limits. Distinct partial sums are taken at one fixed split.](pipeline.png)

[Diagram source](pipeline.dot) · [Vector copy](pipeline.svg) · [Arithmetic](weights.csv) · [Manifest](SHA256SUMS)

## The two-word criterion

Let $A=-A$ consist of at least four nonzero elements of a group of odd prime order $r$, written additively. A word is an ordered list of leaves in $A$ with repetitions allowed. It is **mixed** if at least two signed leaves differ, and **pure** otherwise. It is legal if each addition after the first avoids adding either sign of the running sum. On a short Weierstrass curve this is exactly the affine chord condition. Write $jA$ for the set of unrestricted sums of $j$ leaves. [pcc:unverified]

Fix $n\ge2$, a nonzero $R$, and any split $1\le j<n$. The following conditions are equivalent.

1. A legal word of length $n$ sums to $R$.
2. A mixed word of that length sums to $R$.
3. At least two distinct ordered words of that length sum to $R$.
4. $|jA\cap(R-(n-j)A)|\ge2$.

When $r$ does not divide $n$, these also hold exactly when a single split $U+V=R$, $U\in jA$, $V\in(n-j)A$ has $(n-j)U\ne jV$. For $n=7,j=3$ that is $4U\ne3V$. [pcc:unverified]

**Proof except for legal reconstruction.** A legal word starts with two distinct leaves that are not opposite. There is at most one pure word for $R$, since multiplication by $n$ is either bijective or identically zero. A mixed word admits different permutations. Put unequal leaves on opposite sides of the split, then swap them to change the left sum. Conversely, two distinct left sums supply two distinct words. The excluded equality $nU=jR$ selects only one left sum when $n$ is invertible, and all pure words satisfy it. This also explains why duplicate table entries with the same partial sum cannot stand in for two distinct sums. [pcc:unverified]

## Constructing a legal word

This extends the [seven-leaf ordering argument](../p61_dickson_m7_20261127/PROOF_NOTE.md#fixed-p-61-model--chord-ordering-and-distinct-rows) to arbitrary arity and removes the need to find a shortest representation. Start with **any** mixed word of sum $R\ne0$. Shorten it only by even amounts preserving its sum, restarting after each change. [pcc:unverified]

First delete any opposite pair. For a mixed word with no opposite pair, work backwards. At a remaining sum $U$, a last leaf $X$ is forbidden precisely when $U=X$ or $U=2X$. Peel a legal last leaf while keeping the remainder mixed, until only two leaves remain. A legal peel leaves a nonzero sum. With at least three distinct labels, at most two are forbidden and removing any one leaves at least two labels. The final two distinct leaves are not opposite. [pcc:unverified]

If blocked with two labels, replace the remaining prefix as follows, **restore the peeled suffix**, then restart.

- If both labels occur at least twice, both must be blocked. Write $U=X=2Y$. Use the one-letter word $X$ for odd prefix length and $Y,Y$ for even length.
- If the prefix has $k$ copies of $X$ and one $Y$ with $k\ge2$, the only removable repeated label is $X$. For $U=X$ replace the prefix by $-Y-(k-2)X$. For $U=2X$ use $-Y+(4-k)X$. In the latter case $k=2$ is impossible since $Y\ne0$. In both expressions a negative coefficient means copies of the negative leaf. Each replacement has the same sum and parity and strictly fewer terms.

If a restart leaves a pure word of length $k$, then $k<n$. For $k>r$ replace $kX$ by $(k-2r)X$ using the indicated sign and restart. The case $k=r$ would have zero sum. For $2\le k<r$, start with $X,Y,X,-Y$ and append $k-2$ copies of $X$. Only $Y\in\{X,-X,-2X\}$ is forbidden. The first four terms sum to $2X$ and subsequent running multiples before each addition avoid $\pm X$. The new length $k+2$ fits. For $k=1$ the single letter already works. [pcc:unverified]

Pad any shorter legal result by pairs $Z,-Z$ avoiding $Z\in\{R,-R,-R/2\}$. Four fixed distinct base elements suffice for both choices. Every restart decreases the length by at least two, so seven leaves need at most three restarts. The number of operations after receiving a mixed word is bounded independently of the field size at fixed arity. This proves the missing implication. [pcc:unverified]

### Why the scope matters

- In the group of order 61, take $A=\{\pm1,\pm4\}$. Six copies of 1 and one $-4$ have sum 2. Ending with 1 would double. Ending with $-4$ leaves six identical letters. A replacement is necessary.
- In the group of order 101 take $A=\{\pm1,\pm2,\pm8,\pm32\}$ and the legal prefix $(-1,8,-8,8,-8)$ of sum $-1$. For target 2 the only two completions are $(1,2)$ and $(2,1)$. The first cancels the prefix. The second doubles at the last step. The whole-word criterion must not be used on that suffix.
- In the group of order 15, $A=\{\pm1,\pm6\}$ gives two pure triples for 3 and no legal triple. With only $\pm1$ in order 11, a mixed triple reaches 1 but no first chord exists.

The [support check](support_control.cpp) compares direct legal reachability, ordinary counts capped at two, and every split for all symmetric bases of size at least four in orders 5, 7, 11, 13, 17 and 19 for arities 2 through 12. The [CSV](support_control.csv) covers 837 bases, 153,560 nonzero cases and 921,360 splits. It includes 1,434 pure-only cases. The [witness check](witness_control.cpp) separately checks [74,522 mixed nonzero words](witness_control.csv) across five small fixtures. All reconstructed words replayed. The pure $k>r$ branch cannot occur after shortening a mixed seven-word in those fixtures. [pcc:unverified]

## Consequence for seven-sum coverage

The [P-61 testbed](https://github.com/isogeny-labs/crypto/blob/main/docs/curves/testbed/testbed.json), `icv1-fp61-tm813574577-a3b71255`, has $p=2^{61}-1$, $r=2305843010027268529$. We retain the preceding studies' order and parameter assumptions. For a sampled model let $f$ count signed rational lifts of $h$ distinct labels. In the scaled interval case count the positive labels $1,\ldots,420$ and reserve $z=1$ extra column at zero as in [#8357](../p61_interval_m7_20261215/REPORT.md). For both Dickson cases count all 1,024 labels including any translated zero, and put $z=0$. Each block waits for $n(f)=f/2+z+1$ rows. [pcc:unverified]

Let $U_k(f)$ count words of length $k$ having no opposite pair. With $i$ abscissae already used, a word can reuse any of the $i$ chosen signs or take any of $f-2i$ new points. Equivalently, partition its positions into $i$ nonempty blocks and assign distinct abscissae with signs. With Stirling numbers of the second kind,

$$U_k(f)=\sum_{i=1}^k S(k,i)\prod_{d=0}^{i-1}(f-2d),\qquad
 J(f)=U_7(f)-U_6(f)-f.$$

The seventh leaf of a zero-sum word is determined by the first six. Removing at most $U_6(f)$ such words and at most $f$ pure words leaves $N\ge J(f)$ mixed, opposite-free words with nonzero sum. Their targets all admit legal words by the new criterion. **Only the proof count is restricted.** A full query may return any legal witness, including one using an extra column. [pcc:unverified]

Let $D$ count ordered equal-sum pairs of these $N$ words that cannot be completely paired across the words. Every fully paired right word is a permutation of the left, so the remaining pairs number at most $7!N$. If $S$ denotes the number of nonzero targets with legal representations, Cauchy–Schwarz gives

$$\frac{1}{S}\le \frac{5040}{N}+\frac{D}{N^2}
\le \frac{5040}{J(f)}+\frac{D}{J(f)^2}\quad(J(f)>0).$$

The [joint degree estimate](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together) gives $\mathbb E D\le M=d\cdot7\cdot4^7h^{14}/P$, where $(d,P)=(2,p-1)$ for scaling and $(1,p)$ for translation. This imported geometric estimate is a proposed proof. [pcc:unverified]

### Two observable choices

Put $t=13(f-h)/h$. Compare $q=(1+t)_+$ with cap $K=14$, and $q=(1+t-t^2/4)_+$ with cap $K=2$, where the subscript takes the positive part. The slope 13 is the degree of growth of $J(f)^2/n(f)$. Accept a parameter with probability $q/K$ and retain it through recovery retries. These rational probabilities require $O(\log h)$ expected random bits by integer rejection. [pcc:unverified]

Use $\mathbb E f\ge h-e$ and $\mathbb E(f-h)^2\le V$. Write $c=\lceil\sqrt p\rceil$. For scaling $V=h+h(h-1)(11c+5)/(p-1)$, for translation $V=h+5h(h-1)c/p$. The interval uses $e=h(5c+1)/(p-1)$. Both Dickson means are at least $h$ here, so $e=0$ is a one-sided allowance. See [the moment proofs](../p61_dickson_m7_20261127/PROOF_NOTE.md#from-collisions-to-coverage). Thus $\mathbb E q\ge a=1-13e/h$ for the linear choice. Subtract $169V/(4h^2)$ for the quadratic choice. [pcc:unverified]

Take the maxima $B=\max qn(f)/J(f)$ and $C=\max qn(f)/J(f)^2$ over the even sizes $0\le f\le2h$ with $q>0$. [Exact arithmetic](weights.cpp) checks positivity of $J$ at every such size, computing each $U_k$ by the occupancy recurrence and inclusion-exclusion independently. Weighting the conditional block cost $r n(f)/S$ by $q/\mathbb E q$ bounds the mean without assuming independence between $f$ and $D$. The [coefficient-blind recovery argument](../p61_interval_m7_20261215/REPORT.md#recovery-and-total-cost) gives a $1/r$ retry probability per block. [pcc:unverified]

$$\mathbb E[\mathrm{draws}]\le\frac{r^2}{r-1}\frac{5040 B+CM}{a},
\qquad\mathbb E[\mathrm{lift\ tests}]\le z+hK/a.$$

### Proposed P-61 ceilings on expectations

| Selector | Previous draws | Linear draws | Linear lifts | Quadratic draws | Quadratic lifts |
|---|---:|---:|---:|---:|---:|
| Scaled interval | 82,175,062 | 55,463,294 | 5,882 | 61,488,251 | 935 |
| Scaled Dickson | 171,881,188 | 122,846,864 | 14,336 | 128,132,887 | 2,137 |
| Shifted Dickson | 96,973,420 | 61,426,777 | 14,336 | 64,069,530 | 2,137 |

[New fractions](weights.csv) · [Interval baseline](../p61_interval_m7_20261215/ledger.csv) · [Dickson baseline](../p61_dickson_m7_20261127/coverage_degree.json). The comparisons change both the proof and model selection. The linear rule has the smaller draw ceiling. The quadratic rule pays fewer setup tests in the bound. Draws include failures and block retries. The counts do not include a time per query, matrix execution or final replay. [pcc:unverified]

### How much can reweighting alone change this proof?

After comparing the rules, consider the relaxed problem retaining only the one-sided mean inequality, the second-moment ceiling, the range and parity of $f$, $D\ge0$ real and $\mathbb E D\le M$. The deterministic law $f=h,D=M$ is admissible. Any rule guaranteeing termination for every such law must accept $h$ with positive probability. At this law the weighted upper-bound expression before maximizing equals

$$L=\frac{r^2}{r-1}n(h)\left(\frac{5040}{J(h)}+\frac{M}{J(h)^2}\right).$$

Thus the worst value of that expression under any such rule is at least $L$. For a present certificate $U$, the potential relative reduction is at most $1-L/U$. Using the unrounded linear certificate gives limits of **0.592%** for the interval, 13 parts per million for scaled Dickson and 25 parts per million for shifted Dickson. The hypothetical law need not be realizable by a curve. This bounds the improvement of this particular proof method only. Sharper geometric information, different stopping rules and setup tradeoffs are outside the comparison. [pcc:unverified]

Run `./replay.sh` with Bash, GNU utilities, g++ and GMP development headers. It compares optimized and sanitized outputs with all three CSVs. Verify the archive with `sha256sum -c SHA256SUMS` before using [the render script](render.sh), as PDF metadata can change. [pcc:unverified]

Neither a two-word decision nor an unequal-split test supplies the missing fast finite query. The next discriminating question is the cost of finding one suitable split or certifying its absence. There is no cold P-61 timing, matched rho speedup, new PCC claim or performance series here. [pcc:unverified]
