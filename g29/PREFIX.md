# A deterministic partition that leaves half the point slots unknown

Use the unshifted [G27 plane](../g27/PLANE.md) and its [robust projection](../g27/PROOF.md). Let b=ceil(log₂ r), m=t+1 for an odd prime t≥3. Assume m² log b=o(b), which includes the optimizing range. Each of K=t m² independent pools uses a uniform affine permutation on an injective compressed code in F_P, choosing a prime P>max(r,2p) comparable with r. Let

    α=(2t−1)/t²,   w=ceil(P b¹⁶ r^α/r),   N=rw/P,   k=ceil(log₂ w),
    U=KN,          X=N^m/r,                l=mk.

One pattern fixes m different pools in order, sign and target. A raw word is the concatenation of accepted k-bit affine images with the specified group sum. Raw words permit coincident physical entries. Separated words require distinct points. All G27 patterns combined number J≤3m². The construction uses the same anchors, group law and control population as G27. Only acquisition changes.

## Choosing the partition

Write Q=r/b²⁴ and h=m/2. Then eventually

    N^(h−1) < Q ≤ N^h.

Indeed αh−1=(t−1)/(2t²) and 1−α(h−1)=(3t−1)/(2t²). The gap in the second comparison, of order b/t in the logarithm, dominates O(t log b) from the polynomial factors. Define e by

    2^e ≤ Q/N^(h−1) < 2^(e+1),         0≤e≤k.

Use exact rational powers and integer comparisons. Fix the first m−h addresses and the high k−e bits of the next one. Leave the low e bits and the remaining h−1 complete addresses free. A cell therefore has d=(h−1)k+e free bits. This is one prescribed partition, fixed **before** sampling the pools. At growing m, e/k tends to 3/4 since e=(1−(h−1)α)b+O(m log b), k=α b+O(log b). More generally d=b−24 log₂ b+O(m+1) since k−log₂ N=O(1).

After constructing the paid dictionaries, sample one of J patterns uniformly. Independently sample a uniform retained anchor in each of its first m−h pools and a uniform (k−e)-bit string for the partial address. Test the original target minus the known prefix point sum. Prefixes with no valid completion are allowed. Abort on an empty pool. No auxiliary prime hash or hidden word-to-log table is used.

## Why a fixed prefix isolates enough controls

Each pool size lies in [(1−1/m)N,(1+1/m)N] except with combined probability ≤K m²/N by the pair law and Chebyshev. Under this event the number C of equally likely prefix choices for any pattern satisfies

    C ≤ (1+1/m)^(m−h) N^(m−h) 2^(k−e) ≤ C₀ b²⁴ X,

where one can take C₀=12P/r. Use 2^k≤2w, 2^e>Q/(2N^(h−1)) and (1+1/m)^m≤exp(1). The count is also Ω(b²⁴X) by the other inequalities and (1−1/m)^m≥1/4. This bounds a probability denominator. No scan of these choices takes place.

For a fixed pattern let a spoiled word have another distinct **raw** word in its cell. Work before conditioning on pool sizes. Fix a first true tuple and expose only its affine images. For a second tuple sharing the fixed prefix, changes can occur only among the h remaining slots. With j changed slots there are at most r^(j−1) choices by the sum equation. For each changed slot the second image is uniform on the P−1 values other than the first, independently across slots. A changed full slot has at most w−1 possible images and a changed partial slot has at most 2^e−1. Thus expected ordered pairs divided by the raw mean X are bounded by

    (1+r(w−1)/(P−1))^(h−1) (1+r(2^e−1)/(P−1))/r
         ≤ (1+N)^(h−1) 2^e/r ≤ 2/b²⁴.

The product includes a harmless positive zero-change term. It upper bounds the sum over all nonempty changed sets. The same analysis includes a truncated final high-bit interval, overlapping physical points across addresses and repeated entries. It never uses three inputs of one affine filter. This is a much narrower event than a Hamming ball, with no volume loss for moving bits within the free suffix.

Each spoiled word contributes at least one ordered pair. By Markov the combined number of spoiled words over all patterns exceeds X/(2b¹⁸) with probability at most 4J/b⁶. Intersect this event's complement with the pool count event and G27's event of robustness against arbitrary deletions. The latter holds with exception O(b^−3), uniformly in the stipulated targets. No independence between good events is assumed.

## Adaptive certificate acquisition

After any rank history with projected dimension g=0, there exists a surviving evaluation outside the unavoidable tag space. By G27 it fails on >X/b¹⁸ separated controls. Removing **all** spoiled words leaves >X/(2b¹⁸) failing separated words, each in its own raw singleton cell. The partition is fixed once and the conclusion holds simultaneously for every history. Even a hostile choice in multiple cells cannot hurt this bound. Fresh random prefix sampling therefore increases the augmented rank or stops with conditional probability at least

    1/(2C₀ J b⁴²).

Require n≤n₀=ceil(2U) actual anchor occurrences. The individual size event already implies this. Allow n₀+q blocks, each of ceil(8C₀ J b⁴³) fresh prefix experiments, q the number of tags. The probability of a block with neither progress nor a stop while needed is at most exp(−4b). There can be at most n increases at g=0. Thus even the union bound (n₀+q)exp(−4b) vanishes. The algorithm never constructs the bad evaluation, the spoiled set or a rank predicate inside a decision.

A query returns any raw word via exact nonemptiness and at most d more binary prefix tests on the suffix, including the partial address. Reject physical repetitions outside. The control matrix has one column per occurrence with coefficient one and a tag entry σ. Incremental elimination gives g as the rank increase after appending the tag columns. A nonzero tag direction from a dependence on at most n+1 rows certifies g=1 by [the G27 identity](../g27/ACQUIRE.md). Recheck every point, sign, address, addition and cancellation on both occurrence and physical columns. Duplicate rows inside one tag may have their multipliers added. There are no shifts or slope columns to lift. Public-point-only stopping gives nonzero denominator with conditional probability 1−1/r. The [ledger](COSTS.md) charges all failures and verification.

## How much more can be fixed?

Fix a good list, so every pattern has ≤2X true words. Consider any menu of at most M masks, each leaving ≤d′ visible bits free. Include the pattern in the menu or multiply M by J. The menu may depend on the list and past history. Conditional on selecting a mask and on the earlier history, let the largest probability of a particular fixed part be at most 2^(u−(l−d′)). Then the probability that this cell contains any true word is at most

    2X · 2^(u+d′−l) ≤ 2^(1+u+d′)/r,

since N≤2^k. The bound averages over mask choices without a menu factor under this conditional assumption. If instead all M masks obtain proposals satisfying the probability bound individually, and the algorithm sees them before choosing, multiply by M by union. It even holds for correlated proposals. For L trials at these bounds the chance of any hit is at most 2LM 2^(u+d′)/r. More generally with A hits the expectation bound divided by A applies to the chance of at least A. This does not presume that many hits are necessary for every certificate.

Consequently 2^o(b) proposals with u=o(b) and log M=o(b) require d′≥b−o(b) for a nonvanishing chance. The construction above has u=O(m+1) by the pool-size bounds and C, and achieves d=b+o(b). With only g′ complete address slots left variable, or at most that many slots touched by free bits, d′≤g′k requires g′≥(1/2−o(1))m at growing arity. This is an asymptotically tight pinning tradeoff for this sampling class. A distribution concentrated on a learned set of unusually productive prefixes, large advice-dependent menus, or a verifier combining free bits without full point checks can evade that last interpretation.
