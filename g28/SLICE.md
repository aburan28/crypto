# Most true controls are isolated in the visible bits

Use the unshifted [G27 law](../g27/PROOF.md). The result concerns the relation **before isolation**, for fixed target and fixed pattern. The affine filters have already been chosen when a verifier is constructed. There is no variable target input. Take b=ceil(log₂ r) and m=t+1 with t prime, m→∞ and m log b=o(b), including the optimizing ranges of interest. The group has prime order r, supplied through its operations and an injective code into a prime field of size P=Θ(r), P≥r. Use independent uniform affine permutations over that field, one per pool. Let

    α=(2t−1)/t²,   w=ceil(P b¹⁶ r^α/r),    N=rw/P,
    k=ceil(log₂ w),   l=mk,   X=N^m/r,   D=floor(b/32).

For one ordered pattern of m distinct pools and target τ, each hidden point A_i must have affine image y_i<w. Concatenate the m images using k bits each. Let T be the true words satisfying Σ A_i=τ. A test on the full cube must also reject invalid images and compressed codes. The raw law permits repeated physical points. They can be rejected at postselection, or the test may use the separated subset. The following estimates work for **any** fixed injective point codes. Group indices appear only in counts.

**Claim.** Simultaneously for all J=O(m²) signed patterns of G27, with probability 1−o(1) over their actual, possibly shared pool seeds, each T has

    l=(2+o(1))b,      log₂ X=(1+o(1))b,      X/2 ≤ |T| ≤ 2X.

All but at most X 2^(−b/3) words of T have no other word of T at Hamming distance ≤D. Also at most X 2^(−b/3) words have a repeated physical point. In what follows call an isolated word with distinct physical entries good.

**Population proof.** The lengths follow from αm=2+(t−1)/t² and the cost of the m rounded widths. The [G27 pattern variance](../g27/ACQUIRE.md) uses only two distinct inputs per permutation and bounds relative variance by 2m/N+1/X. Indeed for j<m matching slots the two sum equations have private variables, and the diagonal costs X. Chebyshev and union over J suffice. Two specified coordinates on a uniform raw sum slice are independent for m≥3. Thus the expected fraction with a physical coincidence, relative to X, is at most binom(m,2)/r. Use Markov.

**Close pairs.** Condition only on the images of a particular first tuple, assumed accepted. Fix a set of j>0 changed positions of a second tuple with the same target. There are at most r^(j−1) choices since one changed point is forced. For each candidate and each specified second address, the conditional probability of all required new images is at most (P−1)^−j. This uses just a second input at each changed position. It holds even with cross-slot equalities. The possible addresses inside distance D number at most

    Vol(l,D)=Σ_{a=0}^D binom(l,a).

Consequently the expected number of ordered distinct close pairs divided by X is at most

    Vol(l,D) Σ_{j=1}^m binom(m,j) r^(j−1)/(P−1)^j
       ≤ Vol(l,D) (1+r/(P−1))^m/r.

The j=1 term may be dropped. For l≤3b, the volume is at most (e l/D)^D≤2^(b/3) eventually, by the binomial theorem at D/l. The ratio is ≤2^(−2b/3+o(b)). Markov at 2^(−b/3) and union over all patterns prove the claim. A sharper finite bound can restrict the volume to addresses differing in precisely j slots. The [finite checks](exact28.py) exercise the conditional probability including invalid and infinity codes.

The small-distance property is uniform over **all** partitions of the l bit positions. In particular a verifier may choose a hierarchy, wiring and even the set of retained true words after observing the seeds. In contrast to a universal-target cut argument, no union over all r targets is justified here. The stated fixed number of targets, independent of the filters, suffices.
