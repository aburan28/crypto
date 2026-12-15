# A tiny exact verifier with an expensive construction

## Partition and model

Use the [joint rewrite](../joint/README.md) with power-of-two block sizes, so that validation reduces to

    Σ z_i W_i = T,  z_i in {0,1},   T=−C.

Let B be the number of free bits and let r be the odd prime subgroup order. In this note B=ceil(log₂ r) for scaling and probability statements unless specified. The target T can be compiled into the predicates. For a chosen order define P_i as the set of sums of the first i bits and Q_i as T minus the set of sums of the remaining bits. The live states S_i=P_i∩Q_i are exactly the partial sums that can occur in a valid address.

[rolling.py](rolling.py) builds P forward to the midpoint and Q backwards to the same cut. It intersects these frontiers and propagates the surviving states toward both ends, keeping a state only if a neighbor exists through a legal step. For instance S_i=P_i∩(S_{i+1}∪(S_{i+1}−W_i)) with zero-based bit numbering. This induction also covers repeated sums and weights equal to zero.

At each layer assign consecutive local codes to S_i. A vertex accepts its input state, bit and next state precisely when both codes exist and the next value is the previous one plus the selected weight. The initial and terminal states, when present, have single possible values. Use an always-false transition for an empty language. The state width is d_i=ceil(log₂ max(1,|S_i|)). For B bit edges the resulting graph has

    E=B+Σ_{0<i<B} d_i,     Δ=max_{0≤i<B}(1+d_i+d_{i+1}).

Zero-width states need no transmitted bit. A vacuous equality can be added for literal connectivity at unit cost per such boundary, omitted in these counts. Each valid address uniquely determines its partial sums and hence an accepting path. Every accepting path ends at T and the original signed choices follow by the inverse index transformation. Unused codes do not admit assignments. Count with ordinary state-vector propagation and extract by pinning or by following a path. A point-only extracted address is usable with probability 1−1/r by the prior label argument.

## An exact minimum at every cut

Group the prefixes by the set of suffixes completing them. For two prefixes of equal sum these sets coincide. For distinct sums the sets are disjoint. Thus there are precisely |S_i| distinct nonempty residual sets. Moreover even a nondeterministic Boolean chain needs at least |S_i| boundary messages. Choose one accepting full string per live sum. Two of these strings sharing a message would let us splice the prefix of one with the suffix of the other, accepting a false sum. This proves optimal width for that cut and order in a chain reading each bit once. It does not bound general circuits with long connections or alternative variable encodings.

Let Z be the number of matching point addresses. Since |S_i|≤Z and E[Z]=2^B/r<2, E[Δ]≤1+2E[Z]<5 and E[E]≤B+(B−1)E[Z]<3B. With probability ≥1−2/B we have Z≤B, and the sparse transition descriptions then have polynomial size. These are size statements **after** compilation. Constructing even the middle intersection already decides feasibility. Replacing that step by an unpriced table, oracle, or advice string would hide the problem.

## Why choosing the bit order cannot rescue explicit frontiers

For this theorem use a particular family of APS blocks. Set the first size to two for odd B and one for even B. All other blocks have size two, with floor(B/2) such blocks. The normalized W_i are independent and uniform. Indeed each noninitial block supplies V and −2U−V, an invertible linear change over the odd-order field. U_1 randomizes T independently, even if the first size is one. This proof does not assume that multiple binary digits of a long scalar progression are independent.

Write k=ceil(B/2), d=floor(B/8). Except with probability at most

    Σ_{i=1}^d binom(B,i) 2^i / r   +   binom(B,k) (3^k/r)^6,

**every** subset I of k positions has at least (1−242/2^(d+1)) 2^k distinct sums. The same relative estimate holds for all smaller subsets. The bound is useful asymptotically and may be vacuous at tiny sizes.

1. Each nonzero signed difference in {−1,0,1}^B has zero weighted sum with probability 1/r. The first term is a union bound excluding those supported on at most d positions.
2. Fix a k-subset I. If the signed differences in its kernel span dimension at least six over F_r, some six independent such vectors vanish simultaneously. For any specified independent tuple the probability is r^(−6). There are at most 3^(6k) tuples. Union over I gives the second term.
3. Otherwise the span has dimension at most five. Projection onto five or fewer pivot coordinates is injective on it, so at most 3^5−1=242 nonzero signed differences remain. Any smaller subset embeds into a k-subset. A particular difference of support weight j accounts for exactly 2^(|I|−j) ordered binary word pairs. Since j≥d+1 this gives the claimed loss bound on the number of distinct sums, even without dividing by two for opposite orientations.

Both failure probabilities decay exponentially. At B=256, [integer checks](audit.txt) bound them separately by 2^−87 and 2^−61. The lost fraction is at most 242/2^33, below 3×10^−8. These are counting bounds for this distribution, not a timing estimate. They even cover an order selected after seeing the points. More generally an unbalanced split must enumerate some side containing at least k positions. That side contains a translate of a k-subset's sumset. A procedure materializing all distinct sums on both sides therefore spends Ω(√r) on the good event. This does not rule out implicit sum representations or algorithms that never finish either frontier.

## Cost accounting and checks

The compiler stores both halves with O(2^ceil(B/2)) point records, using expected hashing. The raw generation takes at most 2^floor(B/2)+2^ceil(B/2)−2 group additions with deduplication at each stage. Pruning and transition construction add further work. Compilation can use linear passes over the two fronts, plus O(B Z) updates on the live states. Sorting the toy states for stable IDs incurs extra comparison costs. Input generation, final group verification, label work, storage and retries are additional. The observed frontier counts exclude these costs and exclude the cost of finding an optimal order. A table of compiled transitions reused for the same fixed T has already answered the relevant existence question. For a new independent T its live states must be justified again.

[cuts.py](cuts.py) minimizes the counted forward and backward insertions by subset dynamic programming. For each subset I the optimal one-sided cost is the minimum over last bits j of cost(I excluding j)+|P(I excluding j)|. Complementary sides have independent order choices. [audit.py](audit.py) checks that optimizer against all 24 orders for every length-four weight vector over orders three and five. All savings reported in the summary grant this ordering work for free.
