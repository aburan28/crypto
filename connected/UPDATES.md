# How many predicates must learn the target?

This intermediate model allows target-specific compilation. Fix any weights W and a Boolean predicate network built independently of the target, with n vertices, degree at most Δ and a fixed decoding of its address wires. When T arrives the compiler can replace the predicates at any set U of at most t vertices. It can choose locations after seeing T. Assume the only target dependence is through those replacements. Allow unlimited work and arbitrary new truth tables, but keep the topology and decoding fixed.

Success means at least one assignment is accepted and **all** accepted addresses actually sum to T. It is enough for the modified network to recognize one solution. For uniform independent T in a group of order r, its success probability is bounded by

    (1/r) Σ_{|U|≤t} 2^{e(U)} ≤ (1/r) Σ_{j=0}^t binom(n,j) 2^{jΔ},

where e(U) is the number of distinct wires incident on U. Count a wire connecting two edited vertices only once.

**Proof.** For a successful replacement, fix one accepting assignment. Record U and the bits on every incident wire. Drop the predicates of U and keep those bit pins. All remaining satisfying assignments pass the replacements because every edited predicate sees exactly the same bits as before. There is at least one remaining assignment. Its decoded sum must equal T, and all the remaining assignments have that same sum. The record thus determines T without specifying any replacement table. Count records and divide by r. Randomized preprocessing independent of T works by conditioning. In the binary-block APS model the normalized T is uniform even conditional on the weights by [the invertible transformation](FRONTIERS.md).

The first count can be tightened for a particular template. Enumerate the possible records and collect the distinct sums of nonempty residual languages that have exactly one sum. This set is exactly the attainable targets when arbitrary replacements are allowed. To realize a record, each edited vertex tests its assigned local bits for equality.

[updates.py](updates.py) compares this characterization against full replacement-table enumeration in 750 toy cases. [Results](updates.txt) also price example template sizes. At B=256, r>2^255, n=512 and Δ=7, success probability ≥1/2 requires at least 20 edits even when locations are adaptive. With fixed locations the bound gives at least 37 edits. In general, for n=O(B) and bounded degree, t=o(B) yields only 2^o(B) records and exponentially small success.

This is a necessary information condition. Linear edits might be cheap, and the result does not imply square-root work. It excludes a tiny update set as the sole source of target dependence. It does not apply to an additional uncharged target input, target-dependent rewiring, arbitrary false matches resolved outside the network or target-dependent address decoding.
