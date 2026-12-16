# Fewer pair tests and a converse for fixed schedules

The [construction](DESIGN.md) uses disjoint complete bipartite groups at the validation layer and two shared bridge arrays. This reuses individual endpoint columns across many equations. The earlier [private-block bound](../g30/LOWER.md) no longer applies to a single pair whose pattern has a match. Here the essential question is whether those matched pairs contain a cycle with a nonzero alternating tag vector.

## Model and claim

Fix the shared pool data. Let S* be the set of all possible raw shared sums, with no restriction on multiplicity. The graph of allowed **endpoint-address pairs** is bipartite with H distinct edges. It may depend on the shared data and the endpoint occupancy bits, but is chosen independently of the actual endpoint values and the targets. Use independent uniform group points at the endpoint occurrences, and independent uniform targets, rejecting zeros and duplicates. Any of the a≤4 possible signed tags may be requested on any permitted edge. The subsequent search and choice of matches may be arbitrary, including access to the entire raw population on every permitted pair. Keep separate occurrence columns even on physical coincidences.

Put Δ=|S*|/r. Conditional on the shared data and schedule, for a² H Δ²<1,

    Pr[g>0] ≤ (1+O(1/r)) Σ_{j≥1} (a² H Δ²)^j.                         (1)

Here probability includes the targets. The upper theorem works for any fixed admissible targets. The lower bound is for the stated random-target experiment and has a different quantifier.

## Why only some cycles matter

Form the multigraph of all available rows, keeping one edge per actual row, even for repeated pairs. Negate the right endpoint columns. The endpoint submatrix becomes an oriented incidence matrix. The kernel on row multipliers is spanned by the alternating simple cycles including length two for parallel edges. To see this, choose a spanning forest and subtract the fundamental cycle of each chord to cancel its multiplier. No nonzero flow can remain on a forest by leaf elimination.

A useful dependency cancels the endpoint columns in particular. A nonzero projected tag vector therefore requires at least one simple cycle whose alternating sum of signed tags is nonzero over F_r. A cycle of two copies of the same indexed tag cannot supply it. A nonzero cycle vector alone is insufficient because there are still the shared columns.

Fix such a cycle of length 2j and one tag choice on each edge. Prior to rejecting targets, the 2j required residuals

    σ_e T_{i(e)} − x_left(e) − y_right(e)

are independent uniform group elements. As forms in the endpoints alone their only linear dependency up to scale is the alternating one. The additional tag variables kill this dependency exactly when its tag vector is nonzero. Thus the map is surjective, also for parallel edges with different tags. The probability all residuals lie in S* is Δ^(2j). This bound does not multiply by choices of the shared representations.

Let A be the zero-one biadjacency matrix of the schedule. A closed alternating walk of length 2j starting on the left is counted by tr((AAᵀ)^j)≤(tr(AAᵀ))^j=H^j. This covers simple cycles and, at j=1, the possibility of two rows on one pair. Multiply by a^(2j) tag choices and sum. Conditioning only now on admissible targets proves (1).

## Implications and escape

In the design, |S*|≤1.1M₀ on the shared size event. For 1≤k=m−2 and A₀=r^(1/(k+1)), any such schedule using o((A₀/t)²) pairs fails with high probability. The construction uses Θ(A₀²). At fixed m with t=128(k+1) this is a tight order bound for fixed schedules. If t grows, the gap in pair counts is O(t²). The schedule uses a fraction O(1/t²) of the pairs of its validation arrays, and each pair may need up to t separate shared-pool checks.

There is also a list-size implication. With at most V actual occurrences, |S*|≤V^k and H≤V² for any such schedule using k shared positions. Thus for V=o(r^(1/(k+1))) the right side tends to zero. This extends to an expected occurrence count o(r^(1/(k+1))) by Markov, provided the cap event is measurable from the shared data and the endpoint counts. At fixed m the sufficient order **Θ_m(r^(1/(m−1)))** is consequently sharp for high-probability success in this model. This does not identify a constant threshold or prove that every smaller constant gives vanishing success. The same argument does not require all labels of the unknown columns to become unique.

An algorithm that computes a compact joint membership index for the actual endpoint values and then selects pairs using that index need not give a fixed schedule of the number of pairs ultimately returned. For example, exhaustive enumeration of S* followed by grouping endpoints by residual can identify all fruitful edges before requesting their first representatives. It pays for the shared table and for finding the matches. A genuine subquadratic advance in this direction would have to price both operations, including the cost of ruling out blanks. Bound (1) does not charge symbolic joint decisions, known correlations of endpoint samples, identification of physical endpoint columns, or runtime of an arbitrary adaptive algorithm.
