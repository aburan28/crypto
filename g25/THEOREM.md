# A shifted list below the single-graph size

These are local mathematical results pending independent review. Fix m≥3 and a cyclic group of odd prime order r with public generator G. Use b=ceil(log₂ r). The group may be the full prime-order group of a curve over a prime field of comparable size. For analysis only, identify a point with its coordinate in F_r relative to G. Use any prescribed injective code in [0,P) for a prime P=Θ(r). The cheap input on an ordinary curve uses 2x plus the parity of the ordinate, with 2p for infinity and P>2p. No assignment of indices to the codes is sampled or given to the acquisition procedure.

Take the following parameters. The integer D is a radix, and R counts the available nonnegative digit sums.

    2 ≤ D ≤ r^((m−2)/(2m(m−1))),        R = D^m,
    N₀ = b⁶ (r/R)^(2/m),                w = ceil(P N₀/r),
    ρ = w/P,                            N = rρ.

For all large r these are legitimate hash thresholds with N₀≤N<N₀+1. In particular N≥b⁶ r^(1/(m−1)). One **pool** uses a fresh uniform affine permutation of the original codes modulo P and retains the points whose images are below w. The permutation has an independent nonzero slope and unrestricted offset. Each pool samples the entire domain. A pool number is a color used once per row. It plays a different role from the low-bit bucket in G23.

Use t=ceil(6 log₂ r) independent blocks. Each consists of m−1 representation pools and E more independent pools, where E is the edge count of the [G23 auxiliary graph](../g23/GRAPH.md) with b² stars per side before deletion. In particular

    V=(2b²−1)(m+1),       B=m(m−1),       E=(mV−B)/2,
    K=t(E+m−1)=O_m(b³).

Only these counts enter the sampler. The graph itself is absent from the predicate and needs no computational search. All K seeds are independent.

For each anchor occurrence α=(pool,A) make the words (α,s) for

    S_D = { a D^k + e : 0≤k<m, −D≤a≤D, −1≤e≤1 }.

Take this as a set of integers, with a canonical description for overlaps. A word represents the point A+sG. Write H_D=|S_D|=Θ_m(D). For large r the shifts are distinct modulo r as integers since R=o(r). The expected total number of words is L=KN H_D. The number of distinct physical points is at most this in expectation. We explicitly allow duplicate points from different anchors or pools.

For each tag allow one word per chosen pool in m distinct pools, with m distinct physical points. Use every such assignment up to permutation, with

* three tags and all positive coefficients, or
* two tags and both the all-positive and all-negative coefficient vectors.

Every row has all coefficients equal to a sign σ. Its sum must equal the indicated target. Fix distinct nonzero target values in advance. The conclusions below are uniform in these values. Fresh independent uniform tags cost O_m(1/r) exceptional probability.

## Result

With probability tending to one, every label assignment on the **unmerged words** whose signed sums are constant within each tag is affine in the physical point on every word. The slope is common to the whole list. In the two-tag case the intercept must be zero. These statements remain true after identifying equal physical points. In particular all tags occur. With M the actual row-by-column matrix, H the row-by-tag indicators, Δ the within-tag differences, X the column coordinates and T the target coordinates, the exact statements in F_r are

    Y={z : Mc=Hz for some c},
    Y=span{T},    ker Δ=span{X}                 for the signed family,
    Y=span{T,1},  ker Δ=span{X,1}               for the positive family,
    ker M=0,      dim Hᵀ ker Mᵀ=q−dim Y=1       for both.

Thus there are no invisible columns or other invisible directions at the sufficient size. A missing tag would put a free unit coordinate in Y, impossible here. The conclusions use the true point equations and, for the positive family, constant evaluation m. The dimensions follow by [the projection identity](../g22/RANK.md). The projection can be certified with O_m(KN log(2D)) actual rows with high probability by [compression and lifting](LIFT.md).

The proof has two ingredients.

1. [Local shift comparisons](LIFT.md) make the labels linear in each anchor's shift. A row with some extra shift choices makes its participating slopes equal.
2. [A graph with adjustable row sums](FLOW.md) enforces almost all ambient sum tests on a common function, before candidate labels are chosen. The graph is connected. Its signed shifts sum to zero, so their common unknown slope cancels. Independent blocks then extend the conclusion to every word. This part uses only the affine pair law.

## Two size consequences

* For D=2^floor(b^(9/10)), a legitimate choice for all sufficiently large r, L=Θ_m(b⁹ r^(2/m)/D)=o(r^(2/m)). The [predicate](COSTS.md) uses O_m(mb) bit edges, polynomial descriptions and local cost, and degree at most ceil(s^(9/10)) for s a sufficiently large multiple of mb. This is a subpower improvement to list size.
* For D=floor(r^((m−2)/(2m(m−1)))), the bound is L=Θ_m(b⁹ r^(1/m+1/(2(m−1)))). Its exponent is strictly less than 2/m. The available general digit verifier then uses O_m(b^(20/19)) edges. The result does not establish a fixed exponent gain while retaining the linear edge bound.

The total number of anchor occurrences is within a constant factor of KN with high probability. Each pool has variance at most N by the pair law and the pools are independent. Moreover the expected number of colliding pairs of distinct words is O_m((KN H_D)²/r). For a fixed point difference there are at most r ordered pairs of anchors. Distinct anchors within a pool have joint retention probability ≤ρ², and across pools even the same point has probability ρ². Different shifts of the same occurrence never collide. Thus the distinct-point count is also (1+o(1))L in probability since L=o(r), though many pairs can collide. The rank proof needs no bound on the probability of **zero** collisions.

The scale S=(r/F)^(1/(m−1)) from [G22](../g22/README.md) still lies below these sufficient total sizes. The arity is fixed, the sign choices are specific, and all costs include access to decompositions. The original known-label APS question and the time comparison are discussed in [the ledger](COSTS.md).
