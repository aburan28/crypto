# Which shift equations survive?

Use the [pool and digit model](THEOREM.md). A row of sign σ and tag i may be written with its unsigned point sum equal to σT_i. On a solution Mc=Hz its unsigned label sum is σz_i. Write α for an anchor occurrence, f_α(s) for its unmerged label at shift s, and c_α=f_α(0). Work first with unmerged occurrences, retaining every witness. Conditions for the merged case appear below.

## Linear shift labels without known anchor indices

Call an unshifted row on tag 1 separated if for any two different entries A,B the difference A−B is outside (S_D−S_D)G. Consequently every choice of allowed shifts on this row still gives distinct physical points. Use a positive row. The [completion argument](FLOW.md) supplies at least one such row through every anchor occurrence, with high probability.

Write h_α(s)=f_α(s)−c_α. Whenever the m shifts sum to zero as integers, the shifted version of this row is available, giving Σh_α(s_α)=0. Shifts s,−s on a pair show h_α(s)=−h_β(−s). Comparing two entries through a third, possible since m≥3, shows all h on this row agree and the common function is odd. Shifts x,y,−(x+y) on three slots now give

    h(x+y)=h(x)+h(y)      whenever x,y,x+y are in S_D.              (1)

The progression 0,1,…,D therefore has labels s h(1). For each k the progression aD^k extends the preceding one since D·D^(k−1)=D^k. Adding e=±1 and using oddness proves

    f_α(s)=c_α+s λ_α,               λ_α=f_α(1)−c_α.                 (2)

The formula applies to every anchor covered by a separated row, even when different rows are used for different anchors. This use of overlapping digit positions is essential. A union of unrelated directions can leave several independent slopes.

For any separated m-tuple with integer residual d, |d|<R=D^m, satisfying Σ A_j=σT_i−dG, express d as a signed radix expansion with one digit a_k D^k per position, all |a_k|≤D−1. The shifted row is legal and remains legal if one digit increases by one and another decreases by one. The extra e choices were included for exactly this comparison. Subtracting the two evaluations using (2) forces all λ on the tuple to coincide. With this common value λ the row yields

    Σ c_α = σ z_i − d λ.                                           (3)

A connected graph of such tuples has the same λ throughout because adjacent vertices share an anchor occurrence, even if they place different shifts on that occurrence. This is a local statement for one graph. No global slope is assumed at this stage.

## A compressed row system and exact lifting

Let n count all anchor occurrences. Replace each word vector e_(α,s) by the vector with entries (1,s) in the two coordinates for α and zero elsewhere. Denote the resulting word-by-2n matrix by J. Separate shifts 0,1 make J injective on label parameters. If M₀ is the unmerged word incidence, put B=M₀J. On the separated coverage event, (2) gives

    {z : M₀ f=Hz for some f} = {z : B θ=Hz for some θ}.

This equivalence covers every allowed row, including rows outside the auxiliary proof. One direction uses coverage, the other simply evaluates Jθ. In particular if n>0 the full-rank conclusion for M₀ implies rank B=2n. The many dependencies within the shift comparisons have zero tag projection by themselves.

Merely retaining the sum of coefficients on each anchor drops the slope columns. A useful point dependence on **unmerged** words necessarily gives an anchor dependence with the same tag projection by summing cancellations across shifts. The converse can fail because a surviving slope term may be nonzero. Even cancellation on both columns of B still requires a lift to cancel actual point columns. Here is an explicit bound.

For any s the vector

    e_(α,s) − (1−s)e_(α,0) − s e_(α,1)

is in the span of within-tag differences supported on O_m(log(2D)) genuine rows. To see this, read the derivation of (1) as linear combinations of available rows minus the reference row. Each transfer, oddness or addition identity costs O_m(1) rows. To express a multiple a of a fixed D^k use its binary prefixes, with doubling and addition of the unit D^k. Each prefix and its intermediate double are between zero and D in absolute digit value. Obtain the units themselves by multiplying the previous unit by D in the same way, then handle signs and e. Reuse previously obtained linear identities by scaling their coefficients, so a doubling does not duplicate the support. This gives the claimed logarithmic row bound. All the additional rows have zero combined tag image.

Take a minimum useful circuit in B. It has at most 2n+1 rows by [minimality](../g24/LOWER.md). Replace every term in the corresponding combination of M₀ by the two basic shifts and its residual vector above. The two basic shifts cancel exactly by Bᵀu=0. Subtract the certified residuals. This gives a useful dependency of O_m(n log(2D)) actual rows. It is a support bound. Its acquisition, including the separated reference rows, is [priced separately](COSTS.md). Conversely the [universal direction count](../g24/LOWER.md) gives Ω_m(log r) support for random targets even after seeing the entire merged list. At logarithmic support, Ω_m(log r) point columns must occur at least three times in a useful circuit with these signed coefficients.

## Coincident points

Identifying words that represent the same point restricts the space of permitted evaluations. A useful unmerged dependence remains useful because summing the word cancellations cancels each merged column. If identical formal rows inside a tag are coalesced, add their multipliers. Their tag projection is unchanged. The true labels, and the constant labels for positive rows, survive all identifications. Consequently once the unmerged evaluation space is exactly the unavoidable one, the merged projection has the same dimension. Full column rank also survives, since a label on distinct points embeds injectively into word labels.

Away from the theorem event, a merged dependence can exist even when none exists before merging. Under separated coverage the exact compressed test for merged labels appends one equation

    (J_(α,s) − J_(β,t)) θ = 0

per needed equality of words, with zero tag row. A spanning tree suffices per class. A dependency using equality rows lifts by the same residual argument, with those equalities disappearing on physical columns. Without coverage use direct word equalities on M₀. The [finite checks](algebra25.py) exhibit the failure of dropping the slope columns or ignoring merging.
