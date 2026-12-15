# For D=2 a sampled tuple supplies its own lift

The first two [toy panels](panel26.txt) often reached projected rank one yet failed to find unshifted references. Here is a deterministic refinement discovered in response. It uses the **same** anchors, sign and tag as each contributing sampled control, with new legal placements on those anchors. This removes reference searches altogether for D=2, for every m≥3. For general D use [the separate reference argument](ACQUIRE.md).

Put R=2^m. The shift set S_m consists of 0, ±1 and the signed powers ±2^k for 0≤k≤m with their one-unit neighbors. Every shift used by the bundle has magnitude ≤R/2+1. Fix a separated tuple with residual d, |d|<R. Write h_i(s)=e_(i,s)−e_(i,0) for the formal word differences at its i-th slot. All identities below are modulo linear combinations of genuine rows of this tuple with total multiplier zero. In particular the projected tag part does not change.

## Four or more slots

For m≥5, every integer in [−2R,2R] is the sum of m−2 elements of S_m. For m=4 the interval [−24,24] suffices and holds.

Here are finite base cases and the induction. For m=4, adding two entries of [−5,5] gives [0,10], adding [7,9] to [−5,5] gives [2,14], adding [15,17] to [−5,5] gives [10,22], and [15,17]+[7,9] gives [22,26]. Negative values follow by symmetry. For m=5, use zero or [31,33] plus the preceding interval [−26,26] to cover [0,59]. Two entries of [31,33] plus [−5,5] cover [57,71]. Passing from m to m+1, append zero or ±2^(m+1). This doubles the covered radius. The construction provides the fillers directly.

For any two distinct slots i,j and legal x,y with |x|,|y|,|x+y|≤R/2+1 and x+y∈S_m, the above intervals include d−x−y and d−y. In particular m=4 requires at most 15+9=24. Fill the other slots to make the total exactly d. Comparing (x,y) to (x+y,0) with the same fillers gives

    h_i(x)+h_j(y)=h_i(x+y).

With a separate filling, comparing (y,0) to (0,y) gives h_i(y)=h_j(y). Consequently the one-slot addition rule costs at most four rows. Build all required powers by doubling from 1 up through R/2, use oddness obtained by summing to zero, and add the one-unit perturbations. At most O(m) actual rows per contribution certify h_i(s)−s h_i(1), including negative shifts. Reusing a doubled identity changes its coefficient only.

## Three slots

Here S₃=[−5,5] ∪ ±[7,9] on the integers. For −5≤x≤4 and −7≤d≤7 there is a u such that u,u+1,d−x−u−1,d−u−1 all lie in S₃. The following finite calculation is sufficient to verify the claim, with all 150 cases also checked by [the exact test](exchange26.py).

    I = {u in S₃ with u+1 in S₃}
    for d from −7 through 7
        Y = {d−u−1 for u in I with d−u−1 in S₃}
        require [−5,4] contained in Y−S₃

Use the requested slot first. For j=x and j=0 subtract the row (j,u+1,d−j−u−1) from (j+1,u,d−j−u−1). The second-slot difference is the same in both comparisons. Their difference certifies h₁(x+1)−h₁(x)=h₁(1). Sum along the integer interval from zero to the requested shift, reversing for negative shifts. This covers every shift in every sampled bundle.

## Limits

The proof uses availability of **other** placements on this same separated control after sampling. The initial m rows alone need not span the identity. It also uses more than the existence of a radix expansion. At fixed m with D growing, at most |S|^(m−1)=O_m(D^(m−1)) residuals can be represented with a specified slot zero. There are 2D^m−1 residuals in the interval. Thus for most d every row on that tuple has zero coefficient on the unshifted word in that slot. For s outside {0,1}, its two-coordinate residual has coefficient s−1≠0 there. A lift of that identity **on this tuple alone** is then impossible on unmerged columns. This explains the need for an extra argument at larger radices.
