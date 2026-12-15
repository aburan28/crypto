# What can be inferred without the grouping record?

There is a quantitative distinction between generating a correlated schedule and discovering one in independent arrays. Ignore the choice of shared pools for now. Use the [validation draw](DESIGN.md) for L blocks with a fixed sequence of signed sums. Place the blocks into m arrays of W occupied singleton positions, one array for each role. Use an independent uniform injection of the L indices into each array. Fill all other positions independently. Include all attempts, before any rejection. Compare with mW independent uniform occupied positions.

Random slopes conditional on the point and independent unsuccessful draws can be attached by the same conditional rule on both sides. They do not change the distance. Hide the injections. The observation ends **before** creating joins, selecting blocks, or reporting any rows. Retaining the injections costs O(mL log W) bits. Actually generating the extra decoys and shuffling the arrays costs O(mW) expected point draws and mW poly(b) bit work for the choices of W below. The main theorem needs neither decoys nor shuffling.

## Small distance for the wider construction

Under the independent law, let Z be the likelihood ratio of the planted law. Writing π for the injections,

    Z = E_π r^L 1{all L sums at π agree}.

For the second moment take two independent placements. Use a bipartite graph with L vertices on each side, one vertex per sum equation. Each position used twice is an edge, and any position used once gives a private variable. A linear dependence requires opposite coefficients across every edge and coefficient zero at any private variable. Only components with every slot shared can carry a dependence. Call these closed. A closed component has equally many vertices on both sides by regularity and exactly one dependence, even with parallel edges. Its prescribed sums on the two sides must have identical totals. Therefore the contribution of two fixed placements to E Z² is zero if any balance fails, and r^c otherwise for c closed components. The argument counts positions even when two values coincide.

For W>L expand r^c=(1+(r−1))^c over collections of distinct closed components. Expose the first placement. A component with j vertices on each side requires the same j positions in each role. Conditional on all previous required matches of disjoint sets, the probability for specified vertices is at most

    (j! / (W−L)^j)^m.

Indeed, in each role at most L−j positions have been exposed and every factor of the remaining falling factorial is at least W−L. One can drop connectivity and impose only these set matches when bounding the joint probability. Sum over ordered choices of the disjoint vertex sets and divide by the factorial of the collection size. Allowing up to binom(L,j)² choices per pair of sets gives

    E Z² ≤ exp( Σ_{j=1}^L (r−1) binom(L,j)² (j! / (W−L)^j)^m ).

Use binom(L,j)≤L^j/j! and j!≤L^(j−1). The j-th summand is at most

    r L²/(W−L)^m · (L/(W−L))^(m(j−1)).

Thus for W≥3L and rL²/(W−L)^m=o(1), total variation is at most ½√(E Z²−1)=o(1). The bound is uniform in the prescribed sums, including when their sequence is observed and drawn from the same law on both sides.

For h=2, L=O(b⁴√A). Take W=ceil(b⁸ A), still within A poly(b). Then mL/W=o(1) and rL²/W^m=O(b^(8−8m)) since r=A^(m−1). The arrays alone become asymptotically indistinguishable in total variation. Independent shared data may be appended. Consequently, with high probability even the independent arrays admit **some** assignment of block indices achieving the projection and deletion conclusion, allowing the same subsequent derived joins. This is an existence statement, by transferring the event that a suitable assignment exists. The main algorithm starts by generating and remembering a placement. This probability calculation supplies no efficient way of finding a placement in an independently supplied array.

### Recovering the original positions

For any rule returning at most K proposed placements after seeing the arrays, even with unlimited computation, the chance of including the **actual** planting in its list is at most

    min(1, K r^L / (W)_L^m),

where (W)_L is a falling factorial. Indeed, average over the (W)_L^m equiprobable placements. For each, change measure to independent cells, multiplying the event of proposing it by at most r^L. At each array sum the list sizes. This also holds with independent randomness. With the h=2 padded array sizes the bound is at most K (r/(W−L)^m)^L, exponentially small in L even for K polynomial in W. The observer might instead find a **different** valid schedule. This bound concerns identification only and cannot be used to charge the cost of finding any useful schedule.

## A separating statistic for the narrower construction

Work over odd prime order. For an observed sequence choose a most frequent prescribed value t, occurring H≥L/a times. Let X count all W^m ordered transversals of sum t. Under independence E X=ν=W^m/r and Var X≤ν because any two distinct transversals have linearly independent sum forms.

For a fixed placement the planted mean is ν+H−L/r. Every transversal other than the L planted ones has uniform sum since it omits at least one position of each block. Two distinct nonplanted transversal sums remain independent unless a combination with nonzero coefficients α,β lies in the span of the prescribed sums. Such a combination must be constant on each planted block and zero on all unused cells.

* If the supports overlap and α+β≠0, that coefficient occurs only on the overlap. The overlap would have to contain a full block, impossible for distinct choices.
* If they overlap and α+β=0, the exclusive parts have separate nonzero coefficients since r is odd. They are nonempty and each has size <m, again impossible.
* For disjoint supports the union must consist of exactly two entire planted blocks. For each unordered pair of blocks there are at most 2^m ways to split their cells between two ordered transversals.

Each exceptional covariance is at most 1/r. Thus Var X≤ν+2^m L²/r also after averaging placements, since the conditional mean is constant. If ν=o(L²) and 2^m=o(r), thresholding halfway between the means separates the laws with error o(1). The total variation tends to one. Observing the sums can be dispensed with by testing all a possible values and using the lower bound on H.

For h=1 and L≤W≤A poly(b), ν/L²≤A^−1 b^O(m), which vanishes if m² log b=o(b), including the optimizing range. The two designs therefore have very different behavior after discarding the indices. Neither conclusion makes individual addresses of a wide affine pool independent. These arrays consist of occupied singleton filters.

[Six exact small counts](plant32.txt) check the likelihood computation by comparison with direct generation. The binary fixtures concern the second moment. The odd-order separation argument uses distinct opposite coefficients.
