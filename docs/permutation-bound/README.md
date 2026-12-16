# At most seven rows in a three-letter rank gap

For words of any positive length m on three distinct letters in a finite abelian group, take one multiplicity row per orbit of coordinate permutations at each prescribed sum. A profile is the multiset obtained by sorting each row separately. Ranks below are rational ranks with letter order fixed.

**Theorem.** If two sums have equal profiles but different ranks, their common row count k satisfies 3 ≤ k ≤ 7. If the collinear fiber has a constant coordinate, k ≤ 5.

This extends the lattice argument of #8157. That PR separately excludes lengths through 48. Here there is no upper bound on length or group order.

## A directional width bound

Project rows to the first two counts. After translating one letter to zero, the fibers are cosets of the kernel lattice L of the sum map cut by the nonnegative triangle of mass m. Write N for the lattice index. Since the row sum is positive, rank is one plus affine dimension for nonempty fibers. A gap therefore requires k ≥ 3, with one fiber collinear and the other spanning the plane.

The collinear rows are consecutive steps along the shortest lattice vector on their line, by convexity. Orient and rename coordinates so the step is w = (p,q,−s), with 0 ≤ p ≤ q and s = p+q. Write the initial row as (x,y,(k−1)s+t) with x,y,t nonnegative. Let f(z) = p z₂ − q z₁. The primitive lattice step extends to a basis of L, so f(L) consists of multiples of N and every such multiple occurs.

The triangle of rows z for which z+w is also nonnegative has third count at least s. Its f-range is [−q(m−s), p(m−s)]. Every level in this interval congruent to the initial level modulo N contains a point of the collinear fiber. Indeed, the slice in the original triangle contains a closed segment from z to z+w, and lattice points of that coset on the line are spaced by w. Only the initial level can occur. The previous level must lie strictly below the interval, giving

    N > q(m−s) + py − qx = (k−2)qs + sy + qt ≥ (k−2)qs.

The asymmetry matters when p is small.

## Five possible labels

Match rows by shape. Label index i by any permutation P carrying the i-th row to its match. Identity is excluded because the targets differ. Write D(P) for the absolute determinant of w and Pw projected to the first two coordinates. If D vanishes, Pw = ±w by preservation of length. A single match then carries the entire progression into the second fiber, exhausting its k rows on a line, impossible.

If P repeats d indices apart, dPw lies in L, hence N divides dD(P). Direct substitution gives the following values.

| Label | D |
| --- | --- |
| Swap 1 and 2 | (q−p)s |
| Swap 1 and 3 | q(s+p) |
| Swap 2 and 3 | p(s+q) |
| Either three-cycle | p²+pq+q² |

The maximum is q(s+p) ≤ 3qs/2. Indeed it exceeds the cycle value by p(q−p), and the cycle value exceeds the third swap value by q(q−p). The first swap gives at most qs.

## Why eight is impossible

Assume k ≥ 8. Then N > 6qs, so no label can repeat within four steps. Every five consecutive positions use all five labels once. In particular p cannot be zero or equal to q, since either endpoint removes a label with zero determinant.

In the first eight positions, labels 0, 1 and 2 (indexed by their first position) repeat at positions 5, 6 and 7. Each of these distinct labels satisfies N dividing 5D and 0 < 5D ≤ 15qs/2 < 2N. Hence all three have exactly the same value D = N/5 > 6qs/5. The first swap is too small, and the remaining three determinant values are strictly ordered for 0 < p < q, with only the cycle value repeated. This contradiction proves the bound.

When p = 0, all four usable labels have D = qs. Repeats require d > k−2, so the first k−1 positions are distinct. Therefore k ≤ 5.

## What remains

Combining this with #8157 leaves lengths at least 49, k in {3,4,5,6,7}, and p positive for k ≥ 6. For every repeated label the exact divisibility N dividing dD and the strict directional bound above still apply. These are necessary conditions. Existence of a gap remains unresolved.

## Independent checks

Compile and run in this directory.

    g++ -std=c++17 -O2 -Wall -Wextra -pedantic check.cpp -o /tmp/perm-check
    /tmp/perm-check

The checker enumerates all permitted eight-position label strings, verifies the three forced repeats for all 120, and confirms that four labels give none. It generates coordinate permutations directly and compares determinant multisets and bounds for all 66,048 pairs with 1 ≤ s ≤ 512 and 0 ≤ 2p ≤ s. The symbolic proof covers larger steps.
