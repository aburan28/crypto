# Frozen protocol for the repeated-prime diagonal

Reference [#7949](https://github.com/isogeny-labs/crypto/blob/b8189f1a94029dfab28a5b3ae5511204334f063f/research/quartic_faces_20261212/README.md). Commit this protocol and hash before numerical measurements. Use deterministic synthetic inputs and exact integers in Rust with overflow checks and warnings denied. No random search, timings or fitted slopes. [pcc:unverified]

## Stable trees

Enumerate all labelled eight-leaf trees from compatible splits, rooting at leaf eight. Independently compute by enumerating unlabelled internal adjacency on numbered vertices and distributing the eight marks with multinomial weights. Compare all counts through dimension one by dimension, number of even edges and two-edge type. Verify that two even edges in dimension one leave a four-odd-flag component. At dimension two separate adjacent and disjoint even edges. Check the numbers of singletons available for point motion and distinguish moving at an end from moving in the middle. For every choice of three even edges check the number of mark-free regions after smoothing the other edges. Reject a universal independence assumption on the three directions.

## Actions and curves

At primes three and five enumerate projective lines in dimension six and count joint orbits by graph traversal. Also test ordered pairs of lines at three. Compare with Burnside sums computed by matrix elimination for three diagonal square directions, a full symmetric two-plane, and the point-motion group from two old directions and a difference of transvections. Check the two-old-direction control. Verify the difference of twists on an integral chain against the braid action on two consecutive pairs. Check the failure of a third saving when the motion is omitted.

Use explicit transitive permutation covers at odd moduli 3, 5, 7 and 11. Compute genera by cycle counts and independently by a lifted cell count. Test spheres with three cusps and two involutions, and four cusps of orders dividing two including examples of genera zero and one. Include a higher-genus control when the ramification restriction is dropped. These are synthetic checks of the curve argument only.

## Sieve and angular budget

Verify the local repeated-prime cost and gcd average by ordered triples from the first eight primes above five, independently using divisor sums. Check the new angular powers by exact rational arithmetic, including the flat-torus moment, the narrow strips, the three neighborhood terms and dyadic tails. For orders two through 32 verify the cubed kernel bandwidth and normalization by integer convolution against a separate polynomial construction. Include the failure of the old tail estimate to guarantee the stronger mean.

Check the unweighted power 3/22 with fourteen primary factors (inner half-width 1/10000, outer powers 0.069 and 0.073). Check the separate split at 1/120 using #7949, and the stronger split at 2/231 using mean 21/10, angular cost 21/5, slope 63/80, shell threshold 18/125, tiny cutoff 173/200, short hit 1/10000, box lower power 0.41. Require positive slack on both prime lists, the lattice and box estimates, incidence and truncated shells. Include failures for thirteen factors, the former repeated-prime cost, and the old formal box threshold.

Require clean native replay of all fourteen packages including #7949. Finite controls do not establish the cohomology, weights or asymptotic estimates.
