# Precomputation protocol for the full-family estimate

Follow-up to [#7939](https://github.com/isogeny-labs/crypto/blob/393ffd52be872b8430b682c1fa319bbc8f45e33c/research/quartic_rotations_20261212/README.md). Deterministic exact native Rust, with overflow checks and warnings denied. No runtime comparisons, fits or random sampling. These finite checks concern the algebra and accounting around the proof. They cannot prove generation of an infinite subgroup, comparison theorems or the asserted cohomology weights. [pcc:unverified]

## Seven finite branch points

Implement the six adjacent braid generators on a symplectic chain of length six by integral transvections. Independently use unreduced Burau blocks at minus one, restricting to the span of the six consecutive sums of coordinate vectors. Check intertwining, preservation of the alternating pairing and the braid relations. For every consecutive cluster of size two through seven, take the full twist and its square. Check the predicted rank of the deviation from identity for odd and even sizes, including the full center and the two-puncture case. Require a failure of trivial action for odd twists before squaring and for even twists after squaring. Compute ranks independently modulo 101 as well as by an exact characteristic-zero calculation.

For all odd subsets of sizes three, five and seven, form the pairwise linking vectors of squared twists on seven strands. Compute their rank over the rationals and modulo 101, both before and after quotient by the full central twist. Compare with the rank using just the seven-point subset and with reduction modulo two. This is a trivial-coefficient check only.

## Accounting for rational branch orbits

For fields of size three, five and seven enumerate all monic squarefree polynomials of degrees eight and seven. The second case also includes the branch at infinity. Record counts by degree partition of the projective branch divisor. Compare with independent cycle counts on eight labels and counts of points of exact degree from Möbius inversion. Use every permutation, test every partition including empty cells and compare the total to the difference of the eighth and sixth powers, deriving the projective total directly from the affine squarefree counts. Require a discrepancy when using only the identity ordering. The small fields test combinatorial identities independently of the large-characteristic assumptions.

## Powers and prime sets

Check the conservative parameters $\alpha=3/50$, $\beta=949/1000$, $\eta=1/10000$ against the old moment and the split at $1/28$ using an unweighted saving of $1/11$. Check the strengthened parameters $\alpha=11/100$, $\beta=89/100$, $\eta=1/10000$, Hölder exponent $11/4$ and excess $23/100$. Include the trace singularities, lattice errors, hit costs, two-center scale constraints, prime separation, angular slope, error balance and shell division. Require the previous fixed-trace estimate to be insufficient at the new tiny-mass cutoff, and the old square-root error to overspend at the new product scale.

Use ten increasing dyadic indices summing to $J$. For the first nine use centers $(91,93,95,97,99,101,103,105,107)J/1000$ with half-width $J/10000$. The last completes the sum. Check $J=10000,20000$ by enumeration and product counts. Verify the strict upper exponent against both prime lists and the lower separation from the auxiliary band after a divisor and a flag charge. Include a negative control using only nine equal-size factors at the short cutoff.

Freeze this document by hash and commit before enumeration. Require a clean eleven-directory native replay including #7939 and its predecessors.
