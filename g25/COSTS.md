# Membership, output and work per usable projection

Use the [theorem parameters](THEOREM.md), fixed m≥3, b=ceil(log₂ r) comparable to the bit length of the prime field, and a full prime-order group. Write U=KN, H=|S_D| and L=UH. The bound here is on an acquisition procedure with all costs charged from a cold start. The graph proof uses no algorithm for testing which points have good blocks. Neither block goodness nor unobserved group indices are supplied to the procedure.

## Seed and list

Pick an O(b)-bit prime P>2p with P=Θ(r) by prime sampling and primality tests in expected polynomial bit work. Compute integer thresholds by powering and comparison. Sample the K=O_m(b³) independent pairs of slope and offset by rejection at O(Kb) expected random bits and O(Kb) bits of storage. A lookup needs only the pool number. Membership of an anchor in a specified pool checks its canonical point equation and the affine image of its original compressed word, including the infinity code. This is polynomial bit work. Membership of a word also checks the shift and its addition to the anchor. A physical point alone does not give a unique word. A direct existential test on a supplied point may loop over K H possibilities, subtract the proposed shift and check the corresponding pool. The implicit predicate uses the word as a witness.

To materialize, invert each accepted image in each pool. Check the range of the resulting code and recover the indicated curve point, including parity and possible infinity. Use a finite-field square root algorithm with expected polynomial bit cost. There are Kw=O(U) candidates. Form all H shifts per retained occurrence, decode words by actual group addition and index by physical point. Up to polynomial factors in b this needs O_m(L) work and O_m(Lb) bits after capping the anchor count. Sorting retains every preimage. No arbitrary point permutation or full group table is needed.

## Bit edges and degree

A word witness specifies a pool, an anchor, k,a,e with s=aD^k+e and the shifted point. Choose a unique description by the least valid (k,e) in a fixed order. For a given s it suffices to check 3m choices by divisibility, range and exact quotient, so a local test on the digit address can enforce this rule. Sort by pool addresses, enforce their distinctness and compare actual point codes to reject repetitions. The sign is common to all m entries. The number of free witness bits for one tag is O_m(mb). Gate extensions are excluded from output multiplicity by pinning just the witness fields.

Use the [G23 sliced table checks](../g23/COSTS.md) for K entries of O(b) bits. Supply each lookup in slices of width floor(√b) with the O_m(log b) address bits copied by equality trees. Include the variable-input modular affine evaluation and cutoff. Use the arithmetic encodings of [Akshima et al., Corollary 1 and the elliptic curve predicate](https://opencryptology.org/2026/3187.pdf) for point validity, field products and all branches of group addition. These have O(b) edges per constant number of operations and degree O(b^(3/4)). The known shift is evaluated separately.

* For log D=O(b^(9/10)), a local vertex can receive the whole digit address and a slice of the required canonical shift point of width ceil(b^(9/10)). Recompute that point with binary group arithmetic inside the polynomial-time local entry routine. Verify the slice, sign and canonical digit description. Replicate the address across O(b^(1/10)) slices. This is O(b) incidences per shift and degree O_m(b^(9/10)). Include point addition, the signed sum and the tag equality. For fixed m pairwise comparisons cost O(m²b)=O_m(mb) edges. Copy trees and bipartite subdivision cost only constant factors. Taking s₀ a sufficiently large multiple of mb gives O_m(mb) Boolean edges, degree ≤ceil(s₀^(9/10)), polynomial description and local work. No table of D shift points is stored in the predicate.
* For a fixed positive digit exponent, use [G7's split address construction](../cycle2/G7.md). Canonicalization across overlapping digits can avoid any large-arity vertex. For D≥4 use sign and magnitude of the complete integer shift as a b+O_m(1) bit word. One may alternatively choose D a power of two within a factor two of the size bound and implement candidate digit equalities by shifts and small additions. For arbitrary D, check the 3m possible equalities s=a′D^k+e with range restrictions by arithmetic relations. To certify a failed divisibility or range test use Euclidean quotient and remainder for s−e, with 0≤remainder<D^k. Fit all products and sums without wrap in a prime field of O_m(b) bits, enforce signed bounds by bit comparisons, and choose the first legal pair. This takes O_m(b) edges by the same constant-size arithmetic encoding. For point evaluation split the digit magnitude into O(b^(1/19)) chunks of width ceil(b^(18/19)). Each chunk with its sign and k emits a whole place-value point checked by slices of width ceil(b^(18/19)). Add those points and eG. This has O_m(b^(20/19)) edges and degree O_m(b^(18/19)), fitting s₀ a large multiple of b^(20/19). This gives an upper bound only.

Under the [Boolean tensor contraction theorem, source lines 21–43](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43), precision one greater than the number of bit edges and truncation length one suffice for nonemptiness. Each decision takes

    W = poly_m(b) 2^O_m(s₀/√log s₀)

bit work and polynomial workspace. The arithmetic and contractor estimates are used as stated. The rank proof needs neither running-time claim.

## Trial, caps and verification

Generate q target points using independent uniform pairs of coefficients on the two public points, at O(qb) expected random bits and group steps. With

    x=q f binom(K,m) N^m H^m/r,

the [output calculation](COUNTS.md) bounds expected witness count by x, including same-point words and distinct digit assignments before deduplication. Abort on exceeding n₀=ceil(2U) anchor occurrences, costing ≤1/U probability by variance. Cap emitted words at k₀=ceil(16x), costing ≤1/16 probability by Markov. Probe for one excess output. Empty tags and failed seeds are charged. A depth-first prefix enumeration uses O_m(q+mb(k₀+1)) pinned decisions on all tags, including the overflow test. The bounds below also allow a deliberately explicit scan even if the implicit witness checker is available.

For the reduced rank procedure, store the anchor dictionary, including pool numbers, and a separated unshifted positive reference row for each participating anchor. Find these references while enumerating the rows for tag 1. Separation is testable by looking up each point difference in the precomputed set (S_D−S_D)G. Constructing and sorting it costs O_m(H² poly(b)) work and O_m(H² b) bits. Here H²=O_m(N) because D²≤r^((m−2)/(m(m−1))) and N≥r^(1/(m−1)). Any missing reference can abort the trial. The theorem bounds that failure by o(1), even if the anchor dictionary was explicitly materialized first.

Stream the matrix with two columns per occurrence from [the lifting argument](LIFT.md). Dense elimination with tag projection costs O_m(k₀(n₀+q)²) field operations and O_m((n₀+q)²) field words, storing basis expansions on selected rows and a candidate certificate. It is enough to find a useful dependence before merging. Keep the original tuples of the basis and the dependent row. A stream without compressed columns can instead pay O_m(k₀(L+q)²) field operations. Neither procedure asserts that it finds the minimum support.

Use the reference rows to expand the reduced dependency to d=O_m(n₀ log(2D)) actual rows. Check every pool, digit, addition, point distinctness condition, sign and tag equation. Sum coefficients on the actual point columns, recheck the projected direction and target coefficients, test the scalar denominator and inversion, and verify the final public equality. Sorting or indexing and lifting fit in O_m((d+n₀) poly(b)) bit work, including O_m(db+qb) group steps for rechecking. Store O_m((d+n₀)b) additional bits or charge replay. If the certificate or its lift fails, abort.

Conditional on the target points, the second coefficients of the independently sampled labels are uniform independent. Selection by public points and seeds preserves a denominator success probability 1−1/r for a nonzero projection as in [G22](../g22/COSTS.md). The trial therefore has verified success at least (15/16−o(1))(1−1/r). Independent retries cost setup plus unconditional mean trial work divided by this probability. In particular, suppressing polynomial factors in b at fixed m, cold bounds with implicit witness enumeration are

    work     O_m((1+x) W + (1+x)(1+U)²),
    bits     O_m((1+U)² b + U b log(2D) + Kb + poly_m(b)).

A separate explicit upper construction materializes the lists and splits m distinct pools into two halves for each choice of pool set. Sorting and joining costs O_m(L^ceil(m/2) poly_m(b)) bit work and comparable storage up to bit factors, plus output and rank. Before joining, impose distinctness of the actual point words across halves using the [first-differing-bit choices](../g23/COSTS.md). There are only polynomially many pool sets and bit choices at fixed m. This avoids an unpriced number of rejected coincidences.

## Comparison and limitation

At the theorem size, for fixed m,

    L = Θ_m(b⁹ r^(2/m)/D),       x = Θ_m(b^(9m) r/D^m).

Even at the largest allowed D the output exponent in r is m/(2(m−1))>1/2. With the short digit and linear-edge predicate, x=r^(1−o(1)). The [concentration estimate](COUNTS.md) makes this an actual all-output obstacle on typical trials, including after merging. It is no lower bound on an early stop or a different selection policy. The finite constants are substantial. At the largest radix allowed at b=256 the simple envelope in [the size check](flow25.txt) exceeds even the old bare power for the examples shown.

The [G24 arithmetic code](../g24/COSTS.md) exposed the full point index. These anchors use ordinary point words and leave their group labels unknown, so a single decomposition need not give a useful dependence. [Amadori, Pintore and Sala, sections 3.1–3.2](https://iris.unitn.it/retrieve/handle/11572/202653/186850/Amadori%2C%20Pintore%2C%20Sala%20-%20On%20DLP%20for%20prime-field%20EC%20%28rev%29.pdf) instead start from points with known labels. The distinction concerns what one relation gives and what it costs to find that relation. No improved time over [the published prime-field comparison, Corollary 2](https://opencryptology.org/2026/3187.pdf), or new sub-square-root end-to-end bound, follows here.
