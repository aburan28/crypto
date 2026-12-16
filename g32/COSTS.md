# Cost from an empty state

## Inputs and point records

Take the supplied ordinary family from [G30](../g30/COSTS.md), short Weierstrass over F_p with p>3, known full prime order r comparable to p, r≠p, and a nonidentity generator. An explicit unbounded subfamily takes consecutive primes r<p with p−r≤√p and the lexicographically first nonsingular coefficient pair of trace p+1−r. Otherwise consecutive prime square roots would eventually grow in steps exceeding 1/2, contradicting divergence of the sum of reciprocal primes. These traces lie inside the Hasse bound and are prime to p eventually, giving ordinary classes by [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17). This is an input specification. The cost starts with the curve and order supplied. Their bit lengths differ by O(1).

Use [the design parameters](DESIGN.md). Sample P in a dyadic interval above max(2p,r) by rejection with deterministic primality checks as in [Akshima et al., §5.1](https://opencryptology.org/2026/3187.pdf#page=26). This costs expected polynomial bit work. Compute w as the least integer with r^(ℓ−1) w^ℓ≥P^ℓ b⁶ using polynomial bit lengths. Invert w images per shared pool. Validate the possible codes by range, square root, parity, curve and infinity checks. Sort by address and check sizes. Each endpoint draw from an occupied singleton takes P/r independent attempts in expectation. Each derived point takes polynomial bit work, including its optional singleton seed. Sampling the distinct common padding adds an expected factor at most r/(r−m). All random bits, failures, inverse maps, sorted lists, addresses and complete block descriptions cost N poly(b) expected bit operations and at most N poly(b) live bits. Failed attempts may be discarded immediately. The schedule itself uses consecutive indices. There are no bridge or decoy arrays required in this implementation.

## One exact search

Word length for one residual is

    t=ℓ ceil(log₂ w)=log₂ r + 6 log₂ b + O(ℓ+1),     ℓ=h(m−1).

Use a nonemptiness decision at the root. A negative decision ends the search. On success try zero next for t prefix tests, taking one only when zero fails. This recovers the lexicographically first raw representative including ties. Invert the returned affine images and verify them from the seeds. The known residual is a group point computed by public point arithmetic. No unknown group index is supplied.

Use the [G28 verifier](../g28/COSTS.md) independently for every prefix. For each unknown point constrain canonical coordinates, the curve and its code 2x+(y mod 2) or 2p for infinity. Use a separate infinity bit and fixed dummy coordinates. Check the affine image modulo P and the cutoff and prefix. Use complete point addition with identity, opposite, tangent including ordinate zero, and chord cases, protecting unused denominators. Check the final point against the residual. A fixed number of b+O(1) bit arithmetic constraints per slot, including range and conversion tests, uses O(b) Boolean edges and O(b^(3/4)) degree by [Corollary 1](https://opencryptology.org/2026/3187.pdf#page=12) and [§5.3](https://opencryptology.org/2026/3187.pdf#page=27). Routing, copies and prefix gating have linear edge overhead. All list membership tests use the ℓ specific seeds. There is no embedded table of successful indices or group sums.

Subdivide edges for bipartiteness. For s a sufficiently large absolute multiple of ℓ b the verifier has O(s) edges and vertices, degree at most ceil(s^0.9), polynomial description length ℒ in s, and polynomial construction and local-entry work. Use indicator tensors with truncation length one. With E Boolean edges, E+1 bits of precision suffice for the count over ≤2^E assignments, including hidden extensions. Its nonzero test needs no uniqueness or division by multiplicities. Applying the [Boolean contraction theorem, lines 21–43](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43) as stated gives the following **conditional** bit bounds, including rebuilding the network.

    Q_ℓ = poly(s+ℒ) 2^O(s/√log s) work per decision,
    poly(s+ℒ) live bits.

The estimate charges internal probes as part of the bit work. Even exact prefix counting need not identify which representation will survive physical checks. Those happen after recovery. No contractor was run in the finite tests.

## First row through verification

A valid validation row alone costs expected poly(b) before building shared lists. A useful test of the design is the first complete block. The chance that a fresh attempted block is invalid is at most 2m/b²+binom(m,2)/r on good shared data, by the [coverage estimates](PROOF.md). Restarting from scratch after one failed attempt costs at most poly(b)(N+Q_ℓ) in expectation through a first complete block. Within the full trial the m searches per attempted block cost at most m(1+t) decisions. Stop or count missing answers and discard blocks with invalid first matches. There is no assumption that successful blocks come first. A fixed budget of B raw matches as in [the expansion note](LIFT.md) changes the decision bound to O(m(1+Bt)). The capped prefix rule includes blanks, ties, backtracking, and invalid raw attempts. Explicitly expanding all tuples could already cost about N^ℓ≈r b⁶ on average.

Over L blocks this costs N poly(b) decisions and at most N poly(b) explicit records and nonzeros. Emit and index the original rows and compute the reduced rows and expansion multipliers by elementary operations per block. Use the [sparse consistency method](SOLVE.md) for at most three tries and recheck a successful combination on the actual rows, including distinctness, signs, repeated occurrences, physical columns and the nonzero target vector. The repeated vector reads cost N² poly(b) even without any decision work. All label, seed and row accesses can use O(poly(b)) bit index arithmetic with sorted tables, or sort requests and merge by key for sequential scans in each round. Verification of an affine address also works by direct inversion. Even exhaustive repeated scans once per emitted row fit the stated external cost.

For the group interpretation, draw the q target points by independent uniform coefficient pairs on the two supplied points. Pay for O(b) expected random bits and group operations, and restart for zero or repeated targets with probability O(1/r). The probability proof applies conditional on the target values. The second coefficients remain independent uniform given the targets since the first point generates the group. Only the public values and fresh coins determine the grouping, representatives and normalized tag vector. The extra denominator check thus fails with probability 1/r as in [Lemma 13](https://opencryptology.org/2026/3187.pdf#page=24). Charge the field operations and the final public group equality. The projection theorem itself needs only the certificate. Intersecting the estimates gives success 1−o(1) per fresh trial. Expected work per success is expected trial work divided by success probability, with no independence required between cost and success within a trial.

## Comparing like costs

Suppress factors polynomial in b, and put A=r^(1/(m−1)). Here are upper estimates under the same contractor, paying also for accesses and arithmetic. For G31 use direct membership at k=m−2=1. The dense rows refer to the original accounting in [G30](../g30/COSTS.md) and [G31](../g31/COSTS.md).

| design | decision term | other work | live bits including polynomial contractor state |
|---|---:|---:|---:|
| G30 unit, m≥4, U=r^(1/(m−2)) | U Q_{m−2} | U³ | U² |
| G30 weighted | A Q_{m−1} | A³ | A² |
| G31 unit | A² Q_{m−2} | A³ | A² |
| G31 unit, sparse solve | A² Q_{m−2} | A² | A |
| G32 unit, h=1 | A Q_{m−1} | A² | A |
| G32 unit, h=2 | √A Q_{2(m−1)} | A | √A |

The same normalized sparse solve applies to G30's two versions as well, replacing their cubes by squares and squares of storage by first powers. G31 can invert images in place, discard blanks and cap the retained rows as before. These changes to linear algebra are available across designs. For G32 the complete upper bound reads

    work  ≤ poly(b) (r^(2/ℓ) + r^(1/ℓ) Q_ℓ),
    space ≤ poly(b) r^(1/ℓ) bits.

At fixed m, Q_ℓ=A^o(1). The h=2 upper bound including all probes is A^(1+o(1)), compared with the order A² requests for the [G31 schedule](../g31/CYCLES.md). This improvement requires a different distribution and a wider predicate. At growing m the number of decisions and external probes for h=2 remain bounded by A poly(b), while the decision term can dominate.

A narrower uniform conclusion follows even at some arities of optimizing order. Write Q_ℓ≤poly(b) 2^(Cℓ b/√log₂ b) with a fixed C>0. For h=2 and m−1≤c₀(log₂ b)^(1/4), choose c₀>0 with 4C c₀²<1. Then Cℓ b/√log₂ b≤(log₂ A)/2 eventually. Consequently **the entire work including contraction is bounded by A poly(b)** throughout this subrange, in particular at every fixed m. The same conclusion holds for m−1=o((log b)^(1/4)) without knowing C. The allowable positive constant c₀ depends on the external estimate. Choosing a small c₀ also increases A. This does not give the same bound for arbitrary constants at the optimizing scale.

For perspective let X=b/(m−1) and Y=c(m−1)b/√log₂ b. With a common coefficient c for the contractor exponent and m growing near the optimizing scale, the leading log-cost expressions are 2X+Y for sparse G31, max(2X,X+Y) for h=1 and max(X,X/2+2Y) for h=2. The wider design wins over h=1 in this proxy for Y<3X/4 and loses for Y>3X/4. This illustrates sensitivity to width. Unknown constants preclude a numerical crossover claim.

Across the stated range the logs of the G32 upper estimates are O(b/ℓ+ℓ b/√log(ℓ b)+log b) for time and O(b/ℓ+log b) for space. The first two time scales have product Θ(b²/√log b). Balancing at ℓ of order (log b)^(1/4) leaves conditional expected time 2^O(b/(log b)^(1/4)), with the same upper order for storage. This optimizes estimates. It gives no universal lower bound.

[Akshima et al., Figure 7 and Lemma 12](https://opencryptology.org/2026/3187.pdf#page=24) store polynomially many bits in b and their list scale r^(1/d) for d variable positions on this family, including their integer kernel calculation. This gives the same optimized log-space upper order. Their [Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27) gives this time order on broader inputs. Their contractor's polynomial workspace alone does not describe the entire algorithm. At equal variable width our list exponent also equals 1/d. There is no established improvement in optimized order over that result. The [deterministic bound](https://opencryptology.org/2026/3020/text) concerns another guarantee. [APS §3](https://opencryptology.org/2017/609/text) starts with known coefficient pairs on the sampled points. None of these projection costs establishes a first-relation search bound for those pairs.
