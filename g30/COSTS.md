# Finite descriptions and work per verified projection

## Input family and setup

Use the [G27 family](../g27/COSTS.md). It consists of supplied ordinary short Weierstrass curves over F_p, p>3, with full known prime order r comparable to p, r≠p, and public nonidentity generator. One explicit unbounded subfamily takes consecutive primes r<p with p−r≤√p, and the lexicographically first nonsingular pair of coefficients with trace p+1−r. If there were only finitely many such gaps then consecutive prime square roots would eventually grow by at least 1/2 at each step, contradicting divergence of the sum of prime reciprocals. The traces are inside the Hasse bound and prime to p for large p. The ordinary case of [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) gives existence. The cost statement is for supplied inputs, without generating the lexicographically first curve. The field and group bit lengths differ by O(1).

Use all parameters of [the theorem](THEOREM.md). Prime P in a dyadic interval above max(2p,r) can be sampled by rejection with deterministic primality testing at expected polynomial bit cost as in [Akshima et al., §5.1](https://opencryptology.org/2026/3187.pdf#page=26). Compute w as the smallest integer with r^(k−1) w^k≥P^k b⁶. All thresholds use integer powers and rational comparisons of polynomial bit length. Generate independent filter seeds at O(Kb) expected random bits and storage. For each shared pool invert the w possible accepted images and test the resulting point codes. The number of candidates kw=O(kN). Each validation or reference seed needs just one inversion of image zero. Width-one failures are included in K. Range checks, parity checks, finite field square roots and sorting take expected polynomial bit work per candidate. Check shared pool sizes and abort on failure. The dictionaries and all seeds cost O((K+kN)b) bits. Store each occurrence in its own pool. The common reference and validation addresses are never supplied by a free random-access oracle. The indexed pairs of endpoints are consecutive, so there is no search among arbitrary combinations.

For the conditional application, draw q independent uniform pairs of coefficients on the two supplied public points to construct q target points. This costs O(b) expected random bits and group operations for constant q. Reject zero and repeated targets, a total O(1/r) loss. Neither the filters nor the projection selection use the individual coefficients once the target points are formed. The mathematical theorem also applies to any initially fixed admissible targets.

## The residual predicate

Each active pattern gives the search a **known point** u by subtracting the endpoints and the reference as required. In W first divide the target by m+1 or m by ordinary public scalar multiplication, then subtract x or 2x. This costs polynomial work per pattern. The tag index is public. Its group coordinate relative to the generator is unknown. The only variable slots are the k shared points, with sum u. Their ordered affine images have total bit length

    ℓ = k ceil(log₂ w) = log₂ r + 6 log₂ b + O(k+1).

Indeed log₂ N = (log₂ r + 6 log₂ b)/k + O(1/N*) and P/r is bounded. A pattern includes just k shared seeds and one residual point. The O(L) validation seeds are outside this predicate. There is no isolation hash and no need to encode an arbitrary endpoint index in a network. Prefix restrictions are applied in the same fixed order to the shared image bits.

Use [the G28 complete verifier](../g28/COSTS.md) with k slots. For each canonical finite point check both coordinates in [0,p), the curve equation, and the code formed by the abscissa and the low ordinate bit. Use a separate canonical infinity code 2p. Invalid codes, nonsquares and incorrect parity cannot realize a prescribed image. Range-check each affine residue and cutoff modulo P. Add the k points with complete identity, opposite, doubling and distinct-abscissa cases. Doubling at ordinate zero gives infinity. Divisions on inactive branches can use a safe nonzero denominator. Copying, range checks, fixed bits and comparisons have linear Boolean cost. [Akshima et al., Corollary 1](https://opencryptology.org/2026/3187.pdf#page=12) and [§5.3](https://opencryptology.org/2026/3187.pdf#page=27) supply the arithmetic encodings at O(b) edges and degree O(b^(3/4)) per constant-size check or addition.

After bipartite subdivision take s a sufficiently large absolute multiple of kb. There are O(s) vertices and Boolean edges, maximum degree ≤ceil(s^0.9), polynomial description length ℒ and polynomial local bit time and space. Generate all descriptions from scratch if needed. With E actual Boolean edges, use precision E+1, truncation length one and indicator constraints. There are at most 2^E internal assignments. The nonzero test therefore detects support even with hidden multiplicity. It need not count distinct tuples correctly. Under the [Boolean contraction theorem, lines 21–43](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43), an upper bound per decision is

    Q_dec = (s+ℒ)^O(1) 2^O(s/√log s) bit operations,
    workspace (s+ℒ)^O(1) bits.

The arithmetic and contraction results are external premises. The projection and sampling theorem itself is independent of them.

Ask root nonemptiness, then try the zero branch first at each of at most ℓ further pins. For a given residual this returns the same first raw tuple every time regardless of endpoint history. Look up the points, check the row and discard it on any repetition. This last step comes **after** canonical selection. Choosing the first separated tuple using the endpoints inside the decision could make the representation of a common residual depend on the endpoints. That would need a new proof. Blanks, empty answers and discarded rows are all charged.

## Overall cost and retries

There are at most (a+t)L(1+ℓ) decisions including failures and at most (a+t)L rows. A first clean block occurs with probability bounded below by a positive constant on good initial data, since endpoint occupancy is constant and the conditional clean probability tends to one. A first row from cold thus costs at most poly(b)(K+kN+Q_dec) in expectation, allowing a polynomial cap and fresh restarts. Obtaining a useful direction costs more.

Process every block if necessary. The private-column eliminations take constant many row combinations per block, with dense arrays costing O(LD) field operations for common dimension D≤d₀. A dense incremental basis and expansion into original rows take O(Ld₀²) field operations and O(d₀²) field words. The certificate has at most (t+1)(n_c+1) rows by [the rank proof](RANK.md). Recheck original images, endpoints, signs, weights, physical distinctness, group sums, all point cancellations and the nonzero tag vector. Even full sequential dictionary scans per row fit the bounds below. There is no table of all r residuals or all N^k tuples in the algorithm.

Conditional on the target points, the second coefficients of their independent random pairs remain uniform independent, since the first public generator has full order. The nonzero direction is selected using points and independent coins. Thus its denominator vanishes with conditional probability 1/r. Include the scalar operations and final public equality test. For the mathematical rank task the certificate alone suffices. The theorem's success probability, the target check and the denominator check give total success probability 1−O(b^−3) per fresh trial. Independent restarts cost mean trial work divided by the success probability, even with correlations between outcome and trial cost.

Writing U_total as U below, K, L and d₀ are O(U) since P/r is bounded. Upper estimates from cold, including state construction and access, are

    work     poly(b)(U Q_dec + U³),
    storage  O((d₀² + kL + K + kN)b) + poly(s) bits.

The public panel programs enumerate the small sum table for an exact oracle. Doing this in general already visits N^k≈r b⁶ tuples. The power-of-r improvement in the size of the point list does not justify ignoring this search.

## Optimizing and comparing

For both designs log₂ U=b/k+O(log b). Substitution gives

    log₂ work ≤ O(b/k + kb/√log(kb) + log b),
    log₂ space ≤ O(b/k + log b).

Balance at k of order (log b)^(1/4). The product of the two leading terms is Θ(b²/√log b) in the parameter range. The optimized expected-time estimate therefore retains the conditional 2^O(b/(log b)^(1/4)) order in [Akshima et al., Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27), whose input scope is broader. [Liu, Zhang and Ren](https://opencryptology.org/2026/3020/text) address the distinct deterministic setting, with stated time 2^O(b/√log log b) under the contraction premise. Neither result is a practical timing prediction. The optimization is of upper estimates only.

At a given live width k the previous [G29 sampler](../g29/PREFIX.md) could use m=2k positions, with k remaining variable and log₂ N near b/k. This is why lowering density at the **same row arity** here does not automatically lower the cost at the **same number of variable points**. For example, in U the live count at arity m is now m−2 rather than m/2. A contribution to rank from two or three fixed targets also says nothing by itself about the search time for the [known-label APS problem](https://opencryptology.org/2017/609/text).
