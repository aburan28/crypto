# Uniform cold costs and comparison

Use [the plane](PLANE.md), [uniform probability bounds](PROOF.md) and [acquisition procedure](ACQUIRE.md) for prime t≥3 and m=t+1≤b/8, b=ceil(log₂ r). The input family is ordinary short Weierstrass curves over F_p for p>3 with full known prime order r≠p, supplied nonidentity generator and a supplied second point. Use the compressed code 2x plus the ordinate parity and 2p for infinity. There is no hidden subgroup test. An explicit unbounded subfamily takes consecutive primes r<p with p−r≤√p, and for example the lexicographically first nonsingular coefficient pair with trace p+1−r. Such gaps recur by divergence of the prime reciprocal sum, as [shown in G26](../g26/COSTS.md). The trace lies within the Hasse bound and is coprime to p, so [Waterhouse, Theorem 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) gives an ordinary class. These are specified inputs. The procedure does not have to generate a curve.

## Setup, input lengths and tables

K=t m²≤m³ independent filters use a prime P>2p of size Θ(p). For the separate isolation field choose P′ larger than max(2^l,8H₀) and within a constant multiple. Sampling from a dyadic interval above either threshold and using deterministic primality testing costs expected polynomial bit work by the [prime sampling argument of Akshima et al., §5.1](https://opencryptology.org/2026/3187.pdf#page=26). Compute w by exact integer comparisons after raising to t², since α=(2t−1)/t². The powered integers have O(t²(b+log b)) bits. Compute X and its ceiling thresholds rationally using O(mb) bits. All polynomial degrees below are independent of m.

For N=r w/P and W=1 or 2^(m+1)−1, the bounds are

    log₂ N = 16 log₂ b + α log₂(r/W) + O(1),
    log₂ U = α b + O(log b),              U=KN,
    k = ceil(log₂ w) = O(log b + b/m),
    l = m k + ceil(log₂ W) = O(b + m log b).

Here 2≤αm<3 and α log₂ W=O(1). Also X=N^m W/r≤w^m W, so the bit length of P′ is O(l+1). Every description in one decision is polynomial even at the largest arities.

Generate filters with O(Kb) expected random bits and store O(Kb) bits. The graph and address lists cost O(K log(2K)) bits. Invert the w accepted images for each filter and validate the resulting compressed code by range, parity, curve equation and the infinity convention. Standard finite-field square roots cost expected polynomial bit work. This gives Kw=O(U) candidates. Store the dictionary of at most n₀=ceil(2U) occurrences, including every preimage of a physical point, at O(Ub) bits. Sorting and addressing have polynomial bit overhead. Build (S−S)G₀ directly in O(m²) entries, each with O(b) bits. Its use outside the decision avoids putting O(m²) point comparisons inside the network. No list of W possible residual points is needed.

Target coefficient generation and evaluation cost O(b) expected random bits and group steps for constant q. Each experiment uses O(l+log J) expected random bits for the pattern and isolation coefficients by rejection. Every candidate and its new shifts can be checked on physical points in polynomial bit work after lookup. Even a sequential dictionary scan per returned word would fit the final cubic cost.

## Edge, degree and description budget

Each experiment chooses its pattern first. Only the m ordered incident filter seeds and the fixed signed tag are needed in its network. This is simpler than a variable [seed selector](../g19/COSTS.md). The l visible bits encode the affine images and residual. Prefix questions pin only these bits. Use Boolean equality trees, range checks and bit comparisons throughout.

* At each slot check the canonical full point encoding including validity and exceptional infinity, form its compressed code, link the code to the field for P and enforce the fixed affine evaluation and image bound. Use [Akshima et al., Corollary 1](https://opencryptology.org/2026/3187.pdf#page=12) and [§5.3](https://opencryptology.org/2026/3187.pdf#page=27) for constant-size arithmetic checks and all branches of one group addition. This costs O(b) bit edges per slot and per addition, with degree O(b^(3/4)) for arithmetic and bounded degree for the bit wiring.
* Sum the m points. If W>1, take the bits of d+R−1 and select zero or the corresponding fixed power-of-two multiple of G₀ at each bit. Subtract the constant (R−1)G₀ and check the full public sum. Use O(m) group additions, O(mb) bit edges including replication, and O(mb) bits of constants computed cold by doubling. No high-arity lookup of dG₀ is assumed.
* The isolation hash is one further affine check on the concatenated visible bits, zero extended to the P′ field, and one cutoff. The code is already a canonical residue. The edge cost is O(l+1) with degree O((l+1)^(3/4)). The length and number of arithmetic circuits enter linearly. The same canonical point corners and arithmetic gadgets are repeated, with no constants depending on a growing circuit family. Local descriptions and entry evaluators can be generated uniformly in polynomial time using the specified encodings.
* Subdivide for bipartiteness. With s a sufficiently large **absolute** multiple of mb, the result has O(s) Boolean edges and vertices and degree ≤ceil(s^(9/10)). Its graph and local descriptions have length ℒ=poly(s), with uniform polynomial entry work and space. There is no basis, dictionary of U anchors, per-point inverse table, or table of ambient role functions in ℒ. Use indicator constraints, precision one bit above the actual number of edges and truncation length one. The count fits since every edge is Boolean. Multiple satisfying internal extensions are harmless for nonemptiness.

Under the [Boolean tensor contraction theorem, lines 21–43](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex#L21-L43), these conditions give an exact decision using

    Q_dec ≤ (s+ℒ)^O(1) 2^O(s/√log s) bit operations,
    (s+ℒ)^O(1) bits of workspace.

The exponents depend on fixed theorem constants. This use is conditional on the stated external results. Their proofs and implementations were not independently validated here.

## From one query to one verified success

The graph has only J≤3m² allowed vertex and target combinations. The proof uses one fixed ordering per combination. Hence neither binom(K,m) nor m! is an algorithmic multiplier. All overlap sums used full binomial bounds or the exact matching positions, with no b^O(m) factor charged as polynomial. For instance the raw mean X contains b^(16m) up to rounding factors, but it enters the trial through its bit length and through a matched lower bound on the number of violated controls. It is never an enumeration budget.

With A=(2n₀+q)ceil(96J b¹⁹), charge A experiments, at most A(l+1) decisions and at most mA submitted rows per trial. This includes all failures, nonunique buckets, repeated rows and empty answers. Retain at most 2n basis rows and an offending row with their witnesses and combinations. Dense elimination takes O(mA(n₀+q)²) operations in F_r. Updating a dense basis, storing multipliers, processing the witnesses and rechecking the certificate of O((n₀+1)m²) actual rows all fit in

    work      poly(b) (U Q_dec + U³),
    storage   O(U² b + U m³ b + Kb + K log(2K)) + poly(s) bits.

These bounds include cold list construction, all tables, addressing, group verification, a final scalar inversion and public equality test. Constant or polynomial factors apply uniformly to the whole range m≤b/8. Fresh trial randomization gives expected work per verified success at most mean trial cost divided by the [success lower bound](ACQUIRE.md), even if hard trials fail more often. The bound tends to the same order.

## Exponent and its limitation

For both binary and unshifted variants, the resulting log₂ work and storage upper estimates are

    work       O(b/m + mb/√log(mb) + log b),
    storage    O(b/m + log b).

Choose t the least prime ≥max(3,ceil((log₂ b)^(1/4))) with the rounding implemented using an integer ceiling of log₂ b if desired. Bertrand's bound gives t=Θ((log b)^(1/4)). Trial division on this small parameter costs polynomial work. Thus estimated cold expected work is 2^O(b/(log b)^(1/4))=r^o(1) with a bounded number of fixed targets per trial. More generally m→∞ and m=o(√log b) suffice for subpower under this estimate. This is a uniform asymptotic result with no numerical crossover claim. At 256 bits the conservative density can even exceed the whole group.

This matches the order in [Akshima et al., Corollary 2](https://opencryptology.org/2026/3187.pdf#page=27) on the stated family. Their Figure 7 uses many target samples and covers more general groups. Here a fixed set of signed or positive targets is interrogated repeatedly to eliminate many unknown labels. [Amadori, Pintore and Sala, section 3](https://opencryptology.org/2017/609/text) use known coefficient pairs, where one useful relation can be evaluated immediately. This proof gives no corresponding single-witness search time for that setting.

For this **upper bound expression** the two terms b/m and mb/√log(mb) have product Θ(b²/√log b) throughout the range. Their sum is at least a constant times b/(log b)^(1/4). Even replacing cubic work by near-linear work in U or changing α to 1/m leaves this balance unchanged. The estimate alone supplies no lower bound on actual algorithms. A uniform verifier with s=O(b m^θ) for fixed θ<1, keeping the other costs and degree hypotheses, would instead balance at m of order (log b)^(1/(2+2θ)), with log work O(b/(log b)^(1/(2+2θ))). Another route would require a genuinely smaller effective search cost per decision, for example through a common contraction shared across many experiments. Neither improvement is established here.
