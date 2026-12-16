# One shared list with public weights

This is a local counting result, with no claim of external review or priority. It uses an independently sampled affine hash **per bucket of the domain**. The point list and its coefficients are shared by all positions. It does not assume a random oracle or an independent seed per tuple.

## Claim

Let G be an additive group of prime order r. More generally let Ω be a finite point domain of size N with a public map φ onto G with equal fiber sizes. The main case is Ω=G and φ the identity. Put R=r^(1/m), 2≤m<r, and take R≥64m². Use nonzero weights a₁,…,a_m in F_r, fixed independently of the list and draws. For each nonzero residue c let k_c be its multiplicity and put

    J = ∏_c k_c! .

A target is a uniform independent point of G carrying one fresh pair of coefficients. A decomposition is an ordered tuple of elements X_j of the common list F⊆Ω with

    Σ_j a_j φ(X_j) = T.

One unknown column represents each X∈F in every position. A repeated point has the sum of its weights in that column. Under the construction below, writing A for a desired list size, the following draw counts suffice with constant probability of a usable projected dependence.

| A | Weights | Draws |
|---|---|---|
| R | Any fixed multiplicities | O(RJ) |
| R | Pairwise distinct, e.g. 1,…,m | O(R) |
| R | All equal | O(R m!) |
| R J^(1/m) | Any fixed multiplicities | O(R J^(1/m)) |

The [matching lower bound](ACQUISITION.md) holds for a single unscreened seed with at most one used witness per independent draw, even allowing selection after observing the pool. The upper bound uses one witness per successful target. Unrestricted simultaneous use of many decompositions is outside that lower bound.

## A list with an implicit membership test

Encode Ω injectively below a prime H≥N. Let K be the least power of two ≥16m². Give each point a bucket in {0,…,K−1}.

* For the full curve over a prime field, one code is twice the abscissa plus ordinate parity, using 2p for infinity. The two ordinates for a nonzero square have different parity. Taking the low log₂K bits of this code works for the proof when p≤2N. Each bucket has relative size ≤4/K+1/N since the codes lie in [0,2p].
* For arbitrary encodings, first apply an independent uniform affine permutation modulo H, then take the low bits. Two distinct inputs land in the same bucket with probability ≤(ceil(H/K)−1)/(H−1)≤1/K by uniform sampling without replacement. This extra permutation is part of the seed and is charged. It is independent of the tests below.

For either choice let α be the probability that m independent uniform domain points have distinct buckets, also averaged over the preliminary permutation when used. A union bound, including coincident points, gives

    α ≥ 1−binom(m,2)(4/K+1/N) ≥ 3/4.

Generate K independent pairs of a uniform nonzero slope and a uniform offset modulo H. A point X uses exactly the pair of its assigned bucket. Accept it when the affine image of its original code is below w=ceil(HA/N). Set ρ=w/H, L=Nρ and n=ceil((1+1/m)L). Then A≤L<A+1. The choices of A here are ≤mR<N. Exact rounding can use the integer inequality w^m N^m ≥ H^m r J₀, where J₀ is 1 or J. The test costs and selector are given in [COSTS.md](COSTS.md).

Conditional on the bucket assignment, single inclusion is ρ and any two distinct points have joint inclusion at most ρ². Within a bucket the exact pair probability is w(w−1)/(H(H−1)). In different buckets it is ρ². Thus the list size has mean L, variance ≤L and probability at most m²/L of exceeding n. The bucket sizes need not be equal.

We restrict the coverage count and the proposed search predicate to tuples using distinct buckets. That guarantees distinct domain points in the tuple. Each bucket will be queried on at most two distinct inputs when comparing any two such tuples. Sharing one list across slots is compatible with this restriction. No slot is assigned a dedicated bucket.

## The moment calculation

Put x=L^m/(rJ). For both choices of A, 0<x≤2. With A=R, 1/J≤x≤2/J. With A=R J^(1/m), 1≤x≤2. Define

    η = Σ_{j=0}^m binom(m,j)² j! L^(−j) ≤ exp(m²/L) < 2.

Permuting the positions of an equal weight preserves a tuple's formal coefficient vector. On distinct buckets these are the only coincidences of **formal vectors**, since each occupied point occurs once with a nonzero coefficient. Every such orbit has size J. Actual sums can still collide for different vectors. Let U be the number of accepted orbits, Y=U/r, K_T the number of accepted orbits summing to an independent uniform target T, and Z the conditional mean of K_T² over T for the current seed. Write C for the random fraction of targets covered. Then

    E K_T = E Y = αx,       E Y² ≤ ηx²,       E Z ≤ αx + ηx².         (1)

For the first equality count ordered tuples. Conditional on distinct buckets every membership costs ρ independently. Each sum hits a uniform target with probability 1/r. Divide by J.

For a pair of ordered tuples sharing exactly j domain points there are at most binom(m,j)² j! ways to match the repeated positions across tuples. All other entries are distinct, leaving v=2m−j domain variables. The membership probability for any assignment satisfying the restrictions is ≤ρ^v. Indeed no bucket contains more than two different variables and the seeds of the buckets are independent, even when the two tuples use the same bucket labels. We apply this bound **before** relaxing any distinctness conditions. There are at most N^v assignments. Divide the resulting sum by J²r² to bound E Y².

For E Z identical orbits give exactly the diagonal term αx. Otherwise the weighted difference has at least one nonzero formal coefficient in F_r. In the relaxed count, choosing all variables but that one forces a single image under φ, leaving exactly N/r choices for the last variable. Thus at most N^v/r assignments have equal actual sums. The independent target supplies another factor 1/r. Sum over matchings and divide by J². This proves (1) even for arbitrary correlations in the fixed point code. It does not use joint independence of three members of any bucket.

## A frequent good seed and acquisition

For a fixed seed, C≥Y²/Z when Z>0 by Cauchy–Schwarz. Over seeds,

    Pr[Y≥x/4] ≥ (α−1/4)²/η ≥ 1/8,
    Pr[Z>100x] ≤ (1+ηx)/100 ≤ 1/20,
    Pr[|F|>n] ≤ m²/L ≤ 1/64.

The first inequality follows by splitting E Y at x/4 and using the second moment on the upper part. Subtracting the other two probabilities leaves more than 1/20 for a seed with C≥x/1600 and |F|≤n. This estimates the seed distribution itself, including the case x≈1/m! where an average coverage estimate alone would give a weak trial guarantee.

For such a seed the expected time to n+1 successful independent targets is at most 1600(n+1)/x draws. A cap of ceil(3200(n+1)/x) therefore suffices with probability at least 1/2. No materialization of the list is necessary. Track the observed points and allow a failed trial on exceeding n distinct columns. Each nonempty draw contributes one point-only chosen witness. More than n rows force a dependence on that good event. Since every row has its own fresh draw index, the tag projection is injective on dependencies. At the first hit the denominator is nonzero with probability 1−1/r by the [projection argument](ACQUISITION.md). Thus the verified-success probability per trial is at least (1−1/r)/40. The constant is conservative.

In particular, with distinct weights and growing m the number of independent attempts drops by a factor of order m relative to the bounded-density separate-column setting of [G15](../g15/RANK.md). Enlarging the equal-weight list to restore density requires scale R(m!)^(1/m)=Θ(mR), since (m/e)^m≤m!≤m^m. Simply counting ordered equal-weight tuples without the orbit correction would lose exactly the obstruction of interest.

## Checks on other constructions

**Unrestricted random weights.** For any fixed list of n distinct elements of G, allow all n^m ordered tuples including repeated entries. Choose m independent uniform residues, including zero, once per trial. Two different ordered tuples have equal sums with probability 1/r since their coordinatewise difference has at least one nonzero group element. With V=n^m the expected number of ordered colliding pairs is V+V(V−1)/r. Applying Cauchy–Schwarz to the fiber sizes and Jensen to their reciprocal gives expected coverage at least V/(r+V−1). This is an average over weights on an arbitrary list with distinct images. It makes no guarantee for any single prescribed vector. The bit cost of the scalar actions matters. Zero weights and equal images are outside the fixed nonzero-weight orbit argument.

**One affine interval can fail.** On the abstract group F_r with identity code and H=r, one affine threshold produces an arithmetic progression of length w. For positive integer weights the sumset size is ≤1+(w−1)Σ a_j. For binary weights and w≥2 the digit sums fill the entire integer interval before reduction modulo r. At w≈R and growing m with R≫m² this gives coverage tending to zero. It remains a valid counterexample for arbitrary fixed encodings, without asserting that compressed coordinates on a curve have this structure. Making the low bits of every code identical would also defeat direct bucketing. The preliminary permutation addresses that failure.

**Prime subgroup variant.** If the full finite abelian group has order N=hr with known bounded h coprime to r, multiplication by h maps it onto its unique subgroup of order r with equal fibers. Apply the proof with domain the full group and this map φ. The witness can apply the common multiplication once after the weighted sum. Columns keyed by the original point suffice even if two different domain points have the same image. The [order-ten control](exact.txt) counts such coincidences explicitly. No existence theorem for an unbounded family of prime-order curves is assumed.
