# From weight multisets to a usable relation

## Setup

Let G have prime order r, and let φ map a domain Ω of N points onto G with equal fibers. Take Ω=G and the identity map in the main case. For a known bounded cofactor h coprime to r on a full group of order hr, the map multiplying by h has equal fibers and can be applied once at the end of a weighted sum. Use one column per original point. A family W of multisets of m nonzero residues is fixed before the seed and targets. See [the coefficient theorem](FAMILY.md) for a particular family with efficient evaluation. Write

    R = r^(1/m),    F = Σ_{a∈W} 1/J(a),    A = R/F^(1/m),
    2≤m<r,         64m²≤A<N.

The objective is a point-only selected dependence using at most one witness from each independent uniform target draw. The construction achieves O(A) draws with constant probability. In the growing regime A/m²→∞ the [acquisition bound](ACQUISITION.md) matches this in the stated model.

## A fixed-code list

Follow [G19's partition](../g19/COVERAGE.md). Fix an injection of Ω into residues modulo a prime H≥N. Let K be the first power of two ≥16m². One bucket number per point is determined as follows.

* On a full odd prime-field curve with p≤2N, take the low log₂K bits of twice the abscissa plus ordinate parity, using 2p for infinity. Every bucket has mass ≤4/K+1/N under a uniform point.
* For arbitrary codes first use an independent uniform affine permutation modulo H, taking the low bits of its output. For two distinct points the chance of the same bucket is at most (ceil(H/K)−1)/(H−1)≤1/K by sampling without replacement. Repeated points have probability 1/N.

Thus m independent uniform points have different buckets with probability α≥1−binom(m,2)(4/K+1/N)≥3/4, averaging over any prehash. Distinct buckets within each tuple are mandatory. Unbalanced or even empty buckets are allowed.

Each bucket has its own independent uniform affine permutation of the **original** code modulo H. A point passes if its image is below w=ceil(HA/N). Let

    ρ=w/H,    L=Nρ,    n=ceil((1+1/m)L),    x=L^m F/r.

The threshold is the least integer w with (Nw)^m num(F) ≥ H^m r den(F). Then A≤L<A+1, 1≤x≤exp(m/A)<2. Conditional on the buckets, membership of one point has probability ρ. For two different points this is ρ² jointly in different buckets and w(w−1)/(H(H−1))≤ρ² in the same bucket. Thus list size has variance at most L and exceeds n with probability at most m²/L.

## Second moments across the whole family

Associate the sorted coefficients of each multiset with the ordered tuple. Within a run of equal weights order the points by bucket to choose a unique representative. For a fixed multiset a this divides the ordered count by J(a). Across different multisets no two representatives give the same formal vector on Ω since each coefficient is nonzero and each occupied point occurs exactly once. The group sums may coincide, including between two assignments to the very same support.

For a seed let U count the permitted formal rows, Y=U/r and K_T count those summing to T. Let Z be the mean of K_T² over T for this seed, C the fraction with K_T>0 and

    η = Σ_{j=0}^m binom(m,j)² j! L^(−j) ≤ exp(m²/L) < 2.

Expectations over seeds and fresh uniform targets obey

    E K_T = E Y = αx,       E Y² ≤ ηx²,       E Z ≤ αx + ηx².      (1)

The first identity follows from α N^m ordered assignments in expectation before membership, inclusion probability ρ^m and the orbit factors. For Y², fix two multisets a,b and consider two ordered tuples. If j points coincide across them, at most binom(m,j)² j! patterns specify those matches. This leaves v=2m−j distinct variables. Under the restrictions at most two distinct points use each bucket. Joint inclusion is therefore at most ρ^v. Apply the probability bound **before** dropping all distinctness and bucket restrictions, giving at most N^v ρ^v per pattern. Divide by J(a)J(b)r² and sum. The family contributes F².

For Z separate the diagonal of identical formal vectors, giving exactly αx. For every remaining pattern the difference of the two formal vectors has a nonzero coefficient. This includes j=m with different assignments. After bounding inclusion as above, relax the restrictions. Fixing all but that one domain variable forces its image to a unique value because r is prime. There are N/r choices for it. Thus at most N^v/r assignments have equal point sums. The independent target supplies another 1/r. The same pair sum proves the last inequality. No random model for the code or independence among three inputs to the same permutation enters (1).

## Good seeds, rank and trials

For a fixed seed, C≥Y²/Z if Z>0 by Cauchy–Schwarz. Splitting E Y at x/4 and applying (1) gives

    Pr[Y≥x/4] ≥ (α−1/4)²/η ≥ 1/8,
    Pr[Z>100x] ≤ (1+ηx)/100 ≤ 1/20,
    Pr[list size > n] ≤ 1/64.

Consequently more than 1/20 of seeds have C≥x/1600 and list size at most n. On such a seed the expected number of draws for n+1 nonempty tags is at most 1600(n+1)/x. Cap a trial at B=ceil(3200(n+1)/x) draws. Markov gives success in filling those rows with probability at least 1/2 on the good event. Keep one witness per nonempty target, aborting if more than n columns are observed. This avoids a list census.

Let M be the row-by-point matrix over F_r. Sum the weights on all occurrences of a point in a row. If H₀ assigns each row to its target tag, the usable projected dimension is

    dim H₀ᵀ ker Mᵀ = rank[M | H₀] − rank M.

This follows by subtracting the dimensions of the two left kernels. With one row per tag, every nontrivial dependence projects nontrivially. The n+1 rows force one. Duplicating an identical row on the same tag would contribute no new dimension. Equal point values on fresh draws have distinct tags.

For a formal target T_i=b_i P+c_i Q with P of order r and independent uniform coefficient pairs, conditioning on all target points leaves c_i independent uniform in F_r. Thus a point-only choice of one nonzero projection has nonvanishing coefficient on Q with probability 1−1/r. For an entire projected space of dimension v the probability that any projection works is 1−r^(−v). The single-certificate trial has verified-success probability at least (1−1/r)/40. This settles a draw count under exact search, with [costs](COSTS.md) charged separately.

For full-pool rank, [G19's argument](../g19/ACQUISITION.md) applies within each multiset. With fewer than m occupied buckets there are no rows. Otherwise, when at least m+1 buckets are occupied or some multiset has unequal coefficients, the span contains every difference of two column vectors by exchanging points or swapping unequal weights across buckets. These edges connect the columns. The rank is the number of columns if any multiset has nonzero total, one less otherwise. With exactly m occupied buckets and only constant multisets, all rows are scalar multiples of choices of one point per bucket. The rank is the number of columns minus m plus one. A stream may attain much smaller rank.

[Exact grouped seeds and joint pair oracle](moments.py) · [Values](moments.txt) · [Projection checks](acquisition.py)
