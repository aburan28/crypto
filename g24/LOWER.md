# How many rows must one projection use?

Work in F_r for prime r. The group coordinates used in the proof are abstract. Each row on the point columns has m≥3 nonzero entries, with one of a bounded number of prescribed multisets, and a single tag. Let M be the point matrix and H the unit tag indicators. Deduplicate identical rows within a tag. Write X for actual point coordinates and T for tag values, so MX=HT. Put

    g = rank[M | H] − rank M,
    d★ = min { |supp u| : Mᵀu=0, Hᵀu≠0 },

with minimum infinity if g=0. These describe rank and minimum support separately. A neutral dependency has zero tag image. Only a useful dependency gives a nonzero equation on the tags.

## Minimality

A minimum useful support of size d is a circuit in M. Otherwise a smaller dependent subset has a neutral dependency, by minimality. A multiple of it can zero one occupied coordinate without changing the projection. This contradicts minimality. Thus the d rows have point rank d−1, a unique dependency up to scale, all participating point columns occur at least twice, and the augmented rank is d. Conversely a point circuit with augmented rank d gives a useful dependency. In particular d★≤rank M+1 whenever g>0. Equivalently stream the rows with an independent basis. If every fundamental dependency is neutral their span is neutral, so a successful stream finds a certificate of at most n+1 rows with n columns. It need not find a shortest one.

For a projected direction p=Hᵀu, always p·T=0. When every weight total equals a common nonzero σ, also Σ p_i=0 by multiplying by the constant point vector. With distinct nonzero targets this leaves at most one dimension in the two-tag variable-total and three-tag common-total cases. In the latter case every nonzero projection uses all three tags, and in the former both tags. These statements use actual F_r ranks.

## Any list, including arbitrarily correlated buckets

Assume independent uniform tags and a prescribed weight family independent of T. The list and the support may both be chosen after seeing all tags. No bound on bucket occupancies is needed.

**Bounded integer coefficients.** Lift each nominal row to integer entries of magnitude at most B, taking B≥1. On a useful circuit pick d−1 point columns of rank d−1 modulo r. Their alternating maximal minors give a nonzero dependency modulo r. By Hadamard each signed integer minor has magnitude at most (B√m)^(d−1). Thus any useful circuit of size ≤D gives a nonzero projected direction with coordinates lifting to integers of magnitude ≤R=D(B√m)^(D−1). For common nonzero total and three tags the third coordinate is determined modulo r by the first two. Otherwise there are only two tags. Consequently

    Pr[d★≤D] ≤ min(1, (2 floor(R)+1)²/r).                           (1)

Each nonzero candidate imposes one fixed nontrivial linear equation on T. The union is over a target-independent superset of directions. This is why it handles arbitrary code assignments, unrestricted reuse across rows, three or more queries in a bucket and even the entire group. It only counts useful circuits. For fixed B, any D≤(1−ε) log r / log(m B²) has vanishing success probability. For coefficients reduced from bounded rationals one can first clear a single common denominator invertible mod r on the point side.

**General bounded families.** Even if residues depend arbitrarily on r, for d rows there are at most (q f)^d (md)^(md) ordered patterns, with q tags and f coefficient multisets. Use a fixed slot order per multiset and label positions by integers in [1,md] to include every equality pattern. For each pattern use its actual field rank and, when applicable, its one projected circuit direction. The sum of these counts for d≤D divided by r bounds Pr[d★≤D]. In particular d★=Ω_m(log r/log log r) with high probability at fixed f,q. These are support bounds even for a target-aware choice among many seeds. If the targets are sampled uniformly conditional on an event of probability α, divide the bounds by α. In repeated fresh trials, multiply by the trial count. Fixed exceptional T can lie on a short equation. For example equal tags admitting the same row give d★=2.

## Uniform injections and the scale beyond S

Let n columns be uniform without replacement from the whole group, independent of uniform T. Allow arbitrary bucket restrictions by upper bounding with every ordered assignment of distinct positions. Let F sum 1/∏ k_c! over the multisets, using multiplicities k_c of equal coefficients, and put

    S=(r/F)^(1/(m−1)),        θ=m/2−1,
    λ=qF n^(m−1)/r,           D₀=(r/(qF n^(m/2)))^(1/θ)=n λ^(−1/θ).

The following extends the [G22 small-density count](../g22/LISTS.md) without conditioning the entire sample on collision avoidance. Suppose n=o(r), D₀→∞ and n→∞. With high probability

    d★ ≥ c_m min(n,D₀).                                           (2)

For a fixed set of d distinct formal tagged rows capable of giving a minimum useful circuit, their d equations on independent point and tag variables have full rank. Under sampling without replacement, restrict attention to the v occupied columns only. Their marginal distribution is a uniform injection. Hence the joint probability is at most

    r^(−d) r^v/(r)_v ≤ r^(−d) exp(v²/r)             for v≤r/2,

where (r)_v is a falling factorial. Here v≤md/2. For d≤c_m n and n=o(r) the exponential correction is exp(o(d)) uniformly, including well above √r.

Count ordered rows first. At most (q F n^m)^d choices precede the repeated-position restriction. In the independent sequence of uniform distinct-position tuples, at least md/2 positions must repeat earlier indices. At any step conditional on the past the repetition probability is ≤md/(n−m+1). Union over the indicated steps gives a fraction ≤(8md/n)^(md/2) for n≥2m. The restriction is invariant under permutations of equal slots, justifying the factors in F. Divide by d! for a set of distinct tagged rows. Ranks are checked conceptually before applying the probability estimate. Dropping the rank requirement only in the pattern count gives

    E[number of useful d-circuits] ≤ [ C_m (d/D₀)^θ ]^d.          (3)

Take c_m small enough for the bracket to be ≤1/2 up to the proposed cutoff. Each fixed term tends to zero and geometric domination proves (2). Even if D₀/n grows, (2) remains true with the stated minimum. For sufficiently small n/S the [stronger G22 conclusion](../g22/LISTS.md) gives no projection at all.

At a sufficiently large constant multiple of S, (2) and the [G22 positive theorem](../g22/VALIDATION.md) give **d★=Θ(n) with probability tending to one** for its balanced color hypotheses, or unrestricted distinct positions. At n=S times a growing polylogarithmic factor (2) still gives n divided by a polylogarithm. At n=r^a with 1/(m−1)<a<2/m the lower exponent is (2−ma)/(m−2). Thus for uniform injections even pooling all supports leaves a power-law obstruction to a short certificate throughout this open interval. This result also transfers to most fixed random code permutations at fixed parameter sequences by conditioning on the retained code words and using Markov as in G22. It says nothing about an individually prescribed permutation.

For deterministic distinct nonzero T, use point rank d−1 in place of augmented rank d, costing a factor r in (3). For d large enough this can be absorbed. For instance when D₀≥r^κ with fixed κ>0, choose d₀>4/(κθ). For d₀≤d≤√D₀ the bracket is at most C_m r^(−κθ/2). Above √D₀ the geometric tail beats r. Excluding the finitely many short projected directions up to d₀ as a condition on T then gives the same lower bound. A uniform choice avoids this finite exceptional union with probability 1−O_{m,f,κ}(1/r). No assertion of uniformity for every fixed target tuple follows from (1).

[Structured counterexample to a universal power law](LATTICE.md) · [Exact small checks](algebra24.py)

## Why pairwise cancellation alone costs much more

There is a sharper statement when all entries on a support are ±1, as in the arithmetic example. Consider **any** useful circuit with d rows and v occupied columns. Put e=md−2v. Draw a graph on the rows joining the two rows in each degree-two column. Along such edges the dependency coefficients agree up to sign. Consistency around cycles follows from the existence of an everywhere nonzero dependency in odd characteristic. Hence there is one signed parameter per connected component, counting isolated rows. Write t for the number of components.

The remaining columns have degrees k_j≥3. After combining the signs in each component, these give an integer system of rank t−1 over the field, by the circuit's nullity one. Each equation has integer ℓ₁ norm ≤k_j. Choose t−1 independent equations and take their signed maximal minors, or use 1 when t=1. The resulting dependency on the original rows has a lift of maximum absolute value at most

    ∏_{selected j} k_j ≤ 3^e,         since k≤3^(k−2) for k≥3.

The product is also at most (md/(t−1))^(t−1) for t>1. Thus the probability of **any** useful circuit with d≤D and e≤E is at most (2D·3^E+1)²/r, by the same direction count. In particular for degree two throughout the support, any o(√r) row budget fails with high probability, with no list assumptions. This is a bound on circuits of that shape. A useful dependence with extra zero-image pieces need not itself be a circuit.

More generally if d≤A log r for fixed A, then with high probability every such useful circuit has Ω_{m,A}(log r) degree-three-or-higher columns. Otherwise t−1≤c log r for arbitrarily small c. Choose c so small that c log(mA/c)<1/3 and c<mA/exp(1). The product bound then gives entries of size ≤r^(1/3). The union over the resulting projected integer vectors of size ≤A(log r)r^(1/3) costs o(1) probability. This argument holds also conditional on the central event in the structured example. In particular its logarithmic circuits require substantial column reuse, even though the equations proving individual differences use simple cubes.
