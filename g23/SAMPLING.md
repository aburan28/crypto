# Sampling the graph with a prescribed code

Use the [graph and notation](GRAPH.md) and its [cut estimates](CUTS.md). All constants below may depend on fixed m≥3 and a bounded number of coefficient vectors and tags. Fix the ambient target values before sampling. Identify the group of order r with the field additively for counting. Write b=ceil(log₂ r). Use

    K = first power of two ≥ b⁶,      r^(2/m) b⁶ ≤ L = rρ ≤ r.

A code is an injection into [0,P) for a prime P=O(r). Fix a partition into K buckets with maximum fraction β=O(1/K). The simplest rule takes the code modulo K. Alternatively first apply a uniform affine permutation of the prime field of size P and reduce modulo K. This **prehash** keeps β≤ceil(P/K)/r and puts two distinct fixed inputs in the same bucket with probability at most (ceil(P/K)−1)/(P−1)≤1/K. Given the partition, choose fresh independent uniform affine permutations of the **original** codes, one per bucket. Retain if the result is below the integer threshold Pρ.

An eligible tuple here uses distinct buckets. It is retained with probability ρ to the power of its size. In two such tuples each bucket sees at most two different points. Two distinct points in one bucket both pass with probability

    Pρ(Pρ−1)/(P(P−1)) ≤ ρ².

Consequently the joint probability is bounded above by ρ to the power of the union size. This bound concerns **two** tuples. It would be unsafe for arbitrary unions of several tuples.

## Ambient tests and a masked variant

Take one base vector a with base tag T₀, write h=m−1, and if h=2 order the two residual coefficients so a₂+a₃≠0. Such a pair exists among any three nonzero entries in odd characteristic. For each u choose a uniform representation among eligible retained ordered h-tuples satisfying

    Σ_{k=2}^m a_k v_k = T₀−a₁u.

Make the choices independently for different u given the list, once for all tests. A missing representation means a failed test whenever that u occurs. These extra coins are used only to prove existence. For each w,T use the uniform measure on ordered tuples satisfying Σ w_j u_j=T. Call this an ambient slice. A test passes if the m inputs are distinct, their selected representations have B=mh mutually distinct buckets, and the graph has an internal completion with every internal edge accepted in a different bucket, also avoiding the B boundary buckets. This sufficient condition enforces the desired label equation by [signed cancellation](GRAPH.md).

We prove the expected failed fraction is o(1) on every ambient slice. We also need versions with the bucket of a point y excluded from all representations and internal edges, regardless of whether y is retained. In this **masked** experiment include one extra test slice w=a, T=T₀, u₁=y. The same conclusion holds for all ordinary and extra slices in the following regimes.

* With a prehash, y can be any fixed point.
* With a fixed balanced partition, y can be uniform, independently of the seed. For m≥4 it can also be fixed.

In each masked experiment use a common choice function for its ordinary and extra slices. Choices may differ between experiments.

## Enough representations

For fixed u there are r^(h−1) raw representations before colors or retention. Each coordinate is uniform, and for h≥3 each pair is independent uniform. At h=2 equality of the two coordinates has probability 1/r by the residual coefficient condition. For a uniform u the raw tuple is an independent uniform tuple even for h=2. Thus the mean fraction lost to repeated buckets is O_m(β) for uniform u, or for any u when h≥3. With a prehash and arbitrary u it is O_m(1/r+1/K) by first counting equalities and then distinct pairs. The masked bucket costs at most hβ for every fixed partition and fixed u,y by uniform single-coordinate marginals.

Write μ=r^(h−1)ρ^h=L^h/r. For a given partition and u the mean retained count is μ times the eligible fraction. Its variance divided by μ² is at most

    O_m(1/L + 1/μ).                                               (4)

Indeed disjoint eligible tuples have nonpositive covariance. For exactly j shared points with 1≤j<h the number of ordered pairs is O_m(r^(2h−j−2)). Each equation has a private variable so the two equations are independent. Multiply by at most ρ^(2h−j). For j=h there are at most h! r^(h−1) pairs, each contributing at most ρ^h. These upper counts also work with different u values on the two right sides. Here μ→∞ since 2h/m−1>0. Markov on the lost fraction and Chebyshev using (4) show that the retained count is ≥μ/2 except with probability o(1) in the stated regimes.

On an ambient slice, every pair of inputs is independent uniform. On an extra slice with fixed y, each of the h remaining inputs is uniform and equalities have probability 1/r, also for h=2. Their pairwise independence is unnecessary. For uniform y the extra tuple averaged over y has the ordinary ambient law. Thus repeated u values and small counts anywhere among the m blocks have total probability o(1).

## Keeping the boundary buckets distinct

For a pair of distinct inputs with counts ≥μ/2, the chance their selections have a common bucket is bounded by 4/μ² times the number of offending retained pairs. Drop the good-count indicators in this upper bound before taking expectation. The part with a shared point is O_m(1/L+1/μ) by the overlap counts above. With no shared point use the two-tuple probability bound ρ^(2h) and count raw pairs with a common bucket. For any fixed partition and inputs, independent raw representations in different blocks have uniform cross-block marginals, so the offending fraction is at most h²β. This argument also works under masking by dropping eligibility when counting raw pairs. Union over the bounded number of block pairs.

## Forcing a graph completion

Fix a distinct input tuple on a test slice. Initially take its m raw representations independently uniform. For each resulting boundary draw a uniform compatible internal assignment among the M=r^(E−V+1) possibilities. Call an assignment spoiled if two internal edges have the same bucket, an internal edge uses a boundary bucket, or an internal edge uses the excluded bucket in the masked case.

Conditionally on the boundary, each internal edge is uniform because there are no bridges. Two are independent uniform unless their deletion disconnects G. By the cut proof the only exception isolates a boundary vertex in the cubic case. Then the two values s,t there obey

    d s + d′ t = T₀ − a_k v_{jk}

for nonzero d,d′. Since s is uniform conditional on the boundary and v_{jk} is marginally uniform in the raw experiment, the pair s,t is independent uniform **after averaging over the raw boundary**. For any partition the expected spoiled fraction is therefore O_m((E+B+1)²β)=O_m(b^(−2)). The chance that more than M/2 assignments are spoiled is o(1). This estimate is taken before excluding any boundary coincidences.

Now fix a boundary with B different eligible buckets and at least M/2 unspoiled assignments. Test these assignments using only hashes on the remaining buckets. For Z the number retained, E[Z]≥Mρ^E/2. Disjoint assignment pairs contribute at most E[Z]² to the second moment. For pairs sharing exactly j points, match a j-subset of the second edge set to a j-subset of the first in any order, at most binom(E,j)² j! ≤ E^(2j) patterns. With the first assignment fixed, the number of possible second assignments for pattern J is bounded by the fiber size in [the incidence calculation](GRAPH.md). Use ρ^(2E−j) for the retention probability of pairs with exactly this overlap. Thus

    Var(Z)/E[Z]² ≤ 4 Σ_{j=1}^E (E²/L)^j max_{|J|=j} r^(c(J)−1).   (5)

By (3), E=O_m(b²) and the assumed L, the terms inside the sum are at most (C_m/b²)^j for j≤b and at most r^(B/m) times this for larger j. The tail tends to zero since b log b dominates log r. Chebyshev gives o(1) failure uniformly over these boundaries. This also accounts for assignments that are permutations of the same points.

## Selection bias

It remains to transfer those estimates to the actual choices. For a fixed partition and input tuple with distinct entries, bound the probability of failure **together with** all counts ≥μ/2 and B different eligible buckets by summing over candidate boundaries. The selection weight on this event is at most (2/μ)^m per candidate. Drop the count indicators. For each remaining candidate the probability its B entries pass is ρ^B. The graph test for this particular candidate ignores their entire buckets, so its failure probability factors from that acceptance event. The combined factor times the number of raw boundaries equals

    (2/μ)^m ρ^B r^((h−1)m) = 2^m.

Use the raw average for excessive spoilage and the uniform bound (5) elsewhere. This proves the o(1) assertion. In particular there is no conditioning of unused hashes on the identities of adaptively chosen representations. No assumption on the distribution of three different hash outputs in one bucket has entered.

By averaging and Markov, with probability tending to one there exist simultaneous choices with an arbitrarily small fixed error on all the finitely many required slices. This statement concerns only the list. It holds before any labels are selected. The [evaluation and full-rank argument](THEOREM.md) spells out how to use it.

[Independent finite second moments](moments23.py) · [Results](moments23.txt)
