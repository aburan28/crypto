# Uniform robustness of the tag projection

Use the [affine-plane graph](PLANE.md), t≥3 prime, m=t+1≤b/8 for b=ceil(log₂ r), r an odd prime. All constants in this proof are absolute for all sufficiently large b. Work in a cyclic group of order r with generator G₀. Identify points with coordinates in F_r only in the proof. Fix either two distinct nonzero targets with signs ± or three distinct nonzero targets with sign + only. Let q be the number of targets. There are at most four signed slices.

## Parameters and statement

For binary shifts put R=2^m, W=2R−1 and use the G26 shifts S={0,±1} together with ±2^k+e for 0≤k≤m and e∈{−1,0,1}. Alternatively take R=W=1, S={0} and drop all slope variables. Write I=[1−R,R−1] on the integers. In both versions W²/r≤8r^(−3/4) and |S|≤9m. Use any prescribed injective codes into a prime field of size P comparable to r and larger than the code range. Give each of K edges of H an independent uniform affine permutation of that field. Keep the anchors whose images are below w, with

    N₀ = b¹⁶ (r/W)^α,      w = ceil(P N₀/r),    ρ=w/P,    N=rρ,
    U=KN,                  μ=N^t/r,              X=N^m W/r.

Here α=(2t−1)/t², 2/m≤α≤5/9. Thus N₀≤N<N₀+1<r eventually. We have N≥b¹⁶, μ≥b^(16t) r^(1−1/t)/W^(2−1/t)≥r^(1/3) eventually, and X≥b^(16m). A single input survives with probability ρ, and two distinct inputs of one pool survive with probability w(w−1)/(P(P−1))≤ρ². Different addresses are independent even for identical physical inputs.

A pattern is the ordered list at a real vertex with its requested signed target. Only the test vertex varies the target, giving J=V−1 plus the number of signed slices, so J≤3m². A raw control uses one accepted anchor per incident edge at this vertex, with

    Σ A_j + dG₀ = σT_i,              d∈I.

The residual is unique. Call a control separated when each pair of anchors has difference outside (S−S)G₀. The occurrence index β is the edge address and anchor, so equal physical points at different addresses may have different labels. In the binary version test one row for the signed binary digits of d, then m−1 rows transferring one unit from slot one to another slot. They all have distinct physical entries on separated controls. With formal coefficients (1,s) for an occurrence shifted by s, the m equations on intercepts c, slopes l and tags z say precisely

    l agrees on the tuple,          Σ c_β + d l = σ z_i.             (1)

Indeed the differences give the equalities of slopes. For S={0} use just the intercept equation. The unavoidable tag space Y₀ is span{T} for signed tags, span{T,1} for positive tags. True point coordinates give T with unit slope, and a constant 1/m at all anchors with slope zero supplies the positive constant.

**Claim.** With probability 1−O(b^−3) over the K seeds, simultaneously for every (c,l,z) with z outside Y₀, more than X/b¹⁸ separated controls violate (1). For unshifted controls the same claim holds with l omitted. The counts and failure bounds below are uniform in the fixed targets and coding.

## Representations and completion thresholds

On the signed slice τ=σT_i choose a uniform ordered m-tuple with Σu_j=τ. For role j use its own t boundary pools, one per line of that direction. For input u seek a tuple of accepted points summing to T₁−uG₀ in group notation, with u interpreted as a field coordinate. For this count separation among the t entries is irrelevant. They touch distinct vertices.

For any fixed u the count has mean μ. Two raw tuples with j matching addresses, 1≤j<t, have at most binom(t,j) r^(2t−j−2) choices, by the private variable in each equation. For exactly j matches the joint probability is at most ρ^(2t−j). At zero matches the covariance is nonpositive and the diagonal costs ≤μ. Hence the relative variance is at most

    (1+1/N)^t − 1 + 1/μ ≤ 2t/N + 1/μ.

Require a count at least (1−1/m)μ. Failure for any of the m specified inputs costs at most m³(2t/N+1/μ)=O(b^−12) by Chebyshev and union. When available, choose a uniform representation. Use independent choices for every (role,input) in a simultaneous table across all slices. This table exists only for the proof.

For any compatible fixed boundary, impose the real demands from [the graph](PLANE.md) with residuals d_v∈I subtracted, subject to Σ ε_v d_v=0 over the integers, where ε is the bipartition sign. Let C be the number of such vectors. We have

    W^(V−1)/V ≤ C ≤ W^(V−1).

The lower bound uses that a convolution of symmetric integer intervals has its peak at zero, by differencing consecutive sums, and support size at most VW. The upper bound sets one variable last. The bounds include W=1. For each residual choice the oriented internal incidence matrix has rank V−1 by solving on a spanning tree. Thus the raw internal count is A₀=C r^(E−V+1). Uniform internal values on any two distinct edges are independent for fixed residuals because deleting these edges keeps the graph connected. No vertex sees two boundary entries. Consequently local separation excludes a fraction at most

    V binom(m,2) |S|²/r ≤ 81m⁶/r.

In this count require separation at every vertex. The accepted count L has mean ≥A₀ρ^E/2. Given a first raw completion, pin j matching internal inputs of a second one. If deletion leaves c components, each signed component sum fixes one residual modulo r. Each has at most one admissible last value since W<r. The remaining incidence rank gives at most W^(V−c) r^(E−j−V+c) second completions. The normalized pair cost for each exact matching set is at most 4V (r/W)^(c−1) N^−j. Only pairs of inputs occur in a pool. The zero-match term is bounded by the square of the mean using the separated population itself. From (1) in [the graph proof](PLANE.md),

    Var(L)/(E[L])² ≤ 4V ((1+b^−16)^E − 1) ≤ 8VE b^−16 = O(b^−11).

Demand L≥A₀ρ^E/4. The conditional failure is O(b^−11), uniformly in the boundary, since the internal pools have yet to be exposed. When successful, choose a uniform separated accepted completion. The conditional estimates are taken before imposing any event on all the seeds. Averaging over the slice and tables and then using Markov, with exception O(b^−7) over all seeds, every signed slice has failure mass at most b^−4.

## The cost of pinning a control

For any fixed seed a successful full assignment, including its residuals, has mass at most

    r^−t ((1−1/m)μ)^−m · 4/(A₀ρ^E) ≤ 16/Z,
    Z=C r^(K−V) ρ^K.

The boundary determines the ambient inputs. The product loss is bounded by (1−1/m)^−m≤4. To see the normalization, B=mt and m−t=1, so r^t μ^m A₀ρ^E=Z. The closed graph H has rank V with fixed demand mT₁−τ at ★. Thus Z is the expected number of accepted full assignments before separation, with no assumption of concentration for that variable.

At each real vertex v let F_v(a) count all accepted closed assignments using local control a for this slice. Ignore separation and thresholds for this upper bound. Two such assignments at the same a agree on the m incident inputs. Fix the first, then classify the pair by j further exact matches. If deletion of those m+j edges leaves c components, and δ indicates an isolated ★, at most

    W^(V−c+δ) r^(K−m−j−V−1+c)

second assignments remain. All components except the possible singleton ★ have a real residual variable. Divide by C r^(K−V) and charge relative probability ρ^(−m−j) as in the open graph. For a fixed matched set the contribution to the normalized squared count is at most

    (V/X) N^−j (r/W)^(c−2) W^δ.

Using (2) in [the graph proof](PLANE.md), an isolated ★ gives the additional factor W/(r/W)^(m−2)≤W²/r≤1. Also N≥b¹⁶(r/W)^(2/m). Hence

    E Σ_a F_v(a)² / Z² ≤ (V/X)(1+b^−16)^K ≤ 2V/X.

The expectation is unconditional. Sum over at most four slices and all V real vertices and apply Markov. Except with probability ≤8V²/b⁷=O(b^−3), this sum of squared normalized counts is ≤b⁷/X. This step does not condition on the success of the open graph. Intersect the two high-probability events.

## Simultaneity and stability

On that seed, for any set of h bad separated controls the mass of successful assignments touching them on a slice is at most

    16 √(V h b⁷/X)

by the mass bound, union and Cauchy–Schwarz. This allows arbitrary choice after all seeds. If h≤X/b¹⁸ this is ≤16√2 b^(−9/2). Take any fixed candidate labeling with at most that many failing controls. Averaging over the same role tables across all slices now gives a single realization for which the sum of fractions with missing representation or no passing completion is at most

    η = 4 (b^−4 + 16√2 b^(−9/2)).

Indeed the event of no passing completion forces failure or a bad control for every sampled completion. This selection may depend on the labels. It is not an advice table in the algorithm.

For each role define f_j(u)=z₁−Σc_β on the chosen representation, with arbitrary default if missing. On a passing completion the slopes agree throughout by connectivity. Multiply (1) by the bookkeeping signs and sum. The residual coefficient vanishes, internal terms cancel, and the boundary gives Σ f_j(u_j)=σz_i, outside an exceptional fraction ≤η on each signed slice.

For completeness, on one slice translate slots j,k by +a,−a. The two equations hold together with probability ≥1−2η, and the increments are evaluated at independent uniform inputs since m≥3. Thus each forward increment distribution has an atom of probability ≥1−2η. Different such atoms would give agreement ≤4η, so they agree for every role if 6η<1. Call the common value A(a). For any two steps the increments of the two steps in succession and their sum agree with their modes somewhere by the same union bound. Thus A is additive and A(a)=λa over F_r. A uniform independent step shows that two independent values of f_j(u)−λu agree with probability ≥1−2η. Each role has its own constant γ_j off a fraction ≤2η.

Since (2m+1)η<1 uniformly for large b, each slice has a passing tuple on all these affine sets. Thus σz_i=λσT_i+Σγ_j. Both signs force the intercept sum to zero for signed tags. This is exactly membership in Y₀ and proves the claim.
