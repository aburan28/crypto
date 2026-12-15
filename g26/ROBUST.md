# Robust projection under arbitrary removal of controls

This is a local proof for fixed m≥3. All probabilities are uniform in the prescribed point coding and fixed distinct nonzero tag points. The high probability limit is through odd primes r. Coordinates in the additive field F_r are for counting and rank proofs only.

## Population

Use [exactly the G25 pools](../g25/THEOREM.md). Set b=ceil(log₂ r), 2≤D≤r^((m−2)/(2m(m−1))), R=D^m, W=2R−1. Each of K=ceil(6 log₂ r)(E+m−1) independent pools keeps the points whose given injective codes in a prime field of size P=Θ(r) pass a random affine permutation cutoff of width w. Write

    w = ceil(P b⁶ (r/R)^(2/m)/r),   ρ = w/P,     N = rρ,
    U = KN,                         X = N^m W/r.

Here V=(2b²−1)(m+1), B=m(m−1), E=(mV−B)/2. Every pool covers the whole domain. For one or two distinct inputs the survival probabilities are ρ and w(w−1)/(P(P−1))≤ρ². No higher independence within a pool is assumed. Each anchor occurrence α=(pool,A) offers the shifts S={aD^k+e | |a|≤D, 0≤k<m, |e|≤1}, all parameters integral, at physical points A+sG.

A **raw control** here has m increasing pool addresses, one accepted anchor per address, tag i and sign σ, and integer residual |d|<R satisfying

    Σ A_j + dG = σT_i.

Use q=2 with both signs or q=3 with just +. There is at most one d for each tuple and signed tag. This interval is a subset of the G25 sumset. The expected number is JX, J=q·(# signs)·binom(K,m). Call the control separated when every pair difference of anchors avoids (S−S)G. On separation all legal shifts preserve physical distinctness.

Give each occurrence two independent formal coordinates c_α, λ_α. Test the equation Σ(c_α+s_αλ_α)=σz_i at the signed base-D digits of d, one per position. Also test each of the m−1 variants adding 1 to a slot other than the first and subtracting 1 from the first. Every shift belongs to S. All m tests hold exactly when

    λ_α agree on this tuple,       Σ c_α + d λ = σ z_i.             (1)

Use just this bundle per separated control. Let Y₀ be span{T} for q=2 and span{T,1} for q=3, using the field coordinates of the targets. These evaluations always work, by taking c affine in the anchor coordinate with the corresponding slope λ and intercept zero or the desired constant divided by m.

**Claim.** With probability 1−o(1) over the pools, simultaneously for every assignment (c,λ,z) with z outside Y₀, more than X/b¹⁴ separated controls violate (1). In particular deleting any ≤X/b¹⁴ controls still leaves exactly the unavoidable tag space. This asserts no lower bound on the rank of unused anchor columns.

## A distribution on ambient tests

Fix one signed tag, τ=σT_i. Use the [G23 graph](../g23/GRAPH.md) with unit weights, with the [proved cut properties](../g23/CUTS.md). It has V real vertices, E internal edges and B open ports on distinct vertices. A real vertex has degree m counting its port if any. A center asks for τ, a leaf for T₁. The bipartition signs ε sum to −1 on centers and m on leaves, with all ports positive. Close all ports to a single extra vertex ★, on the negative side. There are M=E+B edges now. Assign a **distinct** one of the K pools to every edge including all B new edges. This is possible for large b using the union of the blocks. The proof reuses these assignments across signed tags. A real vertex uses its incident pools in sorted order. The algorithm needs no graph description.

Choose u uniformly on Σu_j=τ. For each role j represent u_j by m−1 entries on its own boundary pools with sum T₁−u_j. A representation is uniform among accepted tuples in these pools when their count is ≥μ/2, where μ=N^(m−1)/r. Otherwise declare failure. Equivalently draw an independent table once for each pair (j,u), and use the same tables for every slice. For fixed u the count has mean μ and relative variance O_m(1/N+1/μ) by [the pair calculation](../g25/FLOW.md). Separation within a representation is unnecessary here. Each vertex touches at most one boundary entry.

At every real vertex v subtract a residual d_v in the interval from its required sum, using field coordinates. Require Σ ε_v d_v=0 as integers. Write C for the number of these choices. The symmetric interval convolution bound in [G25](../g25/FLOW.md) gives C≥W^(V−1)/V. For this boundary the raw internal completion count is

    A₀ = C r^(E−V+1).

Indeed the signed boundary sum is mT₁−τ. The signed incidence matrix on the connected internal graph has rank V−1. Require separation at every real vertex and acceptance of all internal edges. Declare failure if there are fewer than A₀ρ^E/4 such completions. Otherwise use a uniform one.

For every fixed compatible boundary this last failure has probability o(1) over the fresh internal pools. To recall the quantitative inputs to [G25's conditional estimate](../g25/FLOW.md), the separation loss is O_m(V |S|²/r). A two-edge cut fixes a sum at a boundary vertex and the difference remains uniform. For j coincident internal inputs, deletion into c parts costs at most V(r/W)^(c−1)N^(−j) per edge set in the normalized second moment. For j≤b use c−1≤2j/m. For larger j an extra r^(B/m) is absorbed by the tail of (O_m(b^−4))^j. This gives relative variance O_m(b^−2). The calculation conditions on the boundary alone. Also μ≥b^(6(m−1)). Averaging and Markov show that with high probability over the entire seed, each slice has o(1) failure mass over u, tables and completions, for example at most 1/b for large b except with probability O_m(1/b).

For a fixed seed each successful filling has mass at most

    2^(m+2)/Z,         Z = C r^(M−V) ρ^M.                         (2)

The boundary determines u. Multiply r^(−(m−1)), (2/μ)^m and 4/(A₀ρ^E). A full filling includes all residuals. The raw count on the closed graph is C r^(M−V), since the extra vertex has fixed unsigned demand mT₁−τ and the rank is V. Thus Z is the expected accepted count before separation. No concentration of the latter is being presumed.

## How concentrated can a local marginal be?

For real v, write F_v(a) for the number of accepted full fillings using the local control a at v, ignoring separation and all thresholds. In the next estimate sum over controls at v. The expectation is unconditional over the pools.

    E Σ_a F_v(a)² / Z² ≤ 2 V / X.                                 (3)

First, **every nontrivial cut of the closed graph has size at least m**. Look at the real vertices on the side away from ★. If they comprise all real vertices the cut has size B. Otherwise [G23's small-side proof](../g23/CUTS.md) bounds their internal cut below by m except for a singleton port vertex or its complement with cut m−1. In both exceptions at least one port on the side away from ★ adds a crossing edge.

A pair counted in (3) agrees on the m incident edges I_v. Classify it by the exact set of j further equal inputs at the same edge addresses. Fix the first filling. Delete all m+j marked edges and let c count the remaining components, including isolated v. For the second filling, in each component containing real vertices, the signed sum equation determines one residual modulo r after all others in it are set. The demand at ★ is fixed. Since W<r there is at most one legal last residual per such component. Put δ=1 if ★ is isolated and 0 otherwise. The number of residual vectors is at most W^(V−c+δ), even dropping the global integer condition. Incidence rank leaves at most r^(M−m−j−V−1+c) edge assignments per vector.

Divide by C r^(M−V), and charge the joint probability ≤ρ^(2M−m−j) relative to ρ^(2M). For one marked set the normalized contribution is at most

    V N^(−m−j) (r/W)^(c−1) W^δ
      = (V/X) N^(−j) (r/W)^(c−2) W^δ.

Every component is proper. Summing its original cut sizes counts each deleted edge at most twice. If ★ is isolated its cut has size B. Hence

    mc + (B−m)δ ≤ 2(m+j),          c−2 ≤ 2j/m − (m−2)δ.

The extra factor when ★ is isolated is bounded by W/(r/W)^(m−2)≤W²/r=o(1). This includes deletion of every edge. Now (r/W)^(2/m)/N≤b^−6 and M=O_m(b²). Summing the binomial bound gives (V/X)(1+b^−6)^M≤2V/X. This proves (3). Cross-address coincidences never invoke a third input of one hash.

## Uniformity in labels

Sum (3) over all real vertices and signed slices. Its right side is O_m(b⁴/X). By Markov, with high probability the sum of all the squared normalized counts is at most b⁷/X. Also assume the small failure masses proved above. For any set of h separated controls, even one chosen after seeing all the pools, (2), the union bound and Cauchy–Schwarz bound the success mass hitting the set on a slice by

    2^(m+2) √(V h b⁷/X).

For h≤X/b¹⁴ this tends to zero. In particular if the failed controls of some labels were so few, almost every ambient tuple on each slice would have a filling with only passing controls. This conclusion is simultaneous in the labels because the squared-count event contains no labels.

For these fixed labels, choose a single realization of the role tables making the sum of bad fractions on all slices o(1), by averaging. Here a tuple is bad if some representation is missing or no passing completion exists for its entries. Fill missing table values with a default in the functions below. Define

    f_j(u) = z₁ − Σ c_α       over the representation of (j,u).

On a passing completion the local slopes agree throughout, by (1) and internal connectivity. Multiply the equations by ε_v and sum. The residual term is zero by integer balance, internal anchor terms cancel and the boundary labels give

    Σ f_j(u_j)=σ z_i             on Σ u_j=σT_i.                     (4)

There are m possibly different functions. Let the largest exceptional fraction be η=o(1). On one slice translate any two slots j,k by +a and −a. Both equations hold with probability ≥1−2η. The two forward increments at independent uniform inputs agree with at least that probability, since m≥3. Each increment distribution therefore has an atom of mass ≥1−2η. The two atoms must coincide when 6η<1, since unequal atoms would bound agreement by 4η. This gives one modal increment A(a) for every role. For any a,b′ the three increment identities for a,b′,a+b′ hold together at suitable translated inputs by 6η<1. Thus A is additive, so A(a)=λa over the prime field. Taking an independent uniform step shows two independent values of f_j(u)−λu agree with probability ≥1−2η. Each role has a constant γ_j outside a fraction ≤2η.

Every slice has a passing tuple on all affine pieces since (2m+1)η<1. Hence σz_i=λσT_i+Σγ_j. In the signed case the intercept sum vanishes by odd characteristic. In both cases z belongs to Y₀, as required. This proves the claim without extending a sampled solution to every unused anchor.
