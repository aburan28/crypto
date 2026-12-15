# The twelve-row boundary

**Theorem under the [joint-count assumptions](JOINT.md).** With three unsigned independent affine slots on a full group of prime order r, R=r^(1/3), L∈[R,R+1) and t=O(R) independent uniform draws, the probability of a dependence with nonzero target projection on at most twelve rows is O(R^(−1/2))=O(r^(−1/6)). The row pool can include every decomposition. This is a local computer-assisted proof with reproducible enumeration and a second verifier. It has no outside review.

## Reductions

Use the notation q,ℓ,s,v,H,A,B,d and B₀ from the joint argument. By [G17](../g17/PROOF.md) lengths through eleven have total probability O(1/R). For q=12 the [G15 minor bound](../g15/HASH.md) gives O((t+t²)/r)=O(1/R) for s≤2 independently of base selection. For the remaining cases count the cap tail once. Every occupied column appears at least twice since a circuit has no zero dependence coefficients. Set δ=18−v. When ℓ<12 the exponent of B₀ is 4−ℓ−δ. For distinct tags the direct exponent is −6. The only remaining cases are

| ℓ | δ | Baseline exponent | Needed saving |
|---|---|---|---|
| 3 | 0 | 1 | More than one power of R |
| 3 | 1 | 0 | Any positive power |
| 4 | 0 | 0 | Any positive power |

If contracting slot i leaves a constraint whose restriction to slot j has just two nonzero coefficients, [G17's sparse argument](../g17/PROOF.md) gives a factor ρ=O(R^(−2)). In particular this applies if distinct rows on a common tag agree in any slot. They must disagree in another slot, and their difference survives the contraction. Here the contracted slot has positive rank since it uses at least five columns and ℓ≤4. If instead it leaves a mixed equation of G17's hyperplane type, the factor is n/r+1/n=O(1/R).

Let a_i be the rank of slot i in B, and p_ij the rank of the two slots together. For any slot with k_i classes, link the tags occurring in each class into a connected set, and let c_i count components of the resulting tag graph. Then a_i=k_i−c_i. Before differencing, the vectors common to the slot column span and the tag span are exactly the vectors constant on these components. Also the u entries on each component sum to zero because all complete classes cancel there. After contracting i the other two images intersect in dimension

    g_i = p_ij + p_ik − a_i − d.

If positive, taking a basis from one image and completing it from the other gives a mixed equation, as in [G17](../g17/PROOF.md). If every g_i is zero then 3d+Σ a_i is even, since it equals twice the sum of the three pair ranks.

For ℓ=3, s=3, no tag can be isolated, hence c_i=1 for every slot. At δ=1 the slot sizes are 5,6,6. We have 3d+Σ a_i=27+14=41, giving the required mixed equation. This covers the larger classes in the deficient slot without requiring the dependence to alternate.

## Paired slots

In both remaining cases δ=0. The rows are vertices of three perfect matchings. Edges force opposite coefficients. Over odd characteristic a circuit is precisely a connected bipartite union of these matchings, giving six positive and six negative rows with coefficients ±1. Non-bipartite components force zeros, and multiple bipartite components would allow smaller dependencies. Each tag total is an integer difference of occurrence counts of magnitude ≤6. The computation below is for sufficiently large primes. In particular r>4096 suffices for the classification. Small fields can change the active support.

Fix one matching as the identity from positive to negative positions. Write p,q' for the two other permutations. Connectedness means the group they generate acts transitively on the six indices, which is checked by closing the orbit of one index. Simultaneous renumbering of the first matching's six edges, relabelling of tags, exchange of the two sides and exchange of the remaining slots preserve the relevant existence tests. There is no probabilistic assumption about the distribution of the permutations.

### Four tags

Each a_i is 4 or 5 because at least three tags are active and each component with active tags contains at least two. A singleton tag component would mean all its rows are paired internally in that slot, already covered by the sparse argument. If all a_i=5, then 3d+Σ a_i=24+15 is odd. Otherwise choose a disconnected first slot, with a₀=4. In the absence of a singleton it splits the tags into two pairs with opposite, nonzero totals, and all four tags are active. A loop also gives the sparse argument. Thus every edge is oriented between tags 0 and 1 or between 2 and 3.

For all three g_i to vanish one needs a₁=a₂=a in {4,5}, p₀₁=p₀₂=6 and p₁₂=a+2. This follows by summing and subtracting the three equations and using integrality. No two matchings can be identical with these ranks. [four.py](four.py) enumerates the remaining choices.

1. Take the smaller tag pair to occupy j=1,2,3 edges. Choose both counts of forward orientations, avoiding equal forward and reverse counts in either pair. Sorting the resulting directed edges gives 36 choices including some equivalent ones.
2. For each other loop-free matching compute a_i and p₀ᵢ. For a pair of matchings with c alternating cycles, the incidence rank before projection is 12−c. Adding the four tag columns increases it by the rank of the c alternating tag totals, since the cycle vectors span the left kernel. Subtract four for the projection.
3. Combine distinct matchings of equal a with p₀ᵢ=6 and connected union. The [complete counts](four.txt) leave 264 combinations, all with a=4 and p₁₂=8. The required rank would be six. No exception survives.

The cycle-total matrix has row sum zero and rank at most three. Each row has Euclidean norm at most 6√2. Its nonzero minors of order ≤3 have absolute value <1000 by Hadamard. Thus the modular rank computation at 10007 transfers to every large prime. [The direct verifier](verify.py) reconstructs the orientations from all ordered words and checks ranks on the original tag differences at 1000003, without using the cycle formula for those ranks.

### Three active tags

A matching edge on one tag was already handled. If two distinct rows agree in two slots, their difference has the form T_a−T_b=x−y from the remaining list. The two tags must be distinct. The form e_a−e_b is independent of u since all three u entries are nonzero. For each fixed ordered tag choice the probability of u·T=0 and this additional constraint is ≤n²/r² for any fixed capped lists. Union over the three slots, six oriented tag differences and at most 13² integer choices for u (its entries sum to zero). The bound is O(t³ n²/r²)=O(1/R). This avoids paying separately for each way to complete the other rows.

We can now assume the three matchings have disjoint edges and every edge joins different tags. Each a_i=5 and the residual rank after one contraction is four. [pairs.py](pairs.py) uses the following finite reduction.

1. Enumerate multisets of six directed edges between three tags. Require all signed tag totals nonzero. Quotient by tag permutations and simultaneous reversal of all edges. There are 25 representative first-slot words. Sorting the first edges is allowed since the two other matchings are still completely free.
2. Enumerate each unordered pair of other permutations satisfying the restrictions and connectedness. The test covers 36,446 cases, with some redundant representatives.
3. To contract matching p, assign weights f_j on its positive endpoints and −f_j at the corresponding negative endpoints. Tag balance means the vector of six f_j lies in the kernel of the directed tag incidence matrix. Take a four-dimensional basis. Another matching q' projects to columns with entries f_j−f_{p⁻¹(q'(j))} on these basis vectors. This is a full residual system since the tag differences have rank nine and contracting p removes five dimensions.
4. For each of the other two blocks, look for two coordinates that agree on a basis of its right kernel. Their difference then lies in the row space, giving the sparse saving. Across the three choices of contraction this certifies 36,410 cases.
5. For the remaining 36, choose two further pivot columns, leaving two dimensions. Find four disjoint proportional pairs, each using one column per remaining slot. The first two directions and the last two must each be independent in the plane. The [stored certificates](pairs.txt) give the two permutations, contraction, pivot positions and all four pairs for every such case. Coordinates are zero-based, ordered by surviving slot then positive position. Every case passes. With D=2, B₀=O(R), [equation (2)](JOINT.md) gives O(R^(−1/2)) per pattern.

**Transfer and independent verification.** The tag incidence has rank two. Independent pivot edges form a spanning tree, so the free-variable basis is formed by fundamental cycles with entries 0,±1 over the integers. The residual entries are at most two in magnitude. Minors of order at most four have magnitudes ≤4⁴. Appending a unit difference for a sparse row-space test increases this bound to at most 4⁴√2. Pivot independence, proportionality after projection, and independence of quotient directions are rank tests on these same columns. The certificate field 1009 therefore suffices and the classifications hold for r>4096. No real-valued approximate rank threshold is used.

[verify.py](verify.py) independently forms the first words from the ordered 6⁶ possibilities, recursively places both other matchings, and tests connectedness by searching for a common invariant subset. It removes each generated case exactly once while checking all certificates by ranks of the **original** matrices of differences from the last occurrence of each tag. For the double certificates the original contracted columns plus the two pivots must span rank seven. Either member of a pair raises the rank to eight, both together still give eight, and two directions of a basis raise it to nine. These direct difference rows have norm ≤√6 and rank at most nine, so their minors also have magnitude below 4096. [Verification counts](verify.txt) include support changes in small characteristics. This proves the classification by finite computation independently of a guess about which templates are typical.

Summing the displayed bounds over the fixed finite classes and including cap failure gives the theorem. In particular all-witness selection can benefit from larger dependencies, and none of these upper bounds forbids a small number of short successes at finite size.

## Finite envelopes

[growth.py](growth.py) uses 2^(b−1)≤r<2^b, R≤2^ceil(b/3), t≤3cR and the [G16 partition sum](../g16/PROOF.md). It increases the few-active cutoff to twelve and retains G17's correction at ten. For q=12 put K=Σ_k S₂(12,k)n^k, P=S₂(12,6)n⁶, J=3P² S₂(12,5)n⁵, where S₂ disallows singleton blocks. For ℓ=3 replace K³ by

    (K³−P³−J) + J(n/r+1/n) + P³ρ.

These terms cover defect ≥2, defect one, and the paired sparse cases. For ℓ=4 use (K³−P³)+P³(n/r+1/n+ρ). These expectation bounds count ordered patterns and divide by 12! for distinct tagged rows. The two-tag-difference union bound above is added separately. So is the probability term

    36·6 · sqrt( (t)_3 ρ n^11 / r³ · (1/r+1/n²)² ).

This last union uses the 36 representative words and up to six slot permutations. Tag injections already include all renamings. Reordering rows, renumbering columns within slots or exchanging bipartite sides does not change existence. No factorial division is made on this probability term. The square root is rounded up to a power of two. Recombined powers of n are nonnegative before substituting the upper bounds. [Exact output](growth.txt) includes both informative and vacuous cases.
