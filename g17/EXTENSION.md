# What carries over to growing arity?

Use the [unsigned affine model and notation](PROOF.md). Write q=2h and consider ℓ=h−2. The first uncovered length in G16 is h=m+2. At this boundary its exponent is

    m−3−δ,     δ=Σ_i (h−k_i).

The defect δ counts missing point classes relative to perfect pairings. A residual hyperplane touching K≥m−1−δ slots improves the exponent to at most −1, since its extra factor is n/r+n^(1−K). A residual equation with exactly two nonzero coefficients in some block also suffices by the sparse alternative in the proof. These criteria apply without perfect pairings. If a number of formal patterns is bounded by q^(q(m+1)), summing the per-pattern estimates still gives o(1) over all certified patterns for t≤cmR, m q log(2mq)=o(log R). Indeed the non-power factors are at most exp(O(mq log(2mq))), and the cap tail is counted once. For q=2m+4 it suffices that m³ log(2m)=o(log r).

Here are three sufficient conditions. Their conclusions hold for the stated families uniformly. They do not give the unrestricted all-witness draw law.

## 1. Two-slot spans

Suppose some i with 0<a_i<d satisfies U_i+U_j=F_r^d for every j≠i. After contracting i, every remaining block spans the quotient. Any independent collection of D₀−1 columns determines a hyperplane whose functional touches all m−1 remaining blocks. This strengthens G16 by m−2 powers of R.

For an explicit family take h=m+2 prime. On h positive and h negative row positions, let each slot match positive j with negative j+c modulo h, using m different shifts. The union of any two matchings is one cycle since the shift difference generates the cyclic group. Hence its incidence columns span the whole alternating orthogonal space of dimension 2h−1. A net tag projection means that the tag space contains a vector outside that space, so projecting the pair by D has rank d. Each initial slot has rank at most h−1 after projection. At ℓ=m it also has rank at least h−m>0. The criterion applies. Full-support tag patterns exist, for example m−1 positive-only tags, one per positive position until they are used, all remaining positive positions assigned to the first tag, and the last tag on all negative positions. Take r>h.

## 2. A short cycle on the tags

Here all slots are paired, ℓ=s=h−2, h≥m+2. As in the ten-row proof, use the positive and negative sides of the connected bipartite incidence graph. Fix a first matching. Make a multigraph on the ℓ tags, each of its h edges joining the tags of the endpoints of a matched pair. This graph has a cycle of length a≤4h/7, allowing a loop or two parallel edges. Its binary cycle space has dimension at least h−ℓ+1=3. In a three-dimensional subspace each edge appears in either zero or four of the seven nonzero vectors. Take a vector of weight at most 4h/7 and extract a simple cycle. Binary arithmetic here only locates a cycle.

Orient that cycle. On its matched pairs put opposite coefficients ±1 on the row endpoints, with signs chosen to give balance at each tag. All other rows get zero. This vector y annihilates the tags and the first slot, so it induces a functional on the quotient after the first contraction. If a=1 the two rows on a tag coincide in the first slot. Some other slot distinguishes them by minimality, so the sparse alternative applies.

For a≥2 the following test suffices.

* Every other matching has an edge from the selected positions to the outside. Thus y has a nonzero projection in each of those slots.
* The graph induced on the 2(h−a) outside positions by all matchings, including the first, is connected.

To see the hyperplane condition, consider any vector annihilating the tag columns, the first slot and all columns with zero y sum. On outside vertices it must be a common scalar times the alternating vector by connectivity. A tag absent from the cycle exists since a≤4h/7<h−2 for h≥5. Its active total forces that scalar to be zero. On the selected vertices the first matching forces opposite signs, and conservation on the simple tag cycle leaves exactly one degree of freedom. Thus the annihilator in the dual quotient is one-dimensional. Zero columns of the functional span a hyperplane, as required by (1).

**Counting the scope of this test.** Fix the tags, first matching and selected cycle before considering the remaining matchings. Count those m−1 matchings uniformly among independent permutations of h matched positions. This is a fraction of formal templates. The first condition can fail for a given matching only if the selected a positives are sent to the selected a negatives. For the second, put b=h−a. A disconnected outside graph has a component containing k≤b/2 whole first-slot pairs with no link to the other b−k outside pairs. Looking only at edges from its positives gives the upper bound

    (m−1)/binom(h,a) +
    Σ_{k=1}^{floor(b/2)} binom(b,k) (binom(h−b+k,k)/binom(h,k))^(m−1).        (2)

For 2≤a≤4h/7, b≥3h/7, h≥m+2 and log h=o(m) with m growing, (2) tends to zero. The first term is O(m/h²). The ratio inside the sum is at most exp(−k(b−k)/h)≤exp(−3k/14). Bound the binomial prefactor by h^k and sum a geometric series. This also gives a large class beyond q=2m+4 whenever the preceding probability growth condition holds. The combinatorial fraction uses all tuples of remaining permutations. Realized circuits can weight these tuples very unevenly. No conclusion about the aggregate probability of the exceptional patterns follows from (2).

## 3. A separate target constraint for two distinct matchings

At h=m+2, ℓ=s=m, suppose the slots consist of copies of just two distinct matchings, each appearing at least once. For m≥5 the following bound handles **all** such net circuits. A contraction can kill many blocks at once here. For example two equally sized groups of duplicate matchings leave at most ceil(m/2) touched slots, too few for the first criterion. The argument below conditions on the target relation instead.

Let g≤floor(m/2) be the size of the smaller group. The union of the two matchings is one alternating cycle by connectedness. If x_j is the sum of the g columns at edge j of the smaller matching, and z_j the sum at an intervening edge of the larger, the equations around the cycle read

    x_j+z_j=T_{a_j},     x_{j+1}+z_j=T_{b_j}.

Each x_j belongs to a fixed sumset S of size ≤n^g on the cap. Define d_j=e_{b_j}−e_{a_j} on the m tag coordinates. Then x_{j+1}−x_j=d_j·T and Σ d_j equals the projected dependence up to sign. Call that sum u. Because every tag is active, the graph of the d_j edges on tags has no singleton component. Its incidence rank is at least ceil(m/2). This follows by taking spanning trees of its components, and holds over the actual field. The d_j thus span at least two dimensions modulo u for m≥5. Their prefix sums have the same span modulo u since successive differences recover the edges. Pick two prefix sums independent modulo u.

For fixed tags the probability of u·T=0 is 1/r. Conditional on this, the two selected prefix differences of x values from one common start are independent uniforms in G. There are at most |S|³ possible ordered pairs of such differences. For each pattern, over all label choices and with the cap imposed the probability is bounded by

    (t)_m / r · min(1, n^(3g)/r²).

The R exponent of the second factor is at most −m/2. The first factor is at most (cm)^m. The same growth condition as above pays for all formal patterns. This argument even works on arbitrary fixed capped bases independent of the targets. For m=4 it applies whenever the indicated prefix rank modulo u is at least two. It does not assume that one observed target provides an independent label for each of its decompositions.

## Limits

The [arithmetic and construction tests](extension.py) verify selected ranks and costs and report [the counts](extension.txt). The full result through eleven rows is specific to m=3. For general m the uncovered part includes patterns with many repeated tags, a residual equation system failing the stated criteria and no proved small target projection. Mere abundance of easily certified formal patterns cannot close that gap. A next step is to bound the total mass of the exceptional configurations or exhibit an explicit frequent one.
