# A graph for testing one weighted equation

Fix m≥3. Use an additive group of prime order r, identified with the additive field only for the proof. Let a=(a₁,…,a_m) be a base coefficient vector and w any test vector, all coefficients nonzero modulo r. Slots are freely assignable. A base row evaluates to T₀ on points and z₀ on candidate labels, a test row to T and z. The two tags can coincide.

For each input u_j of a proposed test choose m−1 boundary points v_{jk} in the list satisfying

    a₁ u_j + Σ_{k=2}^m a_k v_{jk} = T₀.

Thus the unobserved label of u_j can be represented formally by

    f(u_j) = (z₀ − Σ_{k=2}^m a_k c(v_{jk}))/a₁.                   (1)

If u_j is in the list and the row is eligible, this agrees with its assigned label c(u_j). We want to enforce Σ w_j f(u_j)=z whenever Σ w_j u_j=T, even if none of these u_j are in the list. No generator coordinates are used in constructing the list or evaluating its predicate.

## Signed equations

Use N stars on each side of a bipartition of stars. Each star has one center carrying a test row w and m leaves carrying base rows a. The leaves are indexed by j=1,…,m. Star centers have signs − on the first side, + on the second. Leaves have the opposite sign to their center. Give a center its signed multiplier ±1 and leaf j its signed multiplier ±w_j/a₁.

Connect center slot j to slot 1 of its own leaf j. For each pair (j,k), k=2,…,m, choose a perfect matching between the two sets of N stars and connect slot k of leaf j through that matching. Delete one whole star with positive center. Its m(m−1) former matching partners now have one open port each provided the matchings have no parallel star pairs. Attach v_{jk} to the corresponding open port. Each remaining vertex specifies a genuine row. Use a common point on both ends of every internal edge. The edge variables, before imposing membership, are unknown field elements.

Every internal contribution cancels after multiplying rows by their multipliers and summing. The two coefficients are nonzero opposites even if w and a have different totals. There is one excess negative center and one excess positive leaf of each index. The only compatibility condition on the right sides for a connected graph is

    (Σ_j w_j/a₁) T₀ − T = Σ_{j=1}^m Σ_{k=2}^m (w_j/a₁) a_k v_{jk}.   (2)

This is exactly Σ_j w_j u_j=T. If all internal points are in the list and all vertex rows use distinct buckets, apply the same cancellations to the candidate labels. Equation (2) on labels gives the desired test of (1).

Let G be the remaining graph, V its vertex count, E its internal edge count and B=m(m−1) its boundary size. Then V=(2N−1)(m+1) and 2E=mV−B. Multiplying each vertex equation as above and absorbing a nonzero factor into each edge variable gives the oriented incidence matrix. Its rank is V−1 for a connected graph over **any** field, by solving along a spanning tree after setting the other edges. The row sum is the only constraint. A compatible boundary admits

    M = r^(E−V+1)

internal assignments. If J is a set of j fixed edges and c(J) counts the connected components after deleting them, including isolated vertices, every fiber of this restriction is empty or has size r^(E−j−V+c(J)). In particular the values on any one or two specified edges are independent uniform if deleting them leaves the graph connected. This statement concerns the unfiltered assignments before membership. Cross-edge equalities in pairs of assignments are counted in [the sampling proof](SAMPLING.md).

[Finite signed checks](flow23.py) · [Counts](flow23.txt) · [Cut construction](CUTS.md)
