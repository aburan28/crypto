# Cut bounds for the graph of equations

Fix m≥3, put b=ceil(log₂ r) and take N=b². For all sufficiently large b the [graph](GRAPH.md) can be chosen with the following properties. Write B=m(m−1), V=(2N−1)(m+1), E=(mV−B)/2, and let c(J) be the number of components after deleting the internal edge set J. For j=|J|,

    c(J)−1 ≤ 2j/m                       when j≤b,
    c(J)−1 ≤ 2j/m + B/m                 for all j.                (3)

G is connected, has no bridge and every cut of size two isolates a single vertex with a boundary port. This last case can occur only for m=3. The graph is a proof device. None of its vertices are inserted into the Boolean search predicate.

## Existence by random matchings

Take the D=B matchings of the star indices independently and uniformly on N indices per side. Temporarily keep the star that will be deleted. Call the resulting D-regular bipartite multigraph on **star indices** Q. We give the estimates needed here directly. Related general work on random lifts includes [Bordenave and Collins](https://arxiv.org/abs/1801.00876). We use no eigenvalue estimates.

**Simplicity.** With probability bounded below by a positive constant depending only on D, Q is simple. Given i earlier disjoint matchings, the next permutation must avoid i forbidden cells per row and per column. For any fixed h the number of ordered choices of h forbidden cells on distinct rows and columns is (iN)^h+O_{i,h}(N^(h−1)). Each such ordered choice occurs with probability 1/(N)_h where (N)_h is the falling factorial. The factorial moments of the number of hits thus tend uniformly to i^h. Odd Bonferroni truncation of inclusion-exclusion and then a sufficiently large fixed truncation order give a lower bound e^(−i)/2 for all large N. Multiply over the fixed number of steps, with the first permutation free.

**Small cuts on indices.** For t a sufficiently large fixed constant or a fixed constant times b, with probability 1−o(1) every cut of size ≤t in Q has a side of size O_D(t). Indeed for a side of size k on one shore and l on the other, |k−l|≤t. Each matching must take the k-set to a set whose symmetric difference from the l-set has size ≤t. For these fixed shores the chance is at most

    [ (t+1) N^t / binom(N,k) ]^D.

Union over the two sets and their sizes. Since binom(N,l)≤N^t binom(N,k), the contribution from min(k,N−k)≥C t is at most

    (N+1)² (t+1)^D N^((D+1)t) / binom(N,ceil(C t))^(D−2).

For a sufficiently large fixed integer C this tends to zero in both regimes. For example use C=20, t integral, D≥6 and N/(Ct)≥N^(1/3) eventually. Monotonicity up to N/2 and binom(N,Ct)≥(N/(Ct))^(Ct) suffice. This proves the assertion since the two sizes differ by at most t.

**Transfer to G.** In a cut with at most s internal edges in G, at most s stars are split because their internal spokes form trees. Take the set of complete stars on one side and put split stars and the deleted star on the other. The corresponding cut in Q has size ≤s+D(s+1). Therefore for s=b and for s=B, every such cut in G has a smaller side of at most C_m s vertices, with a fixed C_m. We use this statement only for these two s, so their simultaneous probability still tends to one. It concerns small cuts even if the graph has not yet been proved connected.

**Local structure.** Take a fixed integer R larger than the last bound C_m B. With probability 1−o(1), every connected subgraph of Q with at most R vertices has at most one cycle. For any fixed v≤R, a configuration of v vertices with v+1 specified distinct colored edges has O(N^v) placements and probability O_D(N^(−v−1)) per placement. Inconsistent matching specifications have probability zero. Only finitely many patterns occur. Moreover the radius R+2 neighborhood of the particular star to be removed is a tree with probability 1−o(1). In a breadth-first exposure of a bounded number of matching edges, every unexposed neighbor is uniform among N−O_{D,R}(1) possibilities and avoiding previously seen vertices fails with probability O_{D,R}(1/N) per step. Already exposed edges are followed only once.

Intersect these high-probability events with simplicity. Fix one resulting Q. Expanding stars into trees cannot add a cycle to a connected subgraph beyond the cycles in its projection to Q. Formally, inside the touched stars add any missing spokes and centers and contract those trees. The cycle count of the original connected subgraph is at most that of this enlargement. Consequently every connected set of at most R vertices of G induces at most one cycle, and if it contains a boundary vertex it is a tree with just one boundary vertex. The latter follows from the tree neighborhood in Q before deletion. Two different affected stars at bounded distance after deletion would yield a second path between neighbors of the deleted star. Simplicity makes the boundary vertices distinct. G is simple and bipartite.

## From local structure to the partition inequality

Write ∂W for the set of edges leaving W. A connected set of v≤R vertices has |∂W|=mv−d−2e, with d its number of boundary ports and e its internal edge count. In the tree case this is at least (m−2)v+1, and for a unicyclic set at least (m−2)v, with v≥4 and d=0. Thus the cut has size at least m except possibly for a single boundary vertex, whose degree is m−1. The conclusion for arbitrary smaller sides of cuts of size ≤B follows by summing over connected pieces. This proves connectivity and the assertions about one- and two-edge cuts.

Consider the c components of G after any j deletions, with c≥2. Summing their original cut sizes costs at most 2j. At most B components can have cut size less than m through a singleton boundary vertex. At most one further component could be the complement of such a singleton. In that case c=2 and j≥m−1, so (3) holds directly. Otherwise 2j≥mc−B. This proves the general estimate.

If j≤b there must be a component of size greater than V/2. Otherwise group components to form a union of size between V/4 and 3V/4, contradicting the cut bound O_m(b) since V grows quadratically in b. If the large component's original cut has size at least B, it pays for all the possible unit deficits of the other components. Otherwise its complement has fewer than R vertices. In that complement each connected piece in the **original** graph has at most one boundary vertex and at least one edge back to the large component. Thus its cut again pays for every possible singleton deficit. Summing gives 2j≥m(c−1), as claimed.

[Exhaustive small cuts](graph23.py) · [Results](graph23.txt) · [Weighted rank tests](flow23.py)
