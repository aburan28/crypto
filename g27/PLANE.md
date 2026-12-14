# A uniform graph and the price of conditional completion

Let t≥3 be prime, m=t+1. The small field F_t below indexes a graph. It has no relation to the group coordinate field F_r or the curve field F_p. Use the t² affine points and t(t+1) affine lines as the real vertices. Include vertical lines. An edge is an incident point-line pair, also called a flag. The graph G is connected since two distinct points have a common line and each line contains points. Its counts are

    V=2t²+t,       E=t²(t+1),       B=t(t+1),       K=E+B=t(t+1)².

A point has degree m. Each line has degree t and receives one open port, giving degree m. Closing all B ports to a single extra vertex ★ gives the graph H. The K edges of H have independent pools. The m edges at a real vertex specify its ordered list of pool addresses by sorting in a fixed indexing. Distinct vertices have distinct address lists, since any two vertices have at most one common edge. Constructing all lines, incidences and the lists costs polynomial time and bits in m. There is no search for a favorable graph.

Give positive bookkeeping signs to lines and negative signs to points. Choose one point as the test vertex. The remaining vertices have total sign B−(t²−1)=m. For each signed target τ=σT_i impose that test sum there and the common sum T₁ everywhere else, before subtracting any residuals. Thus the signed demand on real vertices is mT₁−τ. The boundary lines split into m roles of t lines each by direction. This is exactly the demand obtained from m representations with sums T₁−u_j when Σu_j=τ. A bookkeeping sign does not change which target sign a vertex tests.

## Open graph

The invertible affine maps of F_t² act transitively on flags. Given a point and one of its lines, translate the point to zero, take a nonzero line direction as the first basis vector and extend it to a basis. Map this basis and the origin to the desired ones. For any fixed spanning tree, a uniform affine image therefore contains every particular edge with the same probability

    α = (V−1)/E = (2t−1)/t² = 2/m + (m−2)/(m(m−1)²).

For every subset J of j edges, let c be the number of components of G after deletion, counting isolated vertices. Each image tree has at least c−1 edges in J since it connects these components. Taking expectations gives

    c−1 ≤ α j.                                                   (1)

This holds for all j, including j=0 and j=E with equality. The distribution on trees is used only to prove (1). There is no arity-dependent constant in the inequality.

**Small cuts.** Every nontrivial cut of G has size at least t. Take a crossing flag and change coordinates to the origin and the line y=0. In addition to that edge there are t−1 pairwise edge-disjoint alternative paths between the same endpoints. For i≠0 use the line through (0,0) and (i,1), the point (i,1), the vertical line x=i, the point (i,0), and then y=0. These paths share no edges and avoid the direct edge. Each must cross the cut. Even at t=3, no pair of deleted edges disconnects G. The t=2 plane has a degree-two line and is deliberately excluded.

## Closed graph

On the side of a nontrivial cut away from ★ let a be the number of lines and h the number of points. If a≥m the edges to ★ already suffice. When a<m and h>0, at least a+h(m−a) edges leave since each point has m distinct neighbors. When h=0 the cut size is am≥m. Hence every proper component has original cut size ≥m. The singleton ★ has cut B.

Fix a real vertex and delete its m edges plus j additional edges. If c components remain and δ indicates isolation of ★, summing those original cuts yields

    mc+(B−m)δ ≤ 2(m+j),          c−2 ≤ 2j/m − (m−2)δ.             (2)

The subtraction in (2) pays for the component containing no real residual variable. This is a different graph and a different exponent from (1).

## Why the extra term over 2/m matters

Write W for the number of legal consecutive residuals at a vertex, N for the expected accepted population of one pool. In the [conditional completion calculation](PROOF.md), for a fixed compatible boundary the expected internal count even before separation is at most

    W^(V−1) r^(E−V+1) (N/r)^E = (N/(r/W)^α)^E.

The count of balanced residual vectors is at most W^(V−1) by fixing one residual last. Thus even existence for that boundary has vanishing probability when this last expression tends to zero. With N=b^C (r/W)^(2/m) at any fixed C and t of order (log b)^(1/4), the extra exponent α−2/m dominates the polynomial cushion because (α−2/m) log(r/W) is of order b/t². The expected count vanishes. This rules out a direct reuse of the G26 density on this smaller graph. It says nothing about all possible graphs, a union over many boundaries, or other projection proofs. Raising the density to b¹⁶(r/W)^α still gives the [desired asymptotic time](COSTS.md).
