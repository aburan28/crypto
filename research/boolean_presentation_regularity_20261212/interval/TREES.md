# Which endpoints do the degrees and matching number determine?

For a tree, even the degree multisets on **each** side of the bipartition
together with the maximum matching size can miss a linear difference in
the upper endpoint. The lower endpoint is determined by these data.
This note uses the [interval theorem](README.md) and gives a written
proof. [trees.rs](trees.rs) checks the examples independently.

## The lower endpoint for every bipartite graph

Use only the q active vertices. Let ν be the maximum number of disjoint
edges, m the edge count, k the omissions and f = max(0, q − (2m − k)).
The minimum score and the maximum score for large budgets are

    L = max(ceil(f/2), f − ν)                 for every k
    H = q − ν                                 for k ≥ m.

Add 1 + m + s to each score for the actual threshold, where s is the
number of isolated vertices.

Here is the matching argument in full. Take a maximum matching. Start
at all unmatched left vertices, follow unmatched edges from left to
right and matched edges from right to left. An unmatched right vertex
cannot be reached. Otherwise swapping matched and unmatched edges on
a shortest such path increases the matching size. Thus the reachable
right vertices and the unreachable left vertices are all matched.
The two ends of each matched edge are either both reachable or both
unreachable, since a matched left vertex can only first be reached
along its matched edge. Take the reachable right vertices and the
unreachable left vertices. This picks exactly one endpoint per matched
edge and meets every edge, since every neighbor of a reachable left
vertex is reachable. It is a cover of size ν. No smaller cover can meet
the matching, so the maximum independent set has size q − ν.

Among any f vertices the larger color class has size at least ceil(f/2).
Removing the cover leaves at least f − ν independent vertices. For
f ≤ 2ν, take both endpoints of floor(f/2) matching edges and, if needed,
one endpoint of another. Independence permits at most one vertex per
pair. For f > 2ν, take all matching endpoints and any f − 2ν further
vertices. At most f − ν independent vertices can remain. This attains
both lower bounds in their respective ranges. Finally, every independent
set has degree sum at most m, giving the stated H for k ≥ m.

## Two nine-vertex trees

Write ij for the edge between i and j. Put 0,1,2,3 on the left and
4,5,6,7,8 on the right.

| Tree | Edges | Matching of size four |
| --- | --- | --- |
| A | 05, 07, 08, 14, 16, 24, 25, 34 | 07, 16, 25, 34 |
| B | 04, 05, 08, 15, 17, 25, 26, 34 | 08, 17, 26, 34 |

Both have sorted degrees (1,2,2,3) and (1,1,1,2,3). In both trees
the four leaves 3,6,7,8 are independent. Adding vertex 5 keeps the
set independent. The matching rules out any sixth vertex.

For each size j let C(j) be the least degree sum of an independent
j-set. For j ≤ 4 the leaves give C(j) = j. In A the five-set above
costs six, necessarily optimal since there are only four leaves.
In B the same five-set costs seven. A cost of six would require all
four leaves and one degree-two vertex. Each degree-two vertex in B
is adjacent to a leaf, excluding this possibility.

For k = 6 the score L is zero and H is the largest j with C(j) ≤ 6.
The full threshold intervals are therefore **[9,14]** and **[9,13]**.

## A linear gap with maximum degree three

For r ≥ 1 take r copies of A or r copies of B. Join vertex 2 of each
copy except the last to vertex 1 of the next. Reverse the colors in
alternate copies. In either family each joining edge increases the
degrees of two degree-two vertices to three, once per endpoint.
The resulting trees have identical degree multisets on each side,
9r vertices and 9r − 1 edges.

Use the displayed matchings in all copies to get 4r disjoint edges.
The five-sets avoid vertices 1 and 2, so their union is independent.
Its complement has size 4r and meets every edge. Thus the maximum
matching size is exactly 4r and the independence number is 5r.

For both families the costs at all sizes are

    C(j) = j                         for 0 ≤ j ≤ 4r
    C(4r + h) = 4r + d h             for 0 ≤ h ≤ r
    d = 2 for A and 3 for B.

Indeed at least h copies must contain five selected vertices to reach
4r + h. Each such copy costs at least d − 1 above its selected count.
Other copies cost at least their count. Joining edges cannot lower any
degree. Equality follows by taking the five-set in h copies and the
four leaves in the rest. These choices avoid every joining endpoint.

At k = 6r, f = 0. The lower threshold is 9r in both families. The
upper thresholds are 14r and 13r + floor(2r/3), a difference of
**ceil(r/3)**. The same formulas for C determine H at every other k.

## Reproduction and minimality

For each order n from two through eight and each smaller side size
a from one through floor(n/2), the first test enumerates all connected
(n − 1)-edge subsets of the complete bipartite graph on fixed sides
of sizes a and n − a. Every tree has a labeling of this form. The test
groups by unordered pair of sorted side degrees and matching size,
and compares the entire cost sequence by direct subset enumeration.
The respective counts are 1, 1, 5, 13, 114, 513 and 6,314. There is
only one tree of order one. No group differs through order eight,
and the test compares A and B explicitly. This finite minimality
claim concerns trees with the stated side data.

A second test computes minimum degree sums by a rooted-tree recurrence.
It separates inclusion and exclusion of the root and combines the
children by total selected count. It uses the entire tree without
referring to the nine-vertex blocks during the recurrence. Both families
agree with the formula at all sizes for r from 1 through 40.

```sh
rustc --edition 2021 --test -O -D warnings trees.rs -o /tmp/graph-trees
/tmp/graph-trees --test-threads=1 --nocapture
```
