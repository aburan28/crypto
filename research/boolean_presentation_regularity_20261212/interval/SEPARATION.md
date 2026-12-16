# The sharp limiting gap for trees of maximum degree three

For a tree T let H(T,k) be the largest size of an independent vertex set
whose degrees in T sum to at most k. Compare two n-vertex trees with

- maximum degree at most three,
- identical pairs of degree multisets on the two sides of the bipartition,
  allowing the sides to be swapped, and
- equal maximum matching sizes.

Let Δ(n) be the largest absolute difference of H at a common integer
budget k ≥ 0, over those pairs. The [interval formula](README.md) adds
the same constant to both scores for n ≥ 2. This is therefore also
the largest difference in the upper degree thresholds. The lower
thresholds agree by the [matching argument](TREES.md). Budgets above
n − 1 add no new scores.

**Theorem.** For every n ≥ 1,

    Δ(n) ≤ floor((2n + 13) / 27).

Equality holds at n = 18h + 14 for every positive integer h. Moreover,

    lim Δ(n) / n = 2/27 as n tends to infinity.

The proof below is a written argument. The Lean interval theorem in
the parent change supplies the interpretation in terms of thresholds.
The extremal result here can be read entirely as a statement about H.

## Upper bound by exchanging vertices

Orders one and two give no gap. For n ≥ 3 the leaves are independent.
Write ℓ for their common count. Each tree has ℓ − 2 vertices of degree
three by the degree sum identity. A maximum independent set may be
chosen to contain all leaves. Replace any selected neighbor of a leaf
by all its leaf neighbors, then include any remaining available leaves.
This preserves independence and cannot decrease the size.

Assume A has a larger score than B at k. Write g for the positive
difference and d = g − 1. A set in B of size H(A,k) − d within budget
would contradict the difference. Since both trees attain k for k ≤ ℓ,
write H(A,k) = ℓ + x with x > 0. Necessarily k ≥ ℓ + 2x.

The trees have equal independence numbers by the bipartite matching
argument. In B take all leaves and x further vertices from a maximum
independent set containing them. Among the x further vertices, let b
have degree three and y have degree two, so x = b + y. Their set S,
including the leaves, has total cost

    ℓ + 3b + 2y = ℓ + 2x + b ≤ n − 1.

The inequality holds because each edge meets S at most once. We need
save at most b units of cost. If b ≤ 3d, removing min(b,d) of the
degree-three vertices saves enough, losing at most d vertices. Hence
b ≥ 3d + 1.

Let e count the vertices outside S of degree two whose two neighbors
are both among the b selected vertices of degree three. Count the 3b
edges out of those selected vertices at their other ends. Allow one
edge per outside vertex, two additional edges per outside degree-three
vertex and one additional edge for each of the e vertices. Thus

    e ≥ 3b − (n − ℓ − x) − 2(ℓ − 2 − b)
      = 6b + y − n − ℓ + 4
      ≥ 9b + 3y + 5 − 2n.

Set t = min(e,d). Pick t of these degree-two vertices. They are pairwise
nonadjacent and have at most 2t neighbors, all among the b. Remove
d + t selected degree-three vertices, including all these neighbors.
This is possible since 2t ≤ d + t ≤ 2d ≤ b. Insert the t chosen
vertices. The independent set loses d vertices and saves 3d + t.
Therefore b ≥ 3d + t + 1.

If e ≥ d, then b ≥ 4d + 1. From ℓ ≥ b + 2 and the cost inequality,
n ≥ 4b + 3 ≥ 16d + 7. If e < d, then e ≤ b − 3d − 1 and

    2n ≥ 9b + 5 − e ≥ 8b + 3d + 6 ≥ 27d + 14.

Both cases give 2n ≥ 27g − 13. In fact this argument only used equal
leaf counts and independence numbers for the two subcubic trees.

## A pair attaining the bound on an infinite sequence

Fix h ≥ 1 and now use b = 2h + 1 and ℓ = 3h + 3 for the construction.
Build two trees, each with 9h + 7 vertices. Each has ℓ leaves, ℓ
degree-two vertices and 3h + 1 degree-three vertices.

**Half A.** Start with a path on 3h + 1 vertices. Attach leaves to make
each original vertex have degree three. Subdivide h + 2 different path
edges twice apiece and another h − 1 edges once apiece. This is possible
since 2h + 1 ≤ 3h. A maximum independent set consists of all leaves and
one subdivision vertex on each of the b subdivided edges. Indeed all
original path vertices have a leaf neighbor, and after taking the leaves
at most one vertex per subdivided edge is available. The cost is ℓ + 2b.

**Half B.** Use centers numbered 0 through 2h. For each i from 1 to h,
add a vertex adjacent to centers 2i − 2, 2i − 1 and 2i. Consecutive
triples share one center, yielding a tree. Fill each center to degree
three with new paths of length two, each ending at a new leaf. This
uses 3b − 3h = ℓ paths. All leaves and centers form an independent
set of size ℓ + b. To see optimality take all ℓ leaf edges and match
each triple vertex to the odd center of its triple. These disjoint
edges rule out a larger independent set.

**Match the two color profiles.** For each type join two identical
halves by one edge at corresponding degree-two vertices. For A pick
the unused vertex on a doubly subdivided edge. For B any degree-two
vertex works. Color the halves oppositely. Each color class now has
counts (ℓ, ℓ − 1, 3h + 2) in degrees one, two and three. Both trees
have order N = 18h + 14. Their independence numbers are each
2ℓ + 2b by restriction to the halves and the exhibited sets, which
avoid the joining endpoints. Their matching numbers therefore agree.

Take k = 2ℓ + 4b. Doubled A attains its independence number. In doubled
B every neighbor of a leaf still has its own leaf. Replacing any such
selected neighbor by its leaf preserves size and decreases cost.
Consequently an independent set of size 2ℓ + j for j ≥ 0 costs at
least 2ℓ + 3j, since the remaining nonleaf candidates all have degree
three. Taking all leaves and any j centers attains this for 0 ≤ j ≤ 2b.
Thus the gap at k is

    2b − floor(4b/3) = ceil((4h + 2)/3) = floor((2N + 13)/27).

The last identity follows by taking h modulo three. This reaches the
universal upper bound for every such N.

## Extending the example to all orders n ≥ 32

Write n = N + t with N as above and 0 ≤ t ≤ 17. For t = 0 the preceding construction already suffices.
For 1 ≤ t ≤ 17 join a path of t new vertices to a spare degree-two vertex in each
doubled tree. Use an unused vertex on a second doubly subdivided edge
of A and a remaining degree-two vertex of B. These vertices lie outside
the displayed maximum sets. Either half can supply the vertex, so the
colors at the attachments can agree. The degree profiles still match.

Put p = ceil(t/2). Independence numbers increase by exactly p. Restricting
to the old tree and the new path gives the upper bound, and one can
add the p alternate vertices starting at the far leaf. These vertices
cost 2p − 1. Increase k by this amount. Both scores increase by at
least p, and this is optimal for A.

In B suppose s ≤ p new vertices are taken. They cost at least 2s − 1,
so the old vertices have at most k + 2(p − s) available even before
charging any increased degree at the attachment. By the cost bound
for doubled B this permits at most

    2ℓ + floor((4b + 2(p − s))/3) ≤ H(B,k) + p − s

old vertices. Thus the gain in B is exactly p too. The difference
persists. Since n − N ≤ 17 and the bound at N is attained, we have

    floor((2n − 21)/27) ≤ Δ(n) ≤ floor((2n + 13)/27)     for n ≥ 32.

Dividing by n gives the stated limit. This argument leaves the exact finite value
at other orders open.

## The first gap of two occurs at order 22

The finite upper bound permits a gap of two first at n = 21. We can
exclude this order using the equality constraints in the exchange proof.

Suppose n = 21 and g = 2. Then d = 1, b ≥ 4 and n ≥ 4b + 3, so b = 4.
If e were positive the exchange would force b ≥ 5. Thus e = 0.
The inequality e ≥ 9b + 3y + 5 − 2n forces y = 0. The budget is
exactly ℓ + 8, since at ℓ + 9 dropping one selected degree-three
vertex would suffice.

Write w = 20 − ℓ − 12 for the number of edges wholly outside S.
The incidence count allows at most

    (21 − ℓ − 4) + 2(ℓ − 2 − 4) = 13 − w

edges from the four selected degree-three vertices. We need twelve,
so w ≤ 1.

If w = 1 every outside vertex must use its entire allowance. Neither
endpoint of the outside edge can have degree three, since it would
lose one of its three allowed incidences. Both have degree two and
each has one neighbor among the selected degree-three vertices.
Replace one such neighbor by that outside endpoint and drop one
further selected degree-three vertex. This saves four units of cost
while losing only one vertex, a contradiction.

If w = 0 the set S and its complement give the two color classes.
All leaves and exactly four degree-three vertices lie on one side,
with every degree-two vertex on the other. A must have that same
profile. Reaching ℓ + 4 at cost ℓ + 8 in A requires all leaves and
four degree-two vertices. Both neighbors of each of those four must
be among the four degree-three vertices opposite them. This gives
eight edges on eight vertices in a tree, which is impossible.

For order 22 use two copies of each of the following halves.

- In A subdivide both edges of a three-vertex path twice. Attach
  one leaf at the left end, one at the original middle vertex and
  two at the right end. Join the two left ends.
- In B connect a hub to two centers. Give each center two
  new paths of length two ending at leaves. Join the two hubs.

Each color class has four leaves, four degree-two vertices and three
degree-three vertices. After taking all eight leaves, A has four
independent choices of one vertex from a pair. In B only the four
centers and two hubs remain, and each hub is adjacent to both its
centers. At most four of those six vertices can be taken, and all
cost three each. Thus both independence numbers are twelve, and
the two scores at budget 16 are twelve and ten.

## Exact values through order 33

| n | 1–8 | 9–21 | 22–33 |
| --- | ---: | ---: | ---: |
| Δ(n) | 0 | 1 | 2 |

The first range follows from the small-tree enumeration below.
For the middle range start with [the nine-vertex examples](TREES.md).
In both examples the independent set 3,5,6,7,8 avoids vertex 1,
which has degree two on the same side in both. Attach a path there
and increase budget 6 by the cost of the alternating path set as
above. A still attains its full independence number. To attain the
same size in B requires all five old vertices of a maximum set and
a maximum set on the path. The old set costs at least seven and the
path costs at least the added budget, which is impossible. For B,
the four old leaves together with the alternating path set suffice
to stay one below A. The exclusion at 21 and the finite upper bound
give the matching upper estimate.

For the last range use the 22-vertex pair. In A choose a spare
degree-two vertex on a subdivided edge. In B choose a degree-two
vertex on a pendant path. The two copies permit either color. The
same path argument as for the doubled construction preserves the gap
because each extra old vertex beyond the leaves costs at least three
in B. The upper bound is two throughout the range.

## Independent checks

The [Rust tests](trees.rs) check the 22-vertex pair and compute minimum cost at every size by a tree
recurrence. They group small trees by degree profiles and matching
size. Rooting at a leaf leaves a rooted tree with at most two children
per vertex. Enumerating unordered pairs of child trees includes every
possible shape. Repetitions of an unrooted tree do not change the
extrema. Direct vertex subset enumeration checks the recurrence through
order nine.

```sh
rustc --edition 2021 --test -O -D warnings trees.rs -o /tmp/graph-trees
/tmp/graph-trees --test-threads=1 --nocapture
```

The maximum gaps were zero at orders 2 through 8 and one at orders
9 through 14. At order 14 the enumeration covered 2,179 leaf-rooted
representatives. The finite upper bound can be loose, for instance at
order 8 where it permits one.

The construction test covers all 216 pairs with 1 ≤ h ≤ 12 and
0 ≤ t ≤ 17. It checks the color profiles, degree bound, independence
numbers, both scores at the displayed budget and the inequality at
every budget through n − 1. It also checks equality with the finite
bound at all twelve unpadded orders. Together the examples cover every order
from 32 through 247.
