# Exact separation at every order

Let H(T,k) be the maximum size of an independent set in a tree T
whose vertex degrees sum to at most k. For n ≥ 1 let Δ(n) be the
maximum of |H(A,k) − H(B,k)| at a common nonnegative integer k over
pairs of n-vertex trees with

- maximum degree at most three,
- identical degree multisets on corresponding sides of a bipartition,
  up to swapping the sides, and
- the same maximum matching size.

**Theorem.** For every n ≥ 1,

    Δ(n) = floor((2n + 10)/27).

Equivalently, a positive gap of g first occurs at order
ceil((27g − 10)/2). The first six orders are 9, 22, 36, 49, 63 and 76.
The [interval theorem](README.md) transfers this to the difference
of upper degree thresholds. The formula refines the [asymptotic result](SEPARATION.md).
This is a written proof about trees. The Lean modules in the parent
change establish the interval interpretation.

## A stricter incidence count

Use the notation and inequalities from the [exchange proof](SEPARATION.md#upper-bound-by-exchanging-vertices).
For a gap g ≥ 2 assume A has the higher score. Put d = g − 1 and
b₀ = 3d + 1. Suppose for a contradiction that

    2n < 9b₀ + 8 = 27g − 10.

Write ℓ for the common leaf count. The set S in B has size H(A,k)
and includes all leaves, b degree-three vertices and y degree-two
vertices. Write e for the number of outside degree-two vertices with
two neighbors among the b. The exchange argument gives

    b ≥ b₀ + min(e,d),     n ≥ 4b + 3,     e ≥ 9b + 3y + 5 − 2n.

If e ≥ d then 2n ≥ 32d + 14 ≥ 27d + 17, impossible for d ≥ 1.
Otherwise e ≤ b − b₀ and
2n ≥ 9b₀ + 8(b − b₀) + 5. Therefore b = b₀ and e = 0.

Let w = n − 1 − ℓ − 3b − 2y count edges wholly outside S. Count
edges from the b vertices at their other ends. With e = 0 an outside
degree-two vertex can receive at most one such edge, and an outside
degree-three vertex at most three. The total unused allowance is

    (n − ℓ − b − y) + 2(ℓ − 2 − b) − 3b
        = 2n − 9b − 5 − 3y − w ≤ 2 − 3y − w.

This forces y = 0. Now k ≥ ℓ + 2b. Any saving of b in B at a loss
of at most d vertices contradicts the claimed gap.

Suppose there is an outside edge. Each endpoint of this one edge
must waste at least one unit of allowance. For a degree-three endpoint
this is immediate. A degree-two endpoint with a neighbor among the b
could replace that neighbor, saving one. Dropping d further selected
degree-three vertices would save 3d + 1 = b in all. Thus this endpoint
also wastes its allowance. Two wasted units contradict the upper
bound 2 − w when w ≥ 1.

Consequently S is one side of the bipartition. Its vertices are precisely
the ℓ leaves and b degree-three vertices. The budget equals ℓ + 2b,
since one further budget unit would allow dropping just d degree-three
vertices. In A a set of size ℓ + b at this budget must take all leaves
and b degree-two vertices. The identical color profiles force both
neighbors of each of these b vertices to be among the b degree-three
vertices on the leaf side. This would put 2b edges on 2b vertices in
a forest. The contradiction gives the upper bound. For gap one the
[small-order enumeration](TREES.md#reproduction-and-minimality) excludes
all orders below nine.

## Construction at the first possible order

Fix g ≥ 2. In this construction write

    b = 3g − 2,   U = ceil(b/2),   M = b + U,
    D = 2b − U + 2,   L = M + 2,   N = M + D + L = ceil((9b + 8)/2).

The trees have M degree-three vertices, D degree-two vertices and
L leaves. Color the vertices plus and minus. An imbalance is the
plus count minus the minus count in a specified degree.

### Tree B

Split b into c₁ ≤ c₂. For b even use the closest two even summands.
For b odd use consecutive integers. Both summands are at least two.
For each c form a half with u = ceil(c/2) hubs. Join consecutive hubs
by paths of length two, calling each intermediate vertex a center.
Join the first hubs of the two halves by an edge.

In each half fill the hubs to degree three with new centers, except
that for odd c one free position at the last hub gets a leaf instead.
There are u + 1 free positions before this step, hence c centers in
that half after it. Fill each center to degree three using pendant
paths of length two. The count of these paths is 2c − u + 1 because
the original u − 1 intermediate centers each need one and the other
centers each need two.

The hubs in a given half all have the same color. Give the first
half positive hubs. Its centers and leaves have negative color.
The second half has the opposite colors. Counting gives the following
targets for A.

| b modulo 4 | Leaf imbalance | Degree-three imbalance δ |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 2 | 0 |
| 2 | 3 | 1 |
| 3 | 1 | 1 |

All leaves and centers are independent. Match all leaves to their
neighbors. Each remaining hub has its own adjacent center, introduced
when filling the free positions, and these give disjoint further
matching edges. This matching has D + U edges, since a hub receiving
a leaf was already matched. Thus the independence number is L + b.
Each degree-two vertex has a leaf neighbor. Replacing any selected
degree-two vertex by its leaf never increases cost. It follows that
the minimum cost for L + j vertices, 0 ≤ j ≤ b, is L + 3j.
The leaves together with j centers attain it.

### Tree A

Start with a tree on M signed vertices. It will have exactly
s = U − 2 same-sign edges and b + 1 opposite-sign edges. Give each
vertex enough leaves to bring its degree to three. Subdivide each
same-sign edge once and any b − s opposite-sign edges twice. Leave
the remaining edges intact. The signs now extend to a bipartition
and the number of inserted vertices is 2b − s = D.

Here are the signed trees. A run is a maximal group of consecutive
vertices of the same sign on a path.

- **b divisible by four.** Start with b + 2 alternating signs, beginning
  with minus. Add s/2 copies of each sign within runs of that sign.
  The ends are opposite, the degree-three imbalance is zero and the
  leaf imbalance is zero.
- **b odd.** Use the same alternating start, now with both ends negative.
  Add (s + 1 + δ)/2 positive and (s − 1 − δ)/2 negative vertices inside
  the corresponding runs. These are nonnegative integers since b ≥ 7
  is odd and δ is given by the table. The original path vertices have
  imbalance δ. Each receives a leaf of opposite sign and the endpoints
  receive one extra each, so the leaf imbalance is 2 − δ.
- **b congruent to two modulo four.** Here b ≥ 10 and s is odd and
  at least three. Use a positive central vertex with three alternating
  arms of lengths 1, 1 and b − 1 edges. All ends are negative. Duplicate
  the positive start on each arm by inserting a positive vertex next to
  the center. Insert (s − 3)/2 further copies of each sign within runs
  on the long arm. The initial imbalance was −2, so it is now one.
  The center receives no leaf and the three negative ends receive an
  extra leaf each. The leaf imbalance is −1 + 1 + 3 = 3.

All cases have the specified numbers of signs and edges. Degree-two
imbalances agree automatically because each color class has degree
sum N − 1. Thus the full degree profiles agree.

All leaves and one inserted vertex on each of the b subdivided edges
are independent and cost L + 2b. To see optimality, take a maximum
independent set containing all leaves. In the path cases every original
vertex is excluded and each subdivided edge contributes at most one.
In the three-arm case the only possible original vertex is the center.
Taking it excludes all three adjacent single subdivisions, so the
count cannot increase. Both trees therefore have independence number L + b
and hence equal matching numbers by the [bipartite argument](TREES.md#the-lower-endpoint-for-every-bipartite-graph).

At k = L + 2b the gap is b − floor(2b/3) = g, as required.

## Every order between consecutive jumps

Use the [path extension](SEPARATION.md#extending-the-example-to-all-orders-n--32)
at a spare degree-two vertex. In A use one of the two vertices on a
double subdivision, taking the other in the maximum set. In B the
two halves provide both colors among the degree-two vertices.
For t > 0 new path vertices put p = ceil(t/2) and add 2p − 1 to the
budget. Taking alternate vertices from the new leaf adds p to both
scores and both independence numbers. In B taking only j ≤ p new
vertices frees at most 2(p − j) extra units for old vertices, which
can buy at most p − j additional old vertices at cost three each.
Thus the gap is preserved. The added path changes the two color
profiles identically.

For g = 1 the [nine-vertex pair and its path extensions](SEPARATION.md#exact-values-through-order-33)
cover orders 9 through 21. Orders below nine have gap zero. Taking
g = floor((2n + 10)/27) at any larger order and extending from N to n
completes the result.

## Replay

[trees.rs](trees.rs) constructs the two trees separately. A rooted
tree recurrence computes the minimum degree sum at each independent
set size from the edges alone. The checks compare the bipartition
profiles, matching sizes via independence numbers, both scores at the
proposed budget and the bound for each budget up to n − 1.

```sh
rustc --edition 2021 --test -O -D warnings trees.rs -o /tmp/tree-exact
/tmp/tree-exact --test-threads=1 --nocapture
```

All six tests passed. The construction test attains the bound at each
order from 9 through 360. Among orders 22 through 360 there were 98,
78, 84 and 79 cases for residues 0, 1, 2 and 3 of b modulo four.
The separate shape enumeration through order fourteen also passed.
These are finite checks of the written argument.
