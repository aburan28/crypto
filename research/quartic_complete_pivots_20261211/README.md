# Adaptive complete pivots on synthetic plane quartics

**Scope.** This is an informal conditional lower bound for a particular
relation collector. [pcc:unverified] It explains why choosing pivots
after seeing all incidences can still be expensive. It gives no new
discrete-log algorithm, timings or claim about other collectors.
The motivating synthetic measurements are discussed separately in
[PR 7807](https://github.com/isogeny-labs/crypto/pull/7807).

## Model

Let a smooth plane quartic over a growing prime field of size p have
N = p + O(√p) affine rational points. Let n ~ c p^(3/5) for fixed c > 0,
L = c^5 and subgroup order r ≍ p³. Include a fixed affine anchor.
Choose at most polylog(n) disjoint marked triples uniformly without
replacement among the other affine points. Fill uniformly to n.
Equivalently, after drawing the support uniformly conditional on the
anchor, the marks occupy uniform disjoint non-anchor positions.

This law is a hypothesis. The argument also works under a polylogarithmic
density ratio to this law, for example when each triple is uniform
among the remaining triples with distinct abscissas and no collinearity.
Bounded vertical fibers and the four-point line bound remove only
O(1/p) of the choices at each such step. Correlated walks need their
own argument.

Use one variable per support point except the anchor. Marked rows
have coefficient one at each point of their triple. Only marked rows
can contribute a target coefficient. A line with four distinct affine
support points gives a full row. Two distinct lines through the same
external point, each with its other three points in the support,
give a difference of their triples. This also spans the effects of
eliminating that external column from any number of its lines.
Additional columns such as a common section can only impose further
cancellation requirements.

Recovery here requires a row dependency cancelling the point columns
with nonzero target coefficient. Each participating line must have
been discovered by scanning a pivot on its support part. A complete
pivot checks all remaining support points. Charge Ω(n) for each early
pivot and Ω(n) for each independent fresh support. Permit arbitrary
adaptive pivot order, knowledge of all incidences and abandonment after
inspecting the support. Coupled batches, partial scans and other
equations are outside the model.

## Claim and consequence

Take D > max(5, 5L/12), A = log₅ D. If

    0 < β < min(1/3, 1/A),

success within any fixed multiple of n^(1+β) work has polynomially
vanishing probability. At L = 243 one can take D = 102 < 125.
This excludes expected work at every fixed power of r below 4/15
for constant success. More generally for L < 1500 one can take
D < 625 and β strictly above 1/4. As n ≍ r^(1/5), that margin
absorbs polylogarithms at the fourth-root scale. Markov truncation
at a constant multiple of the expectation preserves a positive
success probability. The strict endpoints are excluded from the claim.

## Counting supported configurations

A six-edge is a pair of split lines through a curve point with six
remaining endpoints. For upper counts ignore membership of the center.
The two residual triples are the only collinear triples on the six
endpoints since a third line meets their union at most twice.
The endpoints therefore determine the configuration.

We use the ordinary projection estimate for smooth plane quartics.
Projection from a curve point, after removal of that point, is a
separable degree-three map for p > 7. Its geometric monodromy is
S₃ or cyclic of order three. In the cyclic case a nonidentity deck
automorphism fixes the pencil. It cannot do this for two centers,
since a generic point is the intersection of its two projection
lines. There are O(1) exceptions by the tame Hurwitz bound. Indeed an
order-p automorphism is impossible by Riemann–Hurwitz in genus three:
in the ramified case the quotient must have genus zero and p−1 must
divide 4+2p, hence 6. The unramified case would require p dividing 4.

At ordinary points the arithmetic group is also S₃. The regular
Galois closure has bounded genus by tame Riemann–Hurwitz, with at
most ten branch values from the original map. The Weil bound on
the closure gives p/6 + O(√p) completely split lines, since each
unramified split value contributes six rational points and other
unramified values contribute none. Omitting the tangent at the center
and directions through infinity costs O(1). A non-anchor exceptional
point is sampled with probability O(n/p) = O(n^(−2/3)) in total.

Given inclusion of polylogarithmically many specified endpoints,
k further specified points for bounded k cost at most ρ^k in
conditional probability, where ρ = (c+o(1)) p^(−2/5).
Through an ordinary vertex there are at most p²/12 + O(p^(3/2))
six-edges. Choose the first line, one of its three other points as
center, then the second line. Exceptional centers contribute only
O(p) choices. With five new vertices and a choice of exit, the
weighted count is at most 5L/12 + o(1).

| Fixed endpoints | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- |
| Full lines | O(p) | O(1) | O(1) | O(1) | 0 | 0 |
| Six-edges | O(p²) | O(p) | O(p) | O(1) | O(1) | O(1) |

Two points fix a line. For points on opposite triples the center
fixes both lines. Four endpoints specify two on one triple and
at least one on the other. Multiplying by ρ to the number of new
points gives O(1) throughout. For six-edges with two through five
old endpoints the cost is o(1) even summing over polylogarithmically
many intersections. Exactly two old endpoints cost Õ(1/n).
Consequently each ordinary chain step adding a new vertex, including
one exit choice, costs at most D. A bounded number of fully specified
or exceptional steps costs at most polylogs.

## Forest and losses

Use all supported configurations as cliques for ambient distance.
Call full lines and pairs of distinct six-edges sharing at least two
points bad blocks. Their endpoints are bad. Away from the anchor the
expected block count is O(n^(2/3)). Full lines contribute O(p²ρ⁴).
For overlapping edges the first costs O(p³ρ⁶) = O(n), the second
O(n^(−1/3)) by the table and uniqueness.

Remove overlapping six-edges, leaving a linear family (two edges
share at most one point). In its bipartite incidence graph grow
a breadth-first forest from all marked points and the anchor.
Point level i means incidence depth 2i. Flag the parent point of
each edge node having a non-tree incidence and the point at the
other end of that incidence.

In a successful dependency start at a point of a used marked row.
Stop at a bad point or flag. Otherwise point cancellation requires
a nonzero child difference, at the root to cancel the marked entry
and elsewhere to cancel the incoming edge. No other marked point or
anchor occurs in this tree. Choose just one such difference. It has
five distinct tree children. Continue to point level
R = ceil(β log₅ n) + K. An earlier stop at level i loses 5^(−i)
of potential leaves. If less than half the mass is lost, more than
5^(R−1)/2 last edges survive. Each requires a distinct pivot on the
triple opposite its parent. Choose K so this exceeds the allowed
number of scans.

Write J = floor(η log₅ n), with 0 < η < β small. A stop before J
costs at most Õ(n^(−1/3) C^(3J+6)) for fixed C > D. Here and below
Õ suppresses polylogs. To see this, count a bad block then a path
to a uniform mark. A flag gives either two roots joined within
2J+2 steps or a cycle within the two forest paths and the extra
link. Paths from the anchor can start with one O(1) step and cost
a uniform mark factor O(1/n) at the other end. For two marked roots
start at any of n points and charge two mark factors. For a cycle
away from the anchor, count a shortest cycle in that union first.
It is loose by linearity and minimality, so its last edge closes
on exactly two old points. The O(n) first-edge count cancels that
O(1/n) factor. Append a shortest attachment to the mark. Cycle and
attachment together need at most 3J+6 edges. The first attachment
step can touch several cycle vertices, costing at most polylogs.
Any anchor encounter is covered by the short anchor path count.

For fixed s the expected sum of s-th powers of ambient configuration
degrees is O_s(n). Force a vertex and expand the power into ordered
configurations through it. After each step only boundedly many
vertices are forced and the table bounds the next expected count.
Sum vertex inclusion probabilities. Thus maximum degree above n^δ
costs O_s(n^(1−sδ)).

## A short leg from a shared ancestor

Let t = floor(ε log₅ n) with 0 < ε < η. Off the early exceptions,
half the mass lost requires at least 5^i/(2R) stops at some level
J ≤ i < R. At least half are of one type. The selected subtree has
at most 5^(i−t) ancestors at level i−t. One ancestor therefore
accounts for at least 5^t/(4R) of those stops, or 5^t/(8R) distinct
non-tree incidences since each flags at most two points.

Specify the marks first in the comparison law. Sum over possible
ancestors, costing at most n by inclusion probabilities. Let U
contain marks, anchor, ancestor and all previously specified witness
endpoints. For a fixed number of witnesses this is polylogarithmic.
Count only terminals at ambient distance greater than eight from U.

**Bad point.** A path of length t leads from the ancestor to the
block. Take a shortest such chain from U within the witness. It has
length at least seven since the block has diameter at most two.
Count the block first. Grow from both ends leaving one interior edge
to close on exactly two points. Nonconsecutive edges are disjoint
by minimality and interior edges avoid both end sets. This costs
Õ(n^(−1/3) D^t), including the choice of terminal in the block.

**Flag.** Use the point on the non-tree link as terminal. The forest
leg on the stopped side starts at the ancestor and uses at most t+1
edges. The opposite leg starts at its root and uses at most R+1.
After contracting U the distinguished incidence still has an
alternate connection avoiding that link. Remove edge nodes touching
U and consider the component containing the link.

* If cyclic, choose one adjacent boundary edge touching U. In the
  component plus that edge take a minimum connected subfamily
  containing the boundary edge and a cycle. It is a loose cycle
  with a possible stem. A shortest cycle and shortest attachment
  suffice by minimality. A final stem edge meeting two distinct
  cycle vertices would yield a smaller family using the shorter
  arc. Expose the boundary edge first and traverse the stem and
  cycle, closing on exactly two points. If the attachment is a
  connector, close with the other edge at that connector.
* If a tree, cutting the distinguished link leaves two sides
  each touching a boundary edge by the alternate connection.
  Expose one such edge on each side, possibly the same one.
  Take a shortest chain joining distinct contact points of these
  edges in the tree. For length one, linearity gives exactly two
  contacts. Otherwise there are no interior contacts and the last
  edge closes on the preceding connector and the terminal contact.

Append a shortest chain to the distinguished edge if it has not
been counted yet. Every step before the last must supply a new
connector. The final step and choice of distinguished incidence
cost at most polylogs. No edge needs counting twice. Length splits
and the bounded number of junctions cost at most polylogs. Thus
the flag count is Õ(D^(R+t+2)/n). Both counts sum positive endpoint
inclusions only, without conditioning on the absence of other lines.

## Lists and retries

Take δ < ε/10. In each of h fixed successive choices, the terminals
near U exclude only Õ(n^(9δ)) candidates by the degree bound,
including incidence multiplicity. This is o(5^t/R). Add the chosen
witness endpoints to U. There are at least (Ω(5^t/R))^h ordered
lists when the large group exists. For the lower count choose one
certificate per eligible terminal object. For the upper count sum
all certificates, using the extension estimates conditional only
on previously forced inclusions. The ancestor is paid for once.
Dividing gives the two per-batch bounds

    Õ(n [n^(−1/3) (D/5)^t]^h),
    Õ(n [n^(−1) D^R (D/5)^t]^h).

The work cap allows O(n^β) independent fresh starts. Union bound
at initiation even if the solver abandons batches adaptively.
Choose η so β + 3η log₅ C < 1/3, then ε sufficiently small and
s,h sufficiently large that

    sδ > 1+β
    h (1/3 − ε(A−1)) > 1+β
    h (1 − βA − ε(A−1)) > 1+β.

These choices exist by the strict hypotheses. This gives polynomial
decay after retries, including the early exceptions.

## Checking the margins

For L = 243 use D = 102, A < 2.9, C = 500, η = 2ε and δ = ε/20.
The adjacent C++17 file checks two examples and three negative
controls using integer arithmetic.

    g++ -std=c++17 -Wall -Wextra -Werror -pedantic check.cpp -o /tmp/quartic-margins
    /tmp/quartic-margins

| β | ε | h | s | Excluded r power |
| ---: | ---: | ---: | ---: | ---: |
| 0.30 | 0.001 | 11 | 26002 | 0.26 |
| 0.33 | 0.0001 | 32 | 266002 | 0.266 |

The check covers the numerical inequalities only. The geometric
count, forest argument and probability estimates are informal and
have no Lean certificate. The large constants give no finite timing
prediction. A coordinate-only fourth-root construction with matched
signed Diem and Pollard rho measurements remains open.
