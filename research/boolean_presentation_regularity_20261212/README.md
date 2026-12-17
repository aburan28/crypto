# Same projected points, different degree thresholds

Two systems of **12r quadratics in 6r variables** can project isomorphically to
the same reduced scheme and still have thresholds **2r + 1** and **3r + 1**.
This holds over every field for every integer r ≥ 1. The difference persists
under both conventions below, even though the two conventions can give
different Hilbert series.

## What is measured

Let R be a polynomial ring over a field k with the usual total degree.
Let L be a finite list of equations, I the ideal they generate and A = R/I.
Write top(f) for the highest homogeneous part of a nonzero polynomial.
Use two homogeneous ideals and the Hilbert series of their quotients.

| Ideal | Generators | What the coefficient of degree d counts |
| --- | --- | --- |
| J | top(f) for f in L | dimension of the degree d part of R/J |
| T | top(f) for every nonzero f in I | new independent functions available in degree d on the scheme |

For the second row, filter A by images F_d of polynomials of degree at most d,
with F_{−1} = 0. The map R_d → F_d / F_{d−1} is onto. Its kernel consists
of homogeneous forms congruent modulo I to something of smaller degree.
Those are exactly zero and the degree d leading forms of elements of I.
Thus R/T is the associated graded algebra. Since J ⊆ T, the coefficients of R/T
cannot exceed those for R/J.

For each quotient here, define its threshold D as the **first degree with
zero coefficient**, equivalently one plus the last nonzero degree because
the algebra is generated in degree one. We write D_list and D_full.
The former is the degree-of-regularity convention for the displayed highest
forms. The latter uses the full ideal. Neither is a measured solving degree
or running time.

## 1. A separation with all counts matched

For a simple graph G take x_i for each vertex i and u_ij for each edge ij.
Include w² − w for each variable w. For each edge ij include three quadratics

    x_i x_j − u_ij       x_i u_ij − u_ij       x_j u_ij − u_ij .

The first equation fixes u_ij uniquely. Substitution makes every remaining
auxiliary equation an identity modulo the vertex equations. Projection to
the x variables therefore induces an isomorphism with the Boolean cube as
a scheme, valid after every field extension. The two presentations have
different embeddings in the ambient space.

Indeed the squarefree monomials x_S = ∏_{i in S} x_i span the vertex ring.
Their evaluations at indicator vectors of sets B are 1 if S ⊆ B and 0
otherwise. Ordering sets by increasing size gives a triangular matrix with
diagonal 1. This gives independence in every characteristic and identifies
the ring with a product of copies of k, one per point, each of multiplicity
one. The coordinates and 1 are distinct members of that basis, so there is
no affine-linear relation.

Use r disjoint copies of either of these four-vertex blocks, always
projecting onto the same 4r named vertex coordinates.

| Block | Products named by the two auxiliaries | H_full for one block | H_list for one block |
| --- | --- | --- | --- |
| Disjoint | x₁x₂ and x₃x₄ | 1 + 6t + 9t² | 1 + 6t + 9t² |
| Overlap | x₁x₂ and x₁x₃ | 1 + 6t + 7t² + 2t³ | 1 + 6t + 9t² + 4t³ |

**Counting the full series.** A product of coordinates evaluates to x_S
where S is the union of their vertex sets. By independence, the first degree
at which x_S appears is the fewest coordinates whose sets have union S.
For one edge the three nonconstant basis functions already occur in degree
one. Two disjoint edges give (1 + 3t)². On the three overlapping vertices
there are five degree-one functions besides the constant. Only x₂x₃ and
x₁x₂x₃ remain, both of degree two. Vertex 4 is independent and contributes
1 + t. This gives (1 + 5t + 2t²)(1 + t).

**Counting the displayed highest forms.** They are distinct monomials.
Every square vanishes. Within an edge and its two endpoints, every product
of two different variables also vanishes. For disjoint edges this again
gives (1 + 3t)². Within the overlapping triple write u = u₁₂ and v = u₁₃.
The surviving pairs are x₂x₃, x₂v, x₃u and uv. No triple survives.
Including vertex 4 gives (1 + 5t + 4t²)(1 + t). The last three surviving
pairs represent the same function x₁x₂x₃ on the cube. Their two independent
differences explain the loss of two coefficients in degree two and another
two in degree three upon multiplying by x₄.

**Scaling.** In disjoint blocks the minimum number of factors adds, since
no coordinate spans blocks. The surviving monomials for J also factor
independently. Each series for r blocks is therefore the r-th power of its
one-block series. Both systems have 2^(4r) reduced points and 12r distinct
quadratic highest forms. The thresholds are 2r + 1 and 3r + 1 for both
conventions, proving an unbounded additive gap.

## 2. Classification for every finite simple graph

Use the complete list from section 1. Write n for the number of vertices,
m for the number of edges, s for the number of isolated vertices and ν(G)
for the maximum number of pairwise disjoint edges. For a vertex set B,
G[B] is the induced graph. An independent set contains no edge.

| Quantity | Exact formula |
| --- | --- |
| H_full(t) | sum over B ⊆ V of t^(#B − ν(G[B])) |
| H_list(t) | sum over independent I ⊆ V of t^(#I) (1 + t)^(#edges of G[V ∖ I]) |
| D_full | 1 + n − ν(G) |
| D_list | 1 + m + s |
| D_list − D_full | m − n + s + ν(G) |

**Full series.** Cover B by coordinates whose union is B. A maximum
matching in G[B] together with one singleton for every uncovered vertex
costs #B − ν(G[B]) factors. Conversely, assign every vertex of B to
one of the factors covering it and drop unused factors. Factors assigned
two vertices form a matching, so the number of factors is at least
#B − ν(G[B]). The basis argument in section 1 now gives the series.
Adding a vertex increases matching size by at most one, as deleting the
new vertex removes at most one matched edge. The exponent is therefore
maximal at B = V.

**Listed series.** Every surviving monomial is squarefree. Its vertex
variables form an independent set I. Its edge variables can be any subset
of the edges avoiding I. These conditions are sufficient because the
displayed leading monomials forbid only squares, adjacent vertex pairs
and incident vertex-edge pairs. This gives the stated sum. For fixed I
the largest degree is

    #I + m − sum over i in I of deg(i)
      = m + sum over i in I of (1 − deg(i)).

There is no double counting of incident edges since I is independent.
Only isolated vertices add a positive term, and taking all of them gives
the maximum m + s.

### When does equality hold?

1. **The thresholds agree exactly for disjoint unions of stars and isolated
   vertices.** A star consists of a center joined to every other vertex
   with no other edges, including the case of a single edge. In the gap
   formula each isolated vertex contributes zero. Each connected component
   C with an edge contributes

       (m_C − n_C + 1) + (ν(C) − 1).

   Both terms are nonnegative. One can grow a spanning tree by attaching
   one new vertex at a time, using n_C − 1 edges, and C has a matching of
   at least one edge. Equality therefore requires a tree of matching size
   one. If it has two edges ab and ac, every other edge must meet both.
   An edge missing a would have to be bc, which creates a cycle. Thus all
   edges meet a. Conversely each star has both terms zero.

2. **The series agree exactly for disjoint edges and isolated vertices.**
   In this case the one-edge calculation and independent factors give
   equality. If edges ab and ac share a vertex, the homogeneous form

       u_ab x_c − u_ac x_b

   vanishes after substitution. It belongs to T, while both monomials
   survive independently modulo J. This gives strict inequality already
   in degree two, including in characteristic two. Since J ⊆ T, equality
   of series is also equivalent to J = T.

The smallest example separating the two equality tests is a three-vertex
path. Its series are 1 + 5t + 2t² and 1 + 5t + 4t², both with threshold 3.
A triangle goes further. Its full threshold is 3 and its listed threshold
is 4, as the product of all three edge variables survives modulo J.

### A sharp bound at fixed vertex count

For n ≥ 2 the largest possible gap is n(n − 1)/2 − n + floor(n/2),
attained by the complete graph. Indeed, on the q = n − s nonisolated
vertices there are at most q(q − 1)/2 edges and at most floor(q/2)
disjoint edges. Substitute these bounds in the gap. The result increases
with q for q ≥ 2 and is zero at q = 2. The edgeless graph has zero gap.
The complete graph attains both bounds by pairing vertices arbitrarily.
For n = 0 or 1 both thresholds agree.

### Independent finite checks

For each labelled graph [check.rs](check.rs) compares the matching formula for every set B
with distances obtained by multiplying coordinates from the constant 1.
For the listed series it counts surviving monomials by recursively either
omitting a variable or including it and deleting all forbidden partners.
This count is compared coefficient by coefficient with the independent-set
formula. The equality tests are also checked from the endpoint degrees.
A graph is a union of stars and isolated vertices precisely when each
edge touches a leaf, since then a vertex of degree at least two has only
leaf neighbors.

| Vertices | Labelled graphs | Same threshold | Same series | Largest gap |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1 | 1 | 0 |
| 1 | 1 | 1 | 1 | 0 |
| 2 | 2 | 2 | 2 | 0 |
| 3 | 8 | 7 | 4 | 1 |
| 4 | 64 | 26 | 10 | 4 |
| 5 | 1,024 | 111 | 26 | 7 |
| 6 | 32,768 | 562 | 76 | 12 |

All 33,868 graphs passed. A second test enumerates all p⁶ ambient tuples
for both blocks over the fields of orders 2, 3, 5 and 7. It checks exactly
one lift per input and uses modular elimination on squarefree evaluation
columns to recover each full series. It also checks the listed series
directly. No random choices or timing data enter either test.

### Replay and proof map

From this directory with Rust (tested on 1.100.1) and the pinned Lean 4.35.0
toolchain, run the following commands. Both files use only standard libraries.

```sh
rustc --edition 2021 --test -O -D warnings check.rs -o /tmp/block-check
/tmp/block-check --nocapture
lean -o /tmp/BlockDegrees.olean BlockDegrees.lean
```

[BlockDegrees.lean](BlockDegrees.lean) enumerates six-bit squarefree
monomials. Bits 0 through 3 are vertices. The final bits select the two
edges. Masks 3 and 12 give disjoint edges, while 3 and 5 overlap.
The minimum over an empty fiber uses sentinel 7. Its count is zero.

| Statement | Proof or check | Scope |
| --- | --- | --- |
| Block Hilbert coefficients | `BlockDegrees.block_series` | Kernel calculation of the four combinatorial histograms |
| Maximum for r factors | `BlockDegrees.repeat_peak` | Any list with an attained upper bound, any natural r |
| Last nonzero block degrees | `BlockDegrees.block_peaks` | Both lists of degrees, all r including zero |
| Projection, multiplicity and identification with Hilbert series | Section 1 and `ambient_field_checks` | Written proof for every field, finite tests for the two blocks |
| Graph formulas, equality criteria and sharp bound | Section 2 and `all_graphs` | Written proof for all finite simple graphs and checks through six vertices |

The Lean build printed `[propext]` for the first theorem and
`[propext, Quot.sound]` for each of the next two. The correspondence
between the finite combinatorial model and polynomial quotients, and the
arbitrary-graph argument, remain outside the formalization. These degree
comparisons alone provide no runtime bound for a solver.

## 3. Varying only the redundant equations

Keep every Boolean equation and product definition. Allow arbitrary
omissions among the two incidence equations per edge. The entire embedded
affine ideal stays fixed. For either endpoint i of an edge ij we have

    x_i u − u = (x_i − 1)(u − x_i x_j) + x_j(x_i² − x_i).

Thus every omitted equation follows from equations we keep, even before
taking radicals. The filtration, T and H_full stay fixed as well.

**Example.** Take edges 12 and 34 with u = x₁x₂ and v = x₃x₄. Both rows
keep ten quadratics in the same six variables. Their listed series agree
through degree three. In the second row the extra degree-four monomial is
x₁u x₃v.

| Omitted equations | H_list | D_list | D_full |
| --- | --- | ---: | ---: |
| x₁u − u and x₂u − u | 1 + 6t + 11t² + 6t³ | 4 | 3 |
| x₁u − u and x₃v − v | 1 + 6t + 11t² + 6t³ + t⁴ | 5 | 3 |

For one edge losing j incidences the factor is 1 + 3t + jt².
Each omission frees one quadratic. No cubic survives the squares and
the product of the two endpoints. Multiplying the factors gives the
table. Repeating the rows r times gives listed thresholds 3r + 1 and
4r + 1 with identical full threshold 2r + 1.

### Exact effect for an arbitrary graph

Write c(v) for the number of retained incidences at v, Z for the vertices
with c(v) = 0, and α for the largest size of an independent set, with
α of the empty graph equal to zero. The listed series and threshold are

    H_list(t) = Σ over independent I of t^(#I) (1+t)^(m − Σ_{v in I} c(v))
    D_list    = 1 + m + α(G[Z]).

An independent set I of vertex variables rules out one edge variable per
retained incidence it meets. These variables are distinct since no edge
joins two members of I. Each other edge variable is optional. This gives
the series. The largest degree for I is m + Σ_{v in I} (1 − c(v)).
Discarding every vertex outside Z preserves independence and never lowers
that value. A largest independent set in G[Z] attains the resulting bound.

Consequently even one omission increases the degree-two coefficient by
one, but the threshold rises above its complete-list value exactly when
some nonisolated vertex loses its last incidence. For example, deleting
just one incidence at the center of a two-edge star leaves its threshold
unchanged. The isolated vertices are always in Z.

### Sharp range at a fixed equation count

Let U be the q nonisolated vertices, so s = n − q. Fix exactly k omissions,
0 ≤ k ≤ 2m. Set b = 1 + m + s, and f = max(0, q − (2m − k)).
The attainable D_list values are **every integer** between these endpoints.

| Endpoint | Value |
| --- | --- |
| Minimum | b + min α(G[S]) over S ⊆ U with #S = f |
| Maximum | b + max #I over independent I ⊆ U with Σ_{v in I} deg(v) ≤ k |

**Minimum.** Each retained incidence covers just one vertex. At least f
members of U have no retained incidence. Taking any f of them gives a
lower bound by monotonicity of α. If f > 0, choose a minimizing S and
retain exactly one incidence at every vertex of U outside S. This uses
q − f = 2m − k incidences. If f = 0, cover all U and retain any remaining
quota. In both cases the lower bound is attained.

**Maximum.** For an independent set I of nonisolated vertices to lie
in Z requires exactly the indicated degree sum in omissions at its
vertices. Conversely, omit these incidences and fill any remaining quota
arbitrarily. Extra omissions cannot reduce α. This gives the upper endpoint.

**No gaps.** Two sets of k omitted incidences can be connected by swapping
one omission at a time. A swap can remove at most one vertex from Z and
add at most one. Deleting a vertex reduces α by at most one, and adding
one raises it by at most one. Thus the net change in D_list belongs to
{−1, 0, 1}. A path between the two extrema visits every intermediate value.

For m disjoint edges without isolated vertices, let h be the number of
edges losing at least one incidence. The threshold is 1 + m + h. With k
omissions, h ranges from ceil(k/2) to min(k,m). For any h in this interval,
omit both incidences on k − h edges and one incidence on 2h − k other
edges. This also covers m = k = 0. The largest spread on a matching is
floor(m/2), attained at k = m.

### Checks and formal scope

The Rust replay above also runs `all_omissions`. It tests every labelled
graph and omission pattern through four vertices. Each possible edge is
absent or present with one of four masks. This gives 1 + 1 + 5 + 125 +
15,625 = 15,757 cases. It compares every coefficient and the threshold
against direct counts of monomials for the retained equations. For each
graph and k it also compares the exact observed set of thresholds to the
predicted interval. The check computes α separately by branching on which
endpoint of an induced edge to exclude.

```sh
lean -o /tmp/IncidenceRange.olean IncidenceRange.lean
```

[IncidenceRange.lean](IncidenceRange.lean) models each edge of a matching
by a pair of omission flags. `IncidenceRange.bounds` gives the necessary
inequalities for a list of masks. `IncidenceRange.attainable` gives the
converse too, for all natural m, k and h. Lean 4.35.0 printed
`[propext, Classical.choice, Quot.sound]` for both. The ideal identity,
the translation from h to the threshold, and the general graph formulas
and interval argument are written proofs. The finite checks supplement
these arguments without extending the scope of the Lean theorems.
