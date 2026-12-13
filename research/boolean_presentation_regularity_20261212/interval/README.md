# How much can a degree threshold change at a fixed equation count?

Take a finite simple graph with m edges. Omit k of its 2m endpoint
incidences, keeping all other equations as in the [graph note](https://github.com/isogeny-labs/crypto/blob/840b10a2e4fb2c70087ba35dbe9c33698f0e92c7/research/boolean_presentation_regularity_20261212/README.md#3-varying-only-the-redundant-equations).
Two omission patterns for the **same graph** now have the same number of
equations. The embedded affine ideal stays fixed because the omitted
equations follow from the retained product and Boolean identities.

For each graph the possible listed thresholds form an integer interval.
Across graphs with m edges the greatest possible width, meaning maximum
minus minimum, is

    min(k, 2m − k, max(0, m − 1))       for 0 ≤ k ≤ 2m.

A star with m leaves attains this bound for every k, including both endpoints.
No claim about solver cost follows. This is a statement about the degree at
which a specified homogeneous monomial quotient becomes zero.

## Four edges as an example

For a star on five vertices, k = 4 leaves four incidences retained. If all
four retained incidences are at the center, every leaf is uncovered. If all
four are at the leaves, only the center is uncovered. The thresholds are
9 and 6. The intermediate values 7 and 8 also occur.

| Omitted incidences k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Smallest threshold | 5 | 5 | 5 | 5 | 6 | 6 | 7 | 8 | 9 |
| Largest threshold | 5 | 6 | 7 | 8 | 9 | 9 | 9 | 9 | 9 |
| Difference | 0 | 1 | 2 | 3 | 3 | 3 | 2 | 1 | 0 |

## From monomials to an interval

Choose an ordering of the two endpoints of each edge. Each edge supplies
two slots, one at each endpoint. Write R for the set of retained slots.
A vertex is active if it meets an edge. Write U for the active vertices,
q for their number, s for the number of isolated vertices and Z for the
active vertices that own no slot in R. Let α(S) be the largest size of an
independent vertex subset of S, with α(∅) = 0.

All squares are forbidden. A surviving squarefree monomial selects an
independent vertex set I and edge variables J. A retained incidence
forbids selecting both its vertex and its edge. Every selected active
vertex outside Z therefore excludes at least one edge variable, and these
excluded edges are distinct by independence. The largest size of a surviving
monomial is m + s + α(Z). The upper bound is attained by taking all edges,
all isolated vertices and a largest independent subset of Z. Deleting
factors gives surviving monomials in every smaller degree. Thus the first
zero degree is b + α(Z), where b = 1 + m + s.

Set f = max(0, q − (2m − k)). The smallest and largest possible values
of α(Z) are

- **L** is the least α(S) over f-element subsets S of U.
- **H** is the largest size of an independent subset I of U with sum of
  vertex degrees at most k.

There are only 2m − k retained slots, each at a single vertex. At least
f vertices of U must be uncovered, so the lower bound follows. Conversely,
cover U outside a minimizing S with one slot per vertex, then add retained
slots until the quota is met. This uses at most the quota at the first step.
An independent set can be left uncovered exactly when all slots it owns
can be omitted within budget. This gives H in both directions.

To pass between two choices of R, exchange a retained slot outside the
destination for one missing from the destination. Each exchange reduces
the number of misplaced slots. It can increase α(Z) by at most one, since
only the vertex losing the slot can become newly uncovered. Starting at
the minimum and stopping the first time the score reaches or exceeds a
chosen value shows that no integer can be skipped. Monotonicity along
the path is unnecessary.

## Why the width bound is sharp

Take a minimizing S and a maximizing I. Each vertex of I costs at least
one omission, so H ≤ k. The part of I in S has size at most L and there
are at most 2m − k vertices of U outside S. Thus H − L ≤ 2m − k as well.

If m > 0 the first two bounds already give width at most m − 1 unless
k = m. In that case either H < m, or an independent set of size m exists
in U. It cannot contain all of U since the graph has an edge. Hence q > m,
f ≥ 1 and L ≥ 1 since a singleton is independent. This gives the missing
bound in the middle case. For m = 0 there is one pattern and the width is zero.

For a star with m > 0, up to min(k,m) leaves can be left uncovered since
each has degree one. If f = 0 take S empty. Otherwise take the center and
f − 1 leaves. Its independence number is max(1,f − 1). Substitution into
the two endpoint formulas attains the bound. Isolated vertices shift both
thresholds by the same amount.

## Formal scope

[GraphInterval.lean](GraphInterval.lean) represents a graph by a finite set
of ordered endpoint pairs. Supply each undirected edge in one orientation.
The vertex set is the union of the given vertices and all edge endpoints.
The formal argument needs no enumeration of the ambient vertex type.

| Declaration | Conclusion |
| --- | --- |
| `GraphInterval.threshold_iff` | One plus the maximum size of a surviving monomial is b + α(Z). |
| `GraphInterval.extrema` | Minimizing and maximizing sets exist. |
| `GraphInterval.no_gaps` | A recursive exchange realizes any intermediate score. |
| `GraphInterval.interval` | The formula describes exactly the attainable thresholds for every allowed k. |

[SharpSpread.lean](SharpSpread.lean) adds the loopless hypothesis for the
universal bound. `GraphInterval.difference_le` applies to any two retained
sets with the same omission count. `GraphInterval.star_attains` gives two
sets realizing equality for any finite leaf set and a center outside it.
The case of zero leaves is included. The polynomial-to-monomial translation
and the identity for the affine ideals are written arguments. These Lean
declarations start at `Survives`, the forbidden-pair model.

## Independent check

[spread.rs](spread.rs) enumerates the independent vertex choices and counts
the allowed edge variables directly for each retained mask. It checks for
missing degrees between the observed extrema and compares their difference
with the claimed upper bound. It does not use the optimizing sets S and I.

Each vertex pair has five states, consisting of absence and four possible
incidence masks when present. Enumerating all labelled graphs through five
vertices covers 1 + 1 + 5 + 125 + 15,625 + 9,765,625 = **9,781,382**
graph and mask combinations. A separate check requires equality on every
star with zero through eight leaves for every allowed k.

## All star forests have a closed formula

Let the nontrivial components be c stars, each with at least one edge,
and keep s isolated vertices. There are m leaves, so q = m + c. Put
f = max(0, c + k − m) and b = 1 + m + s. The degree thresholds fill

    [ b + max(ceil(f/2), f − c),   b + min(k,m) ].

In particular the distribution of the leaves among the centers does not
affect the answer. For the upper endpoint, choose min(k,m) leaves.
Their total degree is their count. No independent set can exceed m,
since within each star its size is bounded by the number of leaves.

For the minimum, any f vertices have an independent subset of size
at least ceil(f/2) by taking the larger side of the bipartition. Removing
the centers also gives an independent set of size at least f − c.
When f ≤ 2c choose both endpoints of one edge in each of floor(f/2)
different components. If f is odd, take one vertex of a further component.
The induced graph is a matching with possibly a singleton, so the first
bound is attained. When f > 2c choose every center and one of its leaves,
then fill the remaining f − 2c slots with other leaves. Each induced star
has at least one leaf, so taking all f − c leaves is optimal. The empty
forest has f = 0 and the same formula holds.

This deduction is a written proof from the formal interval theorem.
The Rust test enumerates all 45 multisets of positive leaf counts with at
most seven edges in total, including the empty multiset. It adds an
isolated vertex and checks both endpoints at every omission count.

## Equality at the middle budget

For positive m and k = m, a finite simple graph attains width m − 1
**exactly when its nontrivial components are one or two stars**.
Isolated vertices have no effect on this criterion.

If q ≤ m, then f = 0, so equality would require an independent set of
m − 1 active vertices. Because the graph has an edge, q must be m.
All m edges would then meet the one remaining vertex, impossible in a
simple graph on m active vertices.

If q > m, then f ≥ 1, so L ≥ 1. Equality forces H = m and L = 1.
An independent set of m active vertices with degree sum at most m consists
entirely of leaves. The edges at those leaves are distinct by independence,
so every edge touches a leaf. In any connected component a vertex with
degree at least two then has only leaf neighbors. Each nontrivial component
is therefore a star, including single edges. With c stars and k = m the
preceding formula gives L = ceil(c/2) and H = m. Hence equality occurs
precisely for c = 1 or 2, giving both directions.

This classification is a written argument. The small-graph test checks
the equivalence on every nonempty-edge graph through five vertices using
the leaf criterion and q = m + c for a star forest. The universal sharp
bound and attainment by one star are the subject of SharpSpread.lean.

## Equality at every other budget

Assume m > 0. Let p count the edges with at least one leaf endpoint,
counting a single-edge component once. For S contained in U, let τ(S)
be the smallest number of vertices meeting every edge induced by S.
Define t as the smallest size of S with τ(S) = τ(U). Thus t depends
only on the graph. The following table gives necessary and sufficient
conditions for attaining the universal width.

| Budget | Maximum width | Equality condition |
| --- | ---: | --- |
| k < m | k | k ≤ min(p, 2m − q) |
| k = m | m − 1 | One or two nontrivial star components |
| k > m | 2m − k | 2m − k ≤ q − t |

**Below the middle.** Equality requires both H = k and L = 0.
The first condition is equivalent to having k independent leaves,
since each active vertex costs at least one omission. Picking one leaf
per edge counted by p is optimal. Two leaves are adjacent only when
they form a single-edge component. The second condition is equivalent
to f = 0, since every nonempty set contains an independent singleton.
This proves the first row, including k = 0.

**Above the middle.** Write r = 2m − k. An independent set meets
each edge at most once, so the total of its degrees is at most m.
Consequently H = α(U) = q − τ(U), using the fact that the complement
of an independent set is a vertex cover and conversely. When r > q
the width is at most q and equality is impossible. Otherwise f = q − r.
For every f-element S, the identity α(S) = f − τ(S) gives

    H − L = r − (τ(U) − max_{|S|=f} τ(S)).

The cover number cannot decrease when more vertices are included in
the induced graph. A set of size t preserving τ(U) can therefore be
enlarged to any size up to q while preserving it. This proves the last
row, including r = 0.

**Simultaneous equality.** For m > 0 only a single star, up to isolated
vertices, attains the bound at every budget. Indeed, equality at k = m
forces a star forest with c equal to one or two. At k = m − 1 the first
row requires m − 1 ≤ 2m − q = m − c, so c = 1. Conversely the sharpness
theorem applies to every star. For m = 0 the only budget is zero.

These are written deductions. The Rust check computes t by enumerating
induced vertex sets and minimum covers directly. It compares the table
with the observed widths at every budget on every labelled graph through
five vertices.

## Verification status

The initial Lean 4.35.0 build of the interval theorem passed the
repository audit on 24 declarations. Lean also accepted `spread_le`
and `star_sharp` with standard axioms. The switch to explicit module
headers hid definitions across files. The revised sources expose those
definitions. A fresh build and audit of both modules, including the
corollaries `difference_le` and `star_attains`, remain pending.

The initial Rust tests passed the enumeration through five vertices,
the single stars through eight edges, the 45 star forests and the
middle-budget criterion. The direct cover test added for the outer
budgets still needs a Rust replay.

[equality.js](equality.js) independently enumerates uncovered sets and
their independence numbers for each incidence pattern. This checks the
equality table conditional on the threshold formula. The Rust test
starts one step earlier with allowed monomials. The JavaScript run
visited 9,781,382 patterns on 1,100 graphs. Among 11,744 graph and
budget pairs with at least one edge, equality held 2,198 times below
the middle, 142 at the middle and 1,910 above it. All 94 graphs with
equality at every budget had a common center, and conversely.

## Replay

From this directory, use the pinned Lean 4.35.0 toolchain and mathlib
revision in the Lake manifest. With the dependencies and cache available,
run the following.

```sh
lake build
lake env lean --run ../../../tools/lean/AuditAxioms.lean GraphInterval SharpSpread
rustc --edition 2021 --test -O -D warnings spread.rs -o /tmp/graph-spread
/tmp/graph-spread --test-threads=1 --nocapture
node equality.js
```

The Rust source uses only the standard library. The checks enumerate
fixed finite cases, with no timing measurements or random inputs.
