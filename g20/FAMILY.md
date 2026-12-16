# How many coefficient choices fit in a sum?

This is a local mathematical result, pending external review. Work in a group of prime order r. Use m formal inputs, any fanout, arbitrary ordering, free signs, the identity and at most g signed binary additions. An input can be used many times. A program has one output. Each fixed program induces a formal coefficient vector over F_r. We count all programs a witness could select, without assuming that the selection itself is free in a search predicate. [Routing and costs](COSTS.md) price the construction. The unit-vector addition-chain model has a long history, see [Pippenger, 1976](https://scholarship.claremont.edu/hmc_fac_pub/630/). We make no priority claim.

For full support, keep nonzero coefficients, reduce modulo r and retain a set W of distinct **multisets**. If c occurs k_c times, put

    J(a) = ∏_c k_c! ,     F(W) = Σ_{a∈W} 1/J(a).

On m specified different points this gives exactly m! F labelled assignments. Occupied points determine the support. A permutation of an existing multiset adds nothing to W. A vector with zero entries belongs to a smaller support. Repeated actual points require merging in F_r. Accidental equality of group sums is a separate issue in [coverage](COVERAGE.md).

## Theorem

Write g=m−1+t, m≥2 and 0≤t≤Cm for a fixed constant C. If 2^t<r, the maximum effective factor over this model satisfies

    F_max(m,g,r)^(1/m) = Θ_C( (t+1)^(1+t/m) / m ).             (1)

The upper estimate holds even without the size restriction on r. The lower construction has a short witness and uniform wiring description. The constants in (1) are in the m-th root. The theorem does not identify the exact optimum or limit more general arithmetic predicates.

### Exact transposition principle

A full-support labelled vector is attainable if and only if its m entries, including sign choices and duplicates, can be selected from a scalar signed chain starting at 1 with at most t additions modulo r. A scalar chain retains all earlier values and permits free sign changes.

* Start with an output program. Drop unused computations, simplify literal zero inputs, absorb signs into edges, and keep both edges of a doubling. With g' remaining binary gates there are 2g' operand edges and m+g' nodes. Every node other than the root has a consumer. Run backwards from scalar 1 on the output. A node used d times receives the d signed contributions from its consumers. Adding them takes d−1 scalar additions. The total is 2g'−(m+g'−1)=g'−m+1≤t. The coefficients at the inputs are the desired entries by distributivity. Intermediate scalar cancellations are allowed.
* Given a scalar chain, retain the ancestors of the selected outputs, say u binary gates plus the unit. Send each of the m point inputs, with sign, to the node selected for that coordinate. At a scalar addition node combine all arriving point terms and send signed copies of the total to its two predecessors. At the unit return the sum. All u+1 nodes receive terms, counting m+2u terms in total. The cost is m+u−1 group additions. Each point contributes exactly its assigned scalar, by expanding the chain. A zero-only branch can be simplified away.

This is also valid if all positions are assigned the same available scalar. The [two independent enumerators](programs.py) compare the entire sets of labelled vectors.

### How many scalar chains matter?

Identify a nonzero scalar with its negative for this count. Keep the first appearance of each new magnitude class in a chain. A new class cannot come from a zero operand. Replace any duplicate by a signed reference to its first appearance. Fix a representative for each class, with 1 representing the unit. With u new classes, a labelled directed acyclic graph specifies two signed predecessors per new vertex among u+1 vertices. Its evaluation fixes the values at all labels. Every realizable set of u different new classes therefore admits at least u! different labelled graphs by relabelling one realization. Labels need not be in topological order. Different sets cannot share a graph. This avoids counting all evaluation orders as new coefficient sets.

Including arbitrary choices of m signed outputs gives the explicit upper bound

    m! F_max ≤ Σ_{u=0}^t [4(u+1)²]^u [2(u+1)]^m / u!
             ≤ B_C^m (t+1)^(m+t).                             (2)

Use 0!=1 and u!≥(u/e)^u for u>0. Each graph factor is at most (8e)^u (u+1)^u and t+1 summands cost at most 2^t. Divide by m! and take roots. This estimates distinct nonzero assignments even when r has many collisions.

### Constructive lower bound

Let l=min(m,t+1). Use a strictly increasing base chain

    a₁=1,      a_i=a_{i−1}+a_{f(i)},      1≤f(i)<i≤l.

There are (l−1)! choices. Given the sorted values the adjacent differences recover the unique parents. For l<m, use fixed balanced multiplicities k_i equal to floor(m/l) or ceil(m/l), with the extra copies assigned to the first residues in order. This gives

    F_* = t! / ∏ k_i!                      for 0≤t<m−1.

Transposing first forms l sums of equal-weight runs in m−l additions. Starting at i=l and working down to 2, add the current register i once into i−1 and once into f(i), including both additions when these destinations coincide. The answer is in register 1. Total m−l+2(l−1)=g.

For t≥m−1 put t−(m−1)=k(m−1)+u with 0≤u<m−1. Use the m distinct base values. For each of k layers, permute all current entries and take the successive prefix sums. The first prefix is its single entry. If u>0, perform this operation once more on just the last u+1 entries, leaving the earlier ones untouched. Each layer of length h takes h−1 scalar additions.

Every resulting vector is strictly increasing. In the partial layer even the smallest possible first tail entry exceeds every unchanged entry. The largest integer value at any stage is at most 2^t since each addition can at most double the current maximum. Thus modulo r there is no wrap under the theorem's hypothesis. To undo a layer take the first tail entry and then the successive differences **within** the tail. Sorting this recovered list restores the old tail. Its distinct entries identify the permutation. Recurse to the base chain. This proves injection from the controls into actual multisets and gives

    F_* = (m−1)! (m!)^k (u+1)!             for t≥m−1.

Group evaluation undoes each layer in reverse order by forming suffix sums of the corresponding point registers and routing them to the inverse slots. This costs h−1 additions per layer. The base schedule finishes the sum. For example m=3,t=2 gives (1,2,3) and (1,2,4). At t=4 there are twelve multisets. A mere permutation of the base would still give two. At r=7 six of the twelve have a zero entry. At r=5 the effective factor after dropping zeros, merging duplicate multisets and accounting for multiplicities is five. See the [wrap tests](programs.txt).

For t<m−1 use J^(1/m)≤ceil(m/l)≤2m/l and t!≥(t/e)^t, handling t=0 separately. For t≥m−1 the multinomial bound gives t!≤(k+2)^t (m−1)! ((m−1)!)^k u!. Hence F_*≥t!/(k+2)^t. Here k is bounded in terms of C and (t+1)/m is bounded above and below by constants. These estimates match (2) after taking m-th roots.

### Consequences when m grows

| Extra additions t | Effective gain F_*^(1/m) over one distinct multiset |
|---|---|
| 0 | Θ(1/m) |
| floor(δm), fixed 0<δ<1 | Θ_δ(m^δ) |
| d(m−1), fixed integer d≥1 | Θ_d(m^d) |
| floor(κ m ln ln m / ln m), fixed κ>0 | Θ_κ(ln ln m · (ln m)^(κ−1)) |

For the last row, (t/m) ln(t+1)=κ ln ln m+o(1). In particular κ=1 gives a diverging gain with g/m→1. A fixed κ below 1 loses to one distinct multiset. At t=m−1 the count is already (m−1)! with 2m−2 additions, the same addition count as the fixed consecutive schedule in [G19](../g19/COSTS.md). Exact finite constants can matter.

The related [draw theorem](COVERAGE.md) needs R/F_*^(1/m) large compared to m² where R=r^(1/m). A fast deterministic circuit for a fixed vector, a large formal family and a usable relation are three different requirements. In particular (1) says nothing about the cost of reading a full-width public scalar at no charge, implicit equations with auxiliary group variables, arbitrary field predicates or selection of many decompositions on the same tag.
