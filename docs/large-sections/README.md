# A multilinear partition for large projected classes

Continuing [#8223](https://github.com/isogeny-labs/crypto/pull/8223).
We use [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219) §2,
[CS #8220](https://github.com/isogeny-labs/crypto/pull/8220) §§1–5,
and [SK #8221](https://github.com/isogeny-labs/crypto/pull/8221) §5.

**Theorem.** For every fixed ε>0 the full linear primitive
(2,1,1) contribution in bins with

    n ≤ b^(17/11−ε)

has D=o(1). The previous exponent for this conclusion was 3/2.
This also removes the filtered large-class term of #8223 in
these bins. The exponent 4 in #8223 concerns reduction to that
term, with its value still open at larger n. This note does
not treat quadratic products.

The main idea is to partition the singleton labels in each
role so that every incidence query either accepts a whole piece
or has small mass there. We prove an overlap bound for the
three different choices of singleton. It matters because a
pair-dependent test can be inexpensive on one cut and expensive
on another.

## 1. Model and inputs

For N prime put b=N^(1/4). In the critical window k ≍ √N
take a uniform (k−3)-set in Z/N and the targets of CS as
environment. At one target take the multiplicity rows of
unordered triples of that sum with repetition. At each new
label use one pivot to eliminate its column from its new rows
and take their residual span modulo old rows. Use zero for old
labels or absent pivots. Use real ranks, equal to rational
ranks here. Types are equal residual spaces with mass μ equal
to their number of labels over N. A hit has a rank-two A and
distinct rank-one y,z outside A with span(y,z) meeting A in
rank one. In projective terminology A is a line.

Test at uniform distinct u,v and (1−r)u+rv with independent
uniform r off 0,1. Write

    D(G)=√N ‖E[G | r]−E G‖₂.

In type bins of masses (1/(2n_i),1/n_i] put n=min n_i. We
work separately on each bin triple and plane position. All
mass calculations use independent labels conditional on the
environment. We suppress fixed powers of log N from allowed
one-label weights as in CS. All errors save powers of b,
allowing these weights, bounded environment factors and bin sums.

We recall precisely the estimates used.

1. A scalar product of a pair vector with a singleton vector
   costs in D at most a constant times the expected product
   of their independent L² norms, on any cut. In particular
   a product of a pair indicator and a singleton indicator of
   joint mass p costs O(E√p). An arbitrary type table bounded
   by a constant on mass p costs O(E√(n p)) by RW (1).
2. A measure on dependent ordered triples of distinct labels
   having all pair marginals ≤1/N² per label pair has expected
   total O(log(b)/b) by RW (2). Dependence means a positive
   loss in dimension of the sum of the residual spaces.
   Also the independent probability of dependence on two or
   three labels is O(1/b) in expectation by CS §1 estimate 3
   with sample size two or three, allowing O(1/N) for repeats.
3. For threshold u₀≥16/b, remove whole types meeting a vector
   flat of dimension at most four nontrivially whenever their
   remaining total mass there is ≥u₀. The expected total mass
   removed is O(1/(b u₀)) by CS §2. Apply this separately to
   each tested role. All choices use deterministic tie breaking.

## 2. Determinants and pair defects

Use one generic linear projection to real vector dimension
four preserving the ranks up to four of all sums tested.
Only finitely many nonzero minors need be preserved. Encode A
by a nonzero wedge of a basis in dimension six and y,z by
nonzero vectors in dimension four. Let T(A,y,z) be the
coefficient of their exterior product in top degree. This is
trilinear. Its zero test Z is precisely dependence in this
sector. The three pair defects are

    y=z as points,      y in A,      z in A.

Their union B lies in Z and the hit indicator is Z−B.

Each defect alone factors on one cut and costs O(b^(−1/2))
by input 2. Intersections involving equality and containment
are the one event y=z in A. Give singleton y its unit point
coordinate and the pair (A,z) the z coordinate on incidence,
zero otherwise. The squared pair norm averages O(1/b).
For both points in A with y distinct from z the pair prescribes
the plane span(y,z). Let p=min(n_y,n_z) and m_A be the mass
of pool points on A of individual mass ≤1/p.

* If m_A≤b^(1/4)/p, use the heavier point bin as singleton.
  The other point must be incident with A and the pair lists
  ≤2b^(1/4) eligible singleton types, excluding equality. This
  costs O(b^(−3/4)) in expected squared norm product.
* Above this cutoff use unit plane coordinates on both sides. In each
  dyadic m_A bin [d,2d) a prescribing pair can be extended by
  ≥d/2 of third point types on its line distinct from both.
  Each pair of such a collinear triple has completion mass ≤2d.
  Input 2 applied after division by 2d bounds the expected
  prescribing pair mass by O(log(b)/b) per bin.

Thus inclusion-exclusion disposes of B. This is the contained
secant argument of CS §4. It remains to bound Z itself.

## 3. A weighted partition on each role

Choose a fixed 0<x<1/22 with n≤b^(3/2+x−c) for some c>0,
possible under the theorem. Set

    u₀=b^(−1/2−x),       λ=b^(−2x).

In each tested role keep the unremoved part of input 3 as
one piece. Partition its removed mass M separately as follows.
In a set of encoded vectors of span dimension d, extract any
proper subspace carrying ≥λ times the **initial** mass of
this set from the current remainder. Recurse on the extracted
points in their smaller span. Continue extracting at this
node until impossible and keep any final remainder as one
piece. There are at most 1/λ children and depth at most d−1,
hence O_d(λ^(1−d)) pieces including remainders. At a terminal
remainder any linear functional either vanishes throughout
or has mass of zeros there bounded by λ times the node’s initial
mass. In rank
one a nonzero restriction has empty zero set. To sum these
bounds across nodes, observe that at each depth the initial
sets are disjoint.

In particular on the point side a fixed A and an outside y
query the rank-three preimage A+y. When that plane is extracted the
extractions are rich projective lines or individual points,
with a remainder having little mass on each line at the
parent scale. Lines in turn split off rich points. This
implements a rich-line and diffuse-plane decomposition
simultaneously for all queries. On the plane side the six
wedge coordinates allow the same procedure for lines meeting
a fixed secant.

Let C_i denote a piece in role i, also writing its span as
V_i. For any two fixed actual inputs in the other roles, the
total mass of solutions of T=0 on pieces where the resulting
functional is **not** identically zero is at most

    q = u₀ + 6λ Σ_i M_i,         E q = O(b^(−1/2−x)).             (1)

Indeed on the unremoved piece a nontrivial query either asks
a point to lie in a rank-three flat or asks a plane to meet
a rank-two flat. The trimming bound applies in original space
by rank preservation. A dependent fixed pair gives an identically
zero query. The removed pieces use the depth sum just proved.
Input 3 gives (1). The three partitions have in total at most

    K = O(λ^(−5−3−3)) = O(b^(22x))                              (2)

Cartesian boxes. The random q is shared by all boxes.

## 4. Accounting for overlaps on different cuts

Inside each box define two tests, with i,j,k distinct and
x_i the actual vector in role i.

    F_i : T(x_i,V_j,V_k)=0 identically
    E_i : T(V_i,x_j,x_k)=0 identically

Arguments are always in role order. F_i is a singleton test
within the box, E_i a pair test. Let S be the indicator of
any F_i plus, where no F_i holds, the **sum** of the three
E_i indicators. This is a sum of at most six pair times
singleton products per box. For the union take the first true
F_i in fixed order. In each E_i term attach the three singleton
exclusions to their respective sides. Every product is
supported on Z. By input 1, Cauchy over boxes and input 2,

    D(S) ≪ E √(K Pr(Z | environment)) ≪ b^(11x−1/2).             (3)

The error Z−S is bounded by two and supported on two cases.

* No E_i holds on a zero. Every fiber has mass ≤q by (1).
* No F_i holds but E_i and E_j both hold. Fix x_j,x_k.
  Since F_k fails, some actual vector v_j in the piece of
  x_j makes T(V_i,v_j,x_k) nonzero on V_i. The condition E_j
  forces T(x_i,v_j,x_k)=0. For summation over **all** pieces
  of i the witness v_j must not vary with that piece. Choose
  a basis of at most six actual vectors of the fixed piece
  of j. At least one witnesses nonvanishing on each eligible
  V_i. Union over that basis and apply (1), giving ≤6q.
  Interchanging i,j bounds the other fiber. For the k fiber
  fix x_i,x_j and use failure of F_j with E_i, testing a
  basis of the fixed piece of i in T(v_i,x_j,x_k). Again
  the bound is ≤6q.

This proves a simultaneous O(q) completion bound for the
error support, with no box count in that bound. Restrict
to distinct labels when applying input 2. The omitted independent
mass is ≤3/N, harmless by n/N=o(1) with a power saving.
If p is the independent mass on distinct labels, divide its
measure by Cq before input 2. Consequently

    E√(n p) ≤ √(n E q · E[p/q])
             ≪ √(n b^(−3/2−x) log b).

The original error is a type table, so input 1 applies before
the independent mass split. This proves the full linear claim.

## 5. Relation to the filtered statistic

Use CS parameters with fixed 0<δ<1/1000. Large means projected
pool mass ≥h=b^δ/n. Throughout our range the CS coarse case
applies. Its pair-selected subtraction requires small-witness
mass ≥τ=b^(1−8δ)/n after trimming plane labels at ρ=b^(−1+3δ).
All those planes meet the fixed secant. Since τ>ρ there are
no eligible pairs. Thus CS subtracts nothing from large hits,
and no SK ruling subtraction is reached. Small hits on trimmed
roles and the remaining small hits are negligible by CS §§2–5
(or use RW §2 directly for the earlier discarded bins). The
optional RW §3 restriction on large classes loses negligible
mass in the norm estimate there. Alternatively the identity
of #8223 gives the filtered claim by triangle inequality from
the full test. No stability under arbitrary further pair masks
is asserted.

The limiting exponents in this argument are dictated by (2)
and (3). Improving the cost of the box products while preserving
the global fiber bound would extend the range.

## Native checks

Run `sh replay.sh` with C++17 and UBSan. See [source](check.cpp)
and [output](check.txt). The finite checks exercise the
multilinear accounting independently of the rank sampling law.

The fixture builds 55 planes spanned by 15 nonzero binary
four-vectors over the reals. For 80 deterministic weighted
partitions it computes universal tests by exhaustive category
enumeration. It checks witnesses on overcounted fibers, both
error signs and the bound 19 times the maximum partial fiber
mass in each role (one missed case and three overlaps at
factor six). The partitions are arbitrary so they also test
the accounting outside the recursive construction.
