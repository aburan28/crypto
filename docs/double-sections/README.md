# Charging individual line sections reaches exponent two

We continue [PS #8227](https://github.com/isogeny-labs/crypto/pull/8227)
and use [AS #8226](https://github.com/isogeny-labs/crypto/pull/8226),
[SS #8225](https://github.com/isogeny-labs/crypto/pull/8225),
[LS #8224](https://github.com/isogeny-labs/crypto/pull/8224)
and [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219).

**Theorem.** For every fixed ε>0 the full linear primitive
(2,1,1) test has D=o(1) in bins with

    n ≤ b^(2−ε).

PS gave 15/8. The gain comes from charging only the part of a
point fiber contributed by each intersecting group and refining
earlier, potentially heavier groups more finely. Dyadic strips
of the heaviest role allow the same estimate to pay for every
trimming scale. This leaves the endpoint n comparable to b²,
larger bins and the quadratic correction open.

## 1. Inputs

Use PS §1. N is prime, b=N^(1/4). The environment includes a
uniform (k−3)-set in Z/N in the critical window k ≍ √N and
the targets. At one target use multiplicity rows of unordered
triples with repetition. At each new label eliminate its column
from the new rows with a pivot and take the residual span
modulo old rows. Use zero for old labels or absent pivots.
Ranks are real. Equal spaces form a type with mass μ equal to
label count over N. Use bins (1/(2n_i),1/n_i] and call one
role attaining n=min n_i heaviest. By PS we may assume n≥b^(7/4).

A hit uses a rank-two A and distinct rank-one points y,z
outside A with span(y,z) meeting A in rank one. Test uniform
distinct u,v and (1−r)u+rv with r independent uniform off 0,1.
For a statistic G put

    D(G)=√N ‖E[G | r]−E G‖₂.

Mass means independent-label probability conditional on the
environment. Below ≲ suppresses fixed powers of log N. Power
savings allow the usual one-label weights, bounded environment
factors, sums over bins, both targets and all plane positions.

As in LS §2 project generically to vector dimension four
preserving ranks up to four on the finite configuration. Encode
A by its basis wedge and points by representatives. Write Z for
the zero indicator of their trilinear exterior product. This
tests dependence. LS §2 removes the union of the pair defects
(y=z, y in A, z in A) in D, so we work with Z and remove that
union only at the end. Count flats in original space, padded
to dimension at least four as needed.

We use the following estimates from PS §1.

* A bounded table on mass p reading just K categories on one
  side and arbitrary labels on the other costs ≲ E√(Kp) by
  SS §1. K may depend on the environment. A type table on
  heaviest-role mass w can use at most 2nw categories there.
* A measure on dependent ordered triples of distinct labels
  with all pair marginals ≤1/N² per ordered pair has expected
  total ≲1/b by RW (2). Also E Pr(Z given environment)≲1/b.
* Greedily remove groups of maximum remaining mass among a
  fixed family of tests, using whole types, deterministic
  ties and stopping at zero. Each group must have one
  direction per label in a common flat of rank ≤4. For total
  mass H_j removed through j groups we use

      ‖H_j‖₂ ≲ √(j/b),       max remaining ≤ H_j/j.              (1)

  The proof extends through j≤b. Selected directions span
  rank ≤4j, so on a uniform s-set conditional expected rank
  loss is at least s H_j−4j. The unconditional upper bound
  is O(s²/b) for s≤b by AS §1. For 16j/b≤t≤1 take s=ceil(8j/t)
  to get tail O(j/(bt²)) at t and integrate its minimum with
  one. The initial interval contributes O((j/b)²) to the
  second moment. In particular the maximum ρ over all roles
  of mass meeting any one rank-four flat has ‖ρ‖₂≲1/√b.

## 2. The strips

Take T the largest power of two ≤n/b, so T≤b^(1−ε).
Extract T groups on the heaviest role by meeting rank-four
flats. Write M_j for their cumulative masses, extending
constantly if exhausted. Use the following disjoint strips,
each with terminal budget B, available mass w, and cap a
on mass meeting any one rank-four flat.

| Strip | B | w bounded by | a |
|---|---|---|---|
| First group | 1 | M₁ | ρ |
| Groups j+1 through 2j, dyadic j<T | j | M_{2j} | M_j/j |
| Remainder | T | 1 | M_T/T |

Skip empty strips. Greed and (1) give, including the remainder,

    ‖w‖₂ ≲ √(B/T),      ‖a‖₂ ≲ 1/√(Bb).                          (2)

Indeed T≤b. Using √(B/b) on the extracted strips would also
work. No independence of these masses is needed.

Fix one strip and double budgets R from 1 through B on the
other roles. We allow adjacent mixed stages (R or 2R), using
the smaller R in bounds and each role's own budget in its
construction. Put Q_R=1/√(Rb).

## 3. Partitions and signed residual

Keep the heaviest strip as one category assigned the full
ambient encoded space. Extract R groups on each nonheaviest
point role by rank-three flats P_i. If A is not heaviest, call
the heaviest point y and extract R groups of A by stars,
meaning all planes through a given projective point. Within
a role the defining flats or centers are distinct. Use mass
m_i for group i, zero after exhaustion, H_j=Σ_{i≤j} m_i.
Define a common envelope over these roles and dyadic j≤T,

    W = b^(−1/2) + max H_j/√j,       ‖W‖₂ ≲ b^(−1/2).             (3)

This follows by (1) and summing the dyadic second moments.
Monotonicity gives m_i ≤ C W/√i. Assign divisors

    D_i=R/√i for points,       D_i=1+R m_i/H_R for stars.

For stars with no extracted mass there are no divisors.
Each group spans dimension ≤3 in its encoding, since star
wedges share a factor. Use PS §4's recursion. At a node of
initial mass m remove proper subspaces of remaining mass
≥m/D_i, recurse on the extracted subsets, and keep the
remainder as a piece. At most two dimension drops give
O(D_i²) pieces per group. Resume on doubling with the same
initial node masses. The divisors are nondecreasing by greed,
so these are nested partitions. Keep the unextracted remainder
as one category. Summing the squares gives

    K_point ≪ R² log(2R),       K_plane ≪ R².                     (4)

Use actual spans for the resulting pieces except for the
full heaviest span and the full wedge space assigned to the
unextracted plane remainder. Write U_J for identical vanishing
when roles in J range over their assigned spans and other inputs
are fixed. The signed residual is

    L = Σ_J (−1)^|J| U_J,         U_empty=Z.

It is bounded and supported on Z. A change from refining one
role reads only its new category on that side, since terms
omitting the role cancel.

We spell out the fiber estimates of PS §§3–4 with the new
divisors. Pair terms differing by the variable role. On the
support of L some query vanishes at the actual input but
not identically on its piece. Actual bases of the other pieces
and the fixed inputs give a bounded list of possible queries
independent of the varying piece. Full wedge variation tests
point equality, full point variation tests membership of the
other point in A, and varying both fully is impossible for
a nonzero remaining point. Thus a nontrivial point query
lies in a flat of rank ≤3, and a nontrivial plane query
asks for a secant meeting or containment of a point. These
tests are linear systems in the variable. On each recursive
remainder a system nonzero on its span has its zeros in a
proper subspace of the node, hence costs at most the node
threshold. Sum by depth to get O(m_i/D_i) on group i.

Set q=C(a+W/√R+R/n), taking C sufficiently large. Then
‖q‖₂≲Q_R by (2)–(3) and R≤T≤n/b≤b. In particular:

* The heaviest fiber costs O(a), and any plane fiber O(ρ).
* A nonheaviest point remainder costs O(q) by greed. Within
  each extracted point group its fiber costs at most

      C' m_i/D_i ≪ W/R.                                         (5)

* For fixed points the plane fiber through any given center
  costs O(q). The unextracted remainder costs ≤H_R/R. A
  group with that center costs O(H_R/R) by its divisor.
  Each other star shares at most one plane type, of mass ≤1/n.

## 4. Charging only the participating points

For each nonheaviest point, called z, fix A and the opposite
point y. Ignore y=z for now. On support, z lies on A or in
one of boundedly many rank-three flats D containing A and y.
For y outside A take D=A+y. For y in A and z outside A,
terms fixing A,y cancel in the z difference. If A is heaviest,
varying A gives zero indicator value since the points differ.
A surviving difference therefore uses variation of y with some
basis member y' outside A and forces z into A+y'. If y is
heaviest, varying y requires z in A. A surviving difference
then varies A within a star piece, since full wedge variation
fails. Some basis member A' does not contain y (otherwise
the query is universal in z) and meets span(y,z). As A,A'
share a center, z lies in A+A'. This proves the list claim
including endpoint defects, as in PS §5.

Use one such list for each fixed pair. Assign a participating
z to A itself when on A, otherwise to one listed D containing
it. Rank ≤1 intersections with P_i contribute O(R/n) across
groups. Equality D=P_i costs O(W/R) per listed D by (5).
It remains to consider lines (rank two).

**Lines different from A.** When D∩P_i is such a line,
A meets P_i and y lies in A+P_i of rank at most four.
The mass of eligible pairs A,y is at most aρ. Indeed A
or y is heaviest and the two successive caps apply in
either order. Charge only the z mass in group i at this
pair, bounded by (5). Thus the entire mass set aside for
these lines is at most

    p₁ ≪ Σ_i aρ m_i/D_i ≪ aρ W.                                 (6)

No bound on the opposite point fiber is required. When both
points have large completion sets, apply this charge in each
role and take the union. Counting the whole fiber for each
group would lose the gain in (6).

**The line A itself.** Put k(A)=#{i : A contained in P_i}.
For k≤2√R retain these contributions. They cost O(W/√R)
in the z fiber. For larger k, two distinct P_i contain at
most one common rank-two space, so Σ_A k(A)(k(A)−1)≪R².
In particular Σ_{k>2√R} k ≪ R^(3/2). Set aside just the
contributions from those containing groups. By (5), the
type cap and unrestricted y mass ≤1, their mass is

    p₂ ≪ R^(3/2) W/(n R) = √R W/n.                              (7)

On the remaining support both point fibers now cost O(q).
All removals here are estimates on support, not separate
factorizations of pair-selected masks.

## 5. Transfer and moments

For the remaining mass p on distinct labels with distinct
points, E[p/q]≲1/b. When A is heaviest this is RW directly.
Otherwise use AS §5. For plane completion mass β≤C₀q use
RW directly. Above this threshold weight the pair by β,
draw two completing planes independently by mass and keep
different meetings on the secant. Assign a contained secant
the meeting y. By the star estimate at least half the weight
survives for sufficiently large C₀. Push to the planes and y.
These are distinct labels and dependent, since the secant
lies in the sum of the planes. Plane-point marginals cost
O(q)/N² by summing out one draw and using the z bound.
At fixed planes y lies in their rank-at-most-four sum, hence
costs ≤a. For each y the z bound is O(q), and the remaining
factor 1/β is O(1/q), giving the required plane-pair bound.
Apply RW after normalization. Equal points separately cost
O(ρ/n) in mass by the plane fiber bound, and literal repeats
have independent mass ≤3/N.

Let p_all denote the full support mass. For g=1 or g=w put
G=‖g‖₂. We obtain

    E√(g p_all) ≲ √(G Q_R/b) + b^(−1/4)/√n + N^(−1/2).          (8)

Indeed Cauchy on E[gq] and E[p/q] proves the first term
for p. For (6), Hölder on the four square roots gives

    E√(g aρ W) ≤ √(G ‖a‖₂ ‖ρ‖₂ ‖W‖₂) ≲ √(G Q_R/b).

For (7), E[g W]≤G ‖W‖₂ and Rb≤n give the same bound.
For the last two terms use g≤1. The category estimate is
applied to the original type table, splitting only its mass.

## 6. Summation

At R=1 the approximation Z−L costs ≲b^(−1/2) since each
summand reads one bounded category and lies in Z. At each
doubling the support of a change lies in the union of its
two residual supports. Use (4) or 2n categories, whichever
is cheaper, and (8) with g=1. The cost is at most

    ≲ (R/b)^(3/4) + b^(−1/4) + √(n/N).

This saves a power since R≤T≤b^(1−ε). At B use at most
2nw categories and (8) with g=w. The leading squared cost
is bounded up to polylogs by

    n ‖w‖₂ Q_B/b ≲ n/(b √(Tb)) ≪ √n/b.

This also saves a power. The dyadic strip and stage counts
are logarithmic, proving the claim. At n comparable to b²
the two estimates lose slack. The proof gives no example
of a surviving signal.

## Checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). The checks concern the deterministic
charges and scaling identities. They do not test the sampling
law or establish an endpoint result.

The fixture uses eight rank-three subspaces in five binary
dimensions, seven sharing an axis. It exhausts rank-two
spaces and outside points, checking the line implications,
pair count and a weighted version of (6) with prescribed
local caps. It compares charging each section once with
charging the whole participating fiber at each section.
The groups need not be greedy for those checks. A separate
sweep checks the divisor and terminal strip arithmetic.
