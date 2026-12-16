# Local star budgets and line intersections

We continue [AS #8226](https://github.com/isogeny-labs/crypto/pull/8226),
using [SS #8225](https://github.com/isogeny-labs/crypto/pull/8225),
[LS #8224](https://github.com/isogeny-labs/crypto/pull/8224)
and [RW #8219](https://github.com/isogeny-labs/crypto/pull/8219).

**Theorem.** For every fixed ε>0 the full linear primitive
(2,1,1) test has D=o(1) for

    n ≤ b^(15/8−ε).

AS reached 9/5. We reduce the number of categories at budget
R from O(R³) to O(R²) for stars and O(R^(5/2)) for points.
For points we allow a larger completion bound on exceptional
pairs and estimate their *total* mass. The top bins and
quadratic correction remain open.

## 1. Notation and inputs

Use AS §1. For prime N set b=N^(1/4). The environment includes
a uniform (k−3)-set in Z/N in the critical window k ≍ √N and
the targets. At one target form the multiplicity rows of
unordered triples with repetition. For each new label eliminate
its column by a pivot on its new rows and take the residual
span modulo old rows, zero for old letters or no pivot. Ranks
are real. Equal residual spaces form types with label mass
μ equal to count divided by N. Use bins (1/(2n_i),1/n_i]
and designate a role attaining n=min n_i as heaviest.

A hit consists of a rank-two A and distinct rank-one points
y,z outside A with span(y,z) meeting A in rank one. Test at
uniform distinct u,v and (1−r)u+rv with r independent uniform
off 0,1. Put D(G)=√N ‖E[G | r]−E G‖₂. We suppress fixed
polylogs for the permitted one-label weights. Power savings
allow these weights, bounded environment factors and sums
over bins, plane positions and targets. We can assume
n≥b^(7/4) by AS. Mass means independent-label probability
conditional on the environment.

As in LS §2 use a generic projection to vector dimension four
preserving ranks up to four on the finite configuration.
Encode A by a basis wedge and points by vectors. Let Z be
the zero indicator of their trilinear exterior product.
This tests dependence. We remove the union of the pair defects
(y=z, y in A, z in A) only at the end by LS §2. All flat
counts are in original space, padded to dimension ≥4 if needed.

We recall three estimates.

* A bounded table on mass p reading only K categories of one
  role costs O(E√(Kp)) in D by SS §1. K can be random.
  Arbitrary type tables can take K≤2n.
* A measure on dependent triples of distinct labels with every
  pair marginal ≤1/N² per ordered pair has expected total
  O(log(b)/b) by RW (2). Also E Pr(Z given environment)≪1/b.
* Extract up to R groups maximizing remaining mass among a
  fixed family of tests, with deterministic ties. Each group
  must have one direction per label in a common flat of rank
  ≤4. For extracted mass M_R we use

      ‖M_R‖₂ ≪ √(R log(b)/b),     max remaining ≤ M_R/R.          (1)

  This is AS §2, valid also up to R≤b^(3/4). Indeed selected
  directions span rank ≤4R. In a uniform s-set the expected
  rank loss conditional on the environment is ≥s M_R−4R,
  with unconditional upper bound O(s²/b) for s≤b. At
  t≥16R/b through 1 use s=ceil(8R/t) to get tail O(R/(bt²))
  and integrate. In particular let ρ bound the mass of any
  role meeting any one rank-four flat, taking the maximum
  over roles and flats. Then ‖ρ‖₂≪√(log(b)/b).

## 2. A second trimming scale

Choose 0.70<θ<3/4 with 3/2+θ/2>15/8−ε. Let T be the largest
dyadic budget ≤b^θ. Extract T groups in the heaviest role by
meeting any rank-four flat. Write M=M_T and a=M/T. The
remainder meets every such flat in mass ≤a.

We give details of paying for the removed part since using
only the first budget in AS would lose the desired exponent.
Take B comparable to b^(0.58), dyadic. The first B groups
are negligible by the proof of AS §3 with T there replaced
by B. Indeed its squared bound, up to polylogs, is

    n b^(−2) √(B/b^(2/5)) ≤ b^(−0.035).

On groups B+1 through T use AS §§4–6 with final budget B
and the heaviest role restricted to this strip. The required
rank-four cap is M_B/B by greed. The initial and increment
bounds there hold since 0.58<3/5, independently of the final
type count. For the terminal residual let p be its support
on distinct labels with different point types. AS (2)
gives E[p/q_B]≪log(b)/b where ‖q_B‖₂≪√(log(b)/(Bb))
by (1) applied to the greedy masses in AS §4. There are at
most 2nM types in the strip. Cauchy twice bounds the squared
terminal cost up to constants by

    n E[M q_B] E[p/q_B] ≪ n b^(−2) √(T/B) (log b)².

The power is ≤−0.04. Equal points and literal repeats add
O(√(Eρ)+√(n/N)) in cost as in AS §5. Thus we need only the
remainder at T. All restrictions here are one-label masks.

## 3. Signed tests with enlarged spans

Keep the heaviest remainder in one category. Use its **full
ambient encoded space** as its assigned span. Other point
categories use their actual spans. When a point is heaviest
call it y. Then A is partitioned into extracted stars and a
remainder. Star subcategories use actual spans, while the
remainder uses the full six-dimensional wedge space. For a
heaviest plane this same full space applies to all remaining A.

Let U_J test identical vanishing on the assigned spans of
roles in J with other arguments fixed. Put

    L = Σ_J (−1)^|J| U_J,      U_empty=Z.

As in SS §2 this bounded table is supported on Z. Refining
one role changes L by a table reading only that new category
and the other actual labels. This uses only nesting of the
categories. The assigned spans contain the actual vectors.

Here is the fiber rule with these conventions. Pair summands
differing in the varying role i. If L is nonzero, one query
from the other two fixed inputs or their assigned spans
vanishes at the actual input but not identically on its
piece. For actual spans it suffices to test actual bases,
so there are O(1) candidate queries independent of the
varying piece. For full spans use the following identities
before expanding any other actual span.

* Varying A over the full wedge space asks for equal point
  directions. Varying y over the full point space asks for
  z in A. Varying both fully is impossible at nonzero z.
* For a variable point, the extra queries from the other
  full roles thus ask for a single point or membership in
  a rank-two A. With an actual span on the other side take
  its actual basis, imposing all those conditions. A failure
  of universality is witnessed by one basis member.
* For variable A the extra queries ask that A contain a
  specified point. This is a system of linear equations on
  wedges. Its zeros are in a star. All other nontrivial
  actual plane queries ask to meet a fixed secant. Thus
  the plane fiber is always O(ρ), and O(a) for heaviest A.
  For a full heaviest point the same rule gives O(a), since
  every nontrivial point query lies in a rank-three flat.

These facts follow by taking exterior products with arbitrary
vectors or wedges. For a system of linear equations not
identically zero on a piece, one nonzero equation suffices
for an upper bound inside that piece.

## 4. Local budgets

Double R from 1 to T, one partition at a time. The following
estimates allow adjacent mixed stages, using each actual
budget in its construction and the smaller R in bounds up to
constants. Put d=R^(3/4).

For each nonheaviest point role take R greedy extractions by
rank-three flats P_i. For nonheaviest A take R greedy stars
through projective points. Always stop on zero maximum.
The defining flats within a role are distinct. In either
construction let m_i denote group masses and H their sum.
For H>0 give each extracted group a divisor

    D_i = R m_i/H + d     for points,
    D_i = R m_i/H + 1     for stars.

With H=0 there is only the remainder. Inside each group
apply the SS rank-three recursion. At a node of initial mass
m extract proper subspaces of remaining mass ≥m/D_i, recurse
on each, and keep the final remainder. There are at most two
dimension drops. Indeed star wedges have a common factor and
span dimension ≤3. Thus there are O(D_i²) pieces per group.
The partial zeros of any linear query (also a system) on
pieces where it is not universal cost O(m_i/D_i) there,
by summing thresholds over nodes at each depth. For points
one may run the recursion directly in original space since
projection preserves the ranks in P_i. The top remainder
stays one piece. When doubling resume at the same nodes with
the same initial masses. Divisors never decrease since H/R
is nonincreasing by greed. The partitions are nested and
the category counts, by summing squares, are

    O(R d² + R²)=O(R^(5/2)) for points,     O(R²) for planes.

Use a common bound

    q=C(1/N + a + R/n + Σ_roles H/R),

where the sum uses the nonheaviest roles with their own
budgets. Then ‖q‖₂≪√(log(b)/(Rb)) by (1), since
R/n≤1/√(Rb) in our range. Take C sufficiently large.

On any fixed star of center p the plane fiber costs O(q).
The unextracted part costs ≤H/R by greed. The extracted
group centered at p costs O(H/R) by the fiber rule and
its divisor. Each other star shares at most one plane type
with this star, of mass ≤1/n. This is why the local bound
suffices without summing all partial-query costs.

For a nonheaviest point z, fixed A,y, its entire L fiber
has mass O(q R/d) by the fiber rule, greed on the remainder
and Σ m_i/D_i≤H/d. Moreover the part inside any one extracted
group is O(q). We next reduce the first bound to O(q)
outside a small set of pairs.

## 5. Exceptional pairs

Use the following argument separately for each nonheaviest
point, calling it z and the other point y. Thus A or y is
heaviest. Ignore equal points for now.

For fixed A,y, all possible z on the support lie in a bounded
list of rank-three flats D containing A, or on A itself.

* If y is outside A, use D=A+y by Z.
* Suppose y is in A but z is outside A. When A is heaviest,
  all terms varying A are false at distinct y,z, including
  those also varying z or y, since their spans contain the
  actual inputs. Terms with both A and y fixed cancel on
  pairing in z. A remaining nonzero difference must involve
  varying y. Some actual basis member y' outside A must exist
  (otherwise the query is universal in z), and z lies in
  A+y'.
* When y is heaviest and in A, terms varying y require z in
  A and vanish here. Terms fixing both A,y cancel as before.
  For a full plane span the equality test fails. For an
  extracted star a surviving difference requires every plane
  of its piece to meet span(y,z), with some actual plane A'
  not containing y, since otherwise the query is universal.
  Choose such a basis member. It shares the star center with
  A, and its meeting with span(y,z) is different from y.
  Consequently z lies in A+A', of rank three.

These lists depend only on A,y. In the first case y lies in
D and in the other cases y lies in A. Rank conclusions are
in original space by preservation of ranks up to four.

For a listed D, at most one P_i equals D. Intersections of
rank ≤1 contribute at most R/n. Rank-two intersections cost
O(q) per group. Use the same estimates for z on A itself.
Thus the z fiber costs O(q) unless one of the following occurs.

1. At least d groups have P_i containing A.
2. For at least d groups, A meets P_i nontrivially without
   being contained in it and y lies in A+P_i.

Indeed when D intersects P_i in a line different from A,
that line meets A in D and spans D together with A. The
unextracted remainder always costs O(q) by §4.

The first event uses at most O((R/d)²) possible A, since
two distinct P_i contain at most one common rank-two space.
For d<2 use the same argument with a threshold of two,
absorbing one group in the good bound. The second event has
pair mass O((R/d) aρ). For each i the mass of A meeting P_i
is at most a if A is heaviest and ρ otherwise. For fixed A
the flat A+P_i has rank ≤4, so the possible y cost at most
ρ in the first case and a in the second. Sum and divide by d.

Writing p_bad for the support mass lost by setting aside
both events in all applicable roles, we obtain

    p_bad ≪ q (R/d)³/n + q (R/d)² aρ.

Put Q=(Rb)^(−1/2). By (1) and Hölder on the square roots,
up to polylogs,

    E√p_bad ≪ √(Q R^(3/4)/n) + R^(1/4) Q b^(−1/4)
             ≪ √(Q/b).

Indeed b R^(3/4)≤n and the second term equals √(Q/b).
This is the balance determining the divisor d.

## 6. Transfer and summation

On remaining support with distinct point types both point
fibers cost O(q). When A is heaviest its fiber also costs
O(q), so RW gives E[p/q]≪log(b)/b for this mass p. Otherwise
apply AS §5. In detail, for each pair y,z with plane completion
mass β above a large constant times q, give the pair its
independent weight times β. Draw two independent completing
planes A,B and retain different meetings on the secant.
Assign a contained secant a fixed meeting such as y. The star
bound keeps at least half the weight. Push to (A,B,y), a
dependent triple of distinct labels since y,z lie in A+B.
The plane-point marginals cost O(q)/N² by cancellation of
one draw and the z bound. For fixed planes the y mass in
A+B is ≤a, the z mass for each y is O(q), and the remaining
factor 1/β is O(1/q). This gives the same pair bound.
RW on this measure and directly on smaller β proves the
claim. These bounds concern support only.

Equal point types cost O(ρ/n) in mass by §3. Literal repeats
cost ≤3/N. Cauchy on E[p/q] and §5 now give for the entire
support, up to polylogs,

    E√p_all ≪ √(Q/b) + b^(−1/4)/√n + N^(−1/2).

At R=1 the approximation Z−L costs O(b^(−1/2)) since each
term reads a bounded category on one side and lies in Z.
Each change of L uses O(R^(5/2)) categories and has support
in the union of the two residual supports. Taking the smaller
of this category count and 2n as in AS §6 gives cost

    O(R b^(−3/4) + b^(−1/4) + √(n/N))

up to polylogs. This saves a power by θ<3/4. At T use the
2n bound on L. The leading cost is O(√n b^(−3/4−θ/4))
up to polylogs, negligible by choice of θ. This proves the
claim without assuming stability under extra pair masks.

## Checks and limits

Run `sh replay.sh` with C++17 and UBSan. The finite checks
in [check.cpp](check.cpp) test incidence implications and
budget arithmetic independently of the sampling bounds.
See [output](check.txt). The proof pays for exceptional pairs
by a first moment over the intersecting groups. Further gains
may require controlling how the same pairs repeat among those
groups.

The fixture exhausts lines and planes in four vector dimensions
over the two-element field. For the endpoint defect it evaluates
all eight universal tests by enumeration, including both full
ambient assignments and pencil examples. It also checks the
divisor sums on decreasing group weights. This checks incidence
identities valid over either field. It does not simulate the
random additive environment or the generic real projection.
