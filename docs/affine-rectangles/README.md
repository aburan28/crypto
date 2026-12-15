# Signed bias on type rectangles and a sparse-ratio exclusion

We continue [ES #8229](https://github.com/isogeny-labs/crypto/pull/8229)
and [DS #8228](https://github.com/isogeny-labs/crypto/pull/8228).

**Results.** The affine discrepancy required by ES persists
after averaging over whole rectangles of labels cut out by
the other two types. One orientation of the bias works across
the selected rectangles, singleton types and environments.
When a second bin is comparable and the selected strip has
enough mass, the common ratio set must have size at least
N divided by a small power of b. ES alone required only about
√N ratios. The argument uses incidences twice, on different
parts of a Fourier projection. We leave open the dense case
and vanishing at the exponent-two endpoint.

## 1. Statement

Use ES §1. For prime N write b=N^(1/4), H=b². In the critical
window k ≍ √N the environment includes a uniform base of k−3
letters in Z/N and the targets. At one target use multiplicity
rows of unordered triples with repetition. For each new label
eliminate its column by a pivot in its new rows and take the
residual span modulo old rows, zero for old letters or absent
pivots. Equal real residual spaces are types with mass given
by label count over N. Fix bins (1/(2n_i),1/n_i], put n=min n_i,
and designate one minimizing role as singleton. Call the other
bin parameters n_u,n_v.

The linear test G is the indicator of a rank-two plane and
two distinct rank-one points outside it whose secant meets it
in rank one, restricted to the bins, times a product of three
one-label weights and an environment weight, all real and
bounded by one in absolute value. Order the labels as u,v
uniform distinct and singleton g(r)=u+(v−u)r for independent
uniform r off 0,1. Permuting positions permutes allowed ratios.
Write D(G)=√N ‖E[G | r]−E G‖₂.

Fix 0<δ<10^(−7), set L=b^(100δ), and suppose for large N

    H b^(−δ) ≤ n ≤ H b^δ,         D(G) ≥ b^(−δ).

**Rectangle theorem.** There is a common C ⊂ Z/N excluding
0 and 1 of size m≥b^(2−22δ) and an ES strip of budget B
with parameters π,w satisfying

    π ≥ b^(−3/4−5δ),
    b^(−8δ) √(B/(πb)) ≤ w ≤ b^(4δ) √(B/(πb)).

On a set of environments of probability ≥π b^(−20δ) there
are ≥nw b^(−20δ) distinct singleton types i in the strip,
each with a subset S_i of size ≥(N/n)b^(−20δ). There are
disjoint subsets U_j of the u types and disjoint subsets V_k
of the v types (one subset per type), common to all i within
the environment. With unit weights take whole types.

For each selected i there are rectangles U_j × V_k on which
the DS terminal signed residual with singleton type i takes
one common nonzero value. Together these rectangles contain
at least

    N(N−1) b^(−20δ) / (n (πw)²)                                 (1)

ordered distinct pairs. For every such rectangle, writing
X_i(u,v)=(|g(C)∩S_i|−m|S_i|/N)/√m, one has

    σ E[X_i | u in U_j, v in V_k, u≠v] ≥ b^(−11δ) π w,          (2)

with the same sign σ throughout. This is a bound on an average,
not a pointwise assertion about each map. The disjointness
and sizes imply at least n_u n_v b^(−20δ)/(2n(πw)²) rectangles
per selected i. In particular the result prevents cancellation
within those rectangles. The sets are obtained by common
signed level cuts of the three weights.

**Sparse-ratio exclusion.** The witnesses can be chosen so that

    if min(n_u,n_v) ≤ H L and w ≥ 1/L, then N/L^100 < m ≤ N−N/L.          (3)

Here w is the upper endpoint of the dyadic cell for the strip
mass. This is conditional on that cell, not a restriction on
all ratios appearing anywhere in the statistic. For example,
the strip condition follows from B≥π b^(1−100δ) by the lower
bound on w. The other pair role can have arbitrary type count.

## 2. Retaining signs in the inverse argument

We recall the exact inputs from ES §§3–4. Its strip is from
greedy extraction of the singleton types by meeting rank-four
flats through dyadic budget T comparable to b^(1−4δ). The
other roles use DS partitions up to budget B. The terminal
table J is the alternating sum over subsets of roles of the
tests that the determinant vanishes identically when the
specified inputs vary over their assigned spans. In particular
J is integer valued, |J|≤8, and depends only on types. The
determinant uses plane wedges and two vectors in generic
projection to dimension four. We need no extra restrictions
on J.

On the chosen environment cell of probability π the strip
mass is ≤w, the independent mass of support of J is ≤p, and

    π√(n p w) ≤ b^(2δ).

Let F be the conditional ratio profile of the weighted J
including the cell indicator. ES gives a real contrast h,
zero at 0,1, of sum zero and counting ℓ² norm one with

    Σ h(r) F(r) ≥ b^(−3δ)/2,         max |h| ≤ b^(−1+4δ).

For each singleton type i of the strip let G_i be the set of
ordered distinct pairs where J with i is nonzero. Use uniform
affine maps (equivalently ordered distinct pairs). Per cell
environment Σ_i Pr(G_i)≤2Nnp/(N−1). For any sum-zero contrast
k and real singleton function f_i supported on type i and
bounded by one, double transitivity gives

    E_g |Σ_r k(r) f_i(g(r))|²
      = N/(N−1) Var(f_i) Σ_r |k(r)|².

The sum of variances is ≤w. Thus the absolute score, summed
over i on G_i and averaged over environments with the cell
indicator, is O(π√(npw) ‖k‖₂), even with bounded pair factors.

Integrate the positive and negative levels of h, centering
each indicator by subtracting m/N for its size m. Their
integral with signs is h. Levels of size below b^(2−22δ)
cost O(b^(−1+4δ) b^(1−11δ) b^(2δ)) in total. The integral
of √m on the other levels is O(log N) by m(t)≤min(N,t^(−2)).
Thus a common level C works with the centered indicator
divided by √m. It misses both excluded ratios. Expand all
three one-label weights by signed indicators over [0,1],
leaving the pair sum intact. By triangle inequality outside
the integrals, there is a common sign and threshold per role
with absolute integrated score ≫ b^(−3δ)/log N. Split by the
nonzero value of J and the sign of the rectangle mean.
Dropping the bounded environment factor and constant J
multiplier leaves, for one value and sign,

    E_cell Σ_i Σ_selected rectangles Pr_g(rectangle) σ mean(X_i)
      ≥ b^(−4δ).                                                (4)

Here E_cell includes the indicator without renormalizing.
Every rectangle is restricted to distinct pairs. This selection
precedes the deletions below. In particular we have not taken
absolute values inside a rectangle.

For each i the sum of rectangle probabilities times squared
means is ≤|S_i|/N by Jensen and ES (4). Dropping means below
(2) costs O(b^(−11δ)π² n p w)=O(b^(−7δ)). Small S_i below
the stated size cutoff have total variance ≤2w b^(−20δ)
per environment. Cauchy bounds their cost by
O(b^(−10δ)π√(npw)). Types failing (1) have total selected
pair probability ≤2nw b^(−20δ)/(n(πw)²), so their cost is
O(b^(−10δ)). Environments with too few surviving types have
remaining variance ≤w b^(−20δ) each. On an event of measure
less than π b^(−20δ) the entire score is O(b^(−20δ)π√(npw)).
These estimates prove the rectangle assertion. For (3) we
use (4) before deletions.

## 3. Fourier projection forced by the score

Assume n_u≤HL, exchanging the pair roles and replacing C by
1−C if needed. Assume w≥1/L. Suppose for contradiction that

    H/L ≤ m ≤ N/L^100.

The lower bound follows from the choice of C. In each cell
environment project the function X_i of ordered distinct
pairs onto the disjoint rectangles using their means. If the
sum over i of squared projected norms were O(w/L) uniformly,
Cauchy in (4) would bound its left side by
O(π√(npw/L))=o(b^(−4δ)). Also, if N−m<N/L, the exact variance in ES (4) and Jensen
already give that bound on the distinct-pair rectangle means.
This proves the upper cutoff. We prove the lower cutoff next.

Extend X_i to independent pairs by the same sum over ratios,
counting multiplicities when u=v. Define P to be orthogonal
projection on the span of the U_j indicators in normalized
label L². It suffices to prove

    Σ_i ‖(P ⊗ I) X_i‖₂² ≪ w/L.                                 (5)

Indeed projection on product rectangles only decreases this
norm. To restrict to distinct pairs, a nonempty rectangle
after restriction keeps at least half its entries, since
diagonal entries number at most the smaller side. Removing
the diagonal before projection costs at most its full squared
norm times a constant in the squared bound, plus a constant
multiple of (5). The summed diagonal squared norm in the
independent measure is ≤mw/N because on u=v the extension
is √m times the centered indicator of S_i. This is negligible.
The change of normalization N/(N−1) is harmless.

Use the orthonormal additive characters of Z/N. Let Q project
onto the disjoint S_i indicators. In this basis both P,Q have
diagonal entries in [0,1] and traces ≤2n_u, 2nw respectively.
Write D=1−C, and define Y on a nonzero frequency s by

    Y e_s = m^(−1/2) Σ_{r in D} e_{rs} ⊗ e_{(1−r)s},    Y e_0=0.

Then X_i=Y 1_{S_i}. The positive operator Σ_i |1_{S_i}⟩⟨1_{S_i}|
is bounded by Q/n since each label density is ≤1/n. Therefore
the left side of (5) is at most

    Tr[(P ⊗ I) Y Q Y*] / n.                                    (6)

We estimate this trace by separating equal frequencies from
nonzero differences. This is where the Cartesian form of the
pair classes matters.

## 4. Nonzero frequency differences

In the trace expansion the second output frequency is the
same on both sides. For input frequencies s,s+d the first
outputs must therefore be a,a+d. At d≠0 the coefficient
matrix between the diagonals Q(s,s+d) and P(a+d,a) is

    K_d(a,s) = 1_D(a/s) 1_D((a+d)/(s+d)) / m

with undefined ratios omitted. Scaling by d identifies every
such matrix with K_1. We claim ‖K_1‖op ≤ L^(−3) for counting
ℓ². Given this claim, Cauchy over d and the two Frobenius
norms bound the absolute off-diagonal contribution by

    L^(−3) √(2n_u · 2nw) ≪ nw/L,

using n≥H/L, w≥1/L and n_u≤HL.

We use the Cartesian incidence bound of Stevens and de Zeeuw,
[Theorem 4](https://arxiv.org/abs/1609.06284). For an M by M
grid and J distinct lines in the prime field, when M≤J and
MJ≪N² the incidence count is O(M^(5/4) J^(3/4)+J). We also
use the bound M²J/N+√(N M²J) for any grid, by the second
moment of line counts over all directions (or Vinh). For
the latter, summing squared deviations from M²/N over all
affine lines gives M²(N−M²/N) by counting ordered point pairs.

Each row and column of mK_1 has ≤m ones and there are ≤m²
ones in total. Indeed r=a/s and t=(a+1)/(s+1) determine a,s
uniquely since r=t would force r=1. The omitted ratios 0,1
also ensure the degree bound. Removing rows or columns with
degree ≤m/L^10 costs at most 2L^(−5) in operator norm by
the row and column sum bound. There are ≤mL^10 high columns.
If the claim fails the high submatrix has ≥m²/(4L^6) edges
by its Frobenius norm. The number of ordered paths s,a,s'
through high rows is then ≫m³/L^22 by Cauchy.

Each path gives an incidence on the high-column grid with

    s' = (r/t) s + 1/t − 1,   r=a/s,   t=(a+1)/(s'+1).

The m² lines indexed by r,t in D are distinct. The incidence
recovers a, so there is no multiplicity loss. Pad the grid
to side M=ceil(mL^10). For m≤N^0.56 the Cartesian bound
applies and gives O(m^(11/4)L^(25/2)+m²). For m>N^0.56 the
second moment gives O(m⁴ L^20/N + √N m² L^10). Both are
o(m³/L^22) by H/L≤m≤N/L^100 and L≤N^0.0000025.
This proves the claim.

## 5. Equal frequencies

Put p_a=P(a,a), q_s=Q(s,s). The remaining trace term is

    m^(−1) Σ_{s≠0, a/s in D} p_a q_s.

Suppose it exceeds nw/L². Since Σ p_a≤2HL and Σ q_s≤2nw,
we must have m≤4HL³. Terms with p_a<L^(−4) cost ≤2nw/L⁴,
and those with q_s<L^(−6) cost ≤2HL/L⁶. Thus, for large N,
there are at least H²/L⁶ edges with p_a≥L^(−4), q_s≥L^(−6)
and a/s in D, using m≥H/L and nw≥H/L². The two vertex sets
have sizes at most HL⁶ and HL⁸ respectively. Remove vertices a
of degree <H/L^14. The remaining set A has size ≥H/L^13
since each degree is ≤m.

High diagonal values force additive structure even after
this deletion. In normalized Fourier convention p_a is the
Fourier coefficient at a of

    f(x)=Σ_j (1_{U_j} * 1_{−U_j})(x) / μ(U_j),

where convolution is normalized and empty sets are omitted.
This nonnegative function has mean ≤1 and maximum ≤2HL.
By Hölder against f, the additive energy of A satisfies

    E_+(A)=E_x |Σ_{a in A} e_a(x)|⁴
          ≥ (|A| L^(−4))⁴/(2HL) ≥ H³/L^70.

Consequently there are ≥H²/L^77 ordered pairs a,a' in A
whose difference lies in a set Δ of size ≤HL^96. Indeed
take differences of multiplicity ≥H/L^84. The others cost
at most |A|² H/L^84≤H³/L^72 in energy, and each retained
multiplicity is at most |A|≤HL⁶. The size bound follows by
dividing |A|² by the threshold, giving HL^96.

Each such pair has ≥H/L^14 choices of a neighbor s of a.
Thus there are ≥H³/L^91 incidences of points (s,a') with
lines y=r x−t, r in D and t in Δ. The point and line recover
a. Pad to a square grid of side ceil(HL⁸) and to ceil(H²L^101)
distinct lines, using m≤4HL³ and |Δ|≤HL^96. Both padding
sizes are available and the Cartesian hypotheses hold.
The resulting bound O(H^(11/4)L^86+H²L^101) is o(H³/L^91).
This contradiction proves the equal-frequency estimate.

Combining the two trace bounds proves (5), hence (3).
The estimates use the prime field assumption. For dense
sets the main term of the line incidence estimate can already
support the required path count. The argument gives no
vanishing theorem in that regime.

## Checks

Run `sh replay.sh` with C++17 and UBSan. See [check.cpp](check.cpp)
and [check.txt](check.txt). These finite checks exercise the
projection and incidence identities independently of the
asymptotic incidence theorem.

For five primes the replay compares the trace computed from
physical conditional means with both Fourier parts summed
together (absolute tolerance 10^(−11)). It checks the path
and difference incidence injections using exact modular
arithmetic, as well as the autocorrelation formula for the
projection diagonal.
