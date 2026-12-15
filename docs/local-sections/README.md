# Local sections give the full small-class range

Continuing [RM #8222](https://github.com/isogeny-labs/crypto/pull/8222)
and [SK #8221](https://github.com/isogeny-labs/crypto/pull/8221).

**Theorem.** For fixed 0 < δ < 1/1000 and n ≤ b^(4−80δ),
the linear primitive (2,1,1) statistic equals the filtered
large-class term of SK up to o(1) in D, with the same weights
and bin conventions as RM. This improves the limiting exponent
from 7/2 to 4. For every fixed ε>0 take δ sufficiently small to
cover n≤b^(4−ε). The assertion leaves open the bins closest to
b⁴=N, the large term itself and the separate quadratic test.

The main step bounds the number of four-flats through one
anchor. We count intersections **inside each local support**.
This only requires n a³ ≫ η² with a growing ratio, improving
on the preliminary condition n a⁴ ≫ η³ in [initial.md](initial.md).
We also sum the actual uncovered mass over four-flats.

## 1. Inputs and scales

Use the additive triple model in RM §1. N is prime, b=N^(1/4),
the base has k−3 uniformly sampled letters with k ≍ √N in
the critical window. For one target use unordered triples with
repetition. For each new label eliminate its column from new
multiplicity rows by a pivot and take their residual span modulo
old rows, zero for old letters or absent pivots. Types are equal
real residual spaces, with mass μ equal to label count over N.
Rank means vector dimension. A hit consists of a rank-two A
and two distinct rank-one points outside A whose projective
secant meets the projective line A. Take the linear test at
uniform distinct u,v and (1−r)u+rv, r uniform off 0,1 independently.
For the statistic G put D(G)=√N ‖E[G | r]−E G‖₂.

For type masses in (1/(2n_i),1/n_i] put n=min n_i. A type mask
of independent-label mass p conditional on the environment
costs O(n E p) in squared D by RM §1, suppressing polylogs.
All errors save powers so the permitted one-label weights,
bounded environment factors and logarithmic bin sums are harmless.
By RM we may assume n>b^(7/2−20δ). Put

    h=b^δ/n,    t=b^(−2+6δ),    η=b^(−1+2δ),    a=b^(2−14δ)/n.

Small hits have mass <h in the class of outside points with
the same projected direction modulo A in the pool of types
of mass ≤1/n. Apply SK through §5 and RM §§2–3 through the
marked-degree trim only. These inputs hold over our whole
range. In particular the list pruning ratio in RM §2 is
O(n b^(−4+26δ))≤O(b^(−54δ)), and the trimming cost is
O(b^(−δ) log b) before weights. We recall their outputs.

* Each remaining ordered endpoint pair names a rank-four H and
  a ruling R of a smooth split quadric there. Its secant is
  an opposite generator. The possible planes have total mass
  ≤w_R, the mass of the ruling on its list. Including H in R,

      Σ_{R in H} w_R ≪ t,      E Σ_R w_R ≪ n b^(−2+10δ) log b.    (1)

* Let X_R be the support of both endpoints of pairs naming R.
  Each opposite generator has X_R mass ≤2h. Indeed, if used,
  all its points except the intersection with one small witness
  project together modulo that witness. The exceptional type
  weighs ≤1/n. Thus either endpoint fixed leaves mass ≤2h for
  the other, since each point lies on one opposite generator.
* The surviving pool points have a marked graph with loops,
  every neighborhood of mass ≤η. Any five draws in one four-flat
  contain a marked pair, including repeated draws. This follows
  by saturating pair capacities on dependent five-sets in RM §3.
  The trim and graph are independent of the choice of a.

We use

    n a² ≥ b^(52δ),     n a³/η² ≥ b^(114δ),     h=o(a).          (2)

## 2. Local multiplicity lemma

Fix a point y and its marked neighborhood of mass ≤η. Consider
distinct rank-four H through y. For each H suppose a split
quadric through y in H carries a subset Y_H of mass m_H≥a
such that every proper subspace of H has <m_H/100 of this
mass and at least m_H/20 lies in the neighborhood. Then

    number of such H ≪ (η/a)².                                  (3)

Keep just the neighbors from Y_H and delete **both** generator
lines through y. At least 3m_H/100 remains. Scale down its
measure by a constant factor to mass A=a/100, writing ν_H=f_H μ
with 0≤f_H≤1. Each proper subspace carries at most A/3.
For r such flats, Cauchy on the neighborhood gives

    r² A²/η ≤ ∫(Σ f_H)² dμ ≤ r A + Σ_{H≠K} ∫ f_H f_K dμ.

For fixed H, intersections H∩K have rank at most three and
contain y. Rank at most two contributes at most 2/n each.
Indeed a projective line through y either meets the quadric
in at most two points or was deleted. The only lines on a
split quadric through y are the two generators, as is seen
by writing the quadric as the rank-one two-by-two matrices.

For the rank-three intersections D, set s=A²/(4η). Those
with ν_H(D)<s cost at most s each. Also 2/n≤s for large N by
(2) and η≥A when any H qualifies. For the distinct remaining
D inside this **fixed H** let U=Σ_D ν_H(D) and let l count them.
Two distinct D meet along a projective line through y, hence
their ν_H overlap is ≤2/n by the same deletion. Cauchy gives

    U² ≤ A(U+2l²/n),     l≤U/s,     A/(n s²)=O(η²/(n a³))=o(1).

Thus U≤2A. For one D the other flats K containing D are
disjoint outside D, because D and any outside point span K.
Each carries ≥2A/3 outside D in the neighborhood, so there
are at most 3η/(2A) such K. Consequently all heavy intersections
for fixed H cost ≤3η. Summing,

    r² A²/η ≤ r A + r² s + 3rη,

proving (3). No common equation for quadrics in different
flats is needed, even when their plane conics coincide.

## 3. Separating the endpoint mass

Call a subset diffuse if every proper subspace of its span
has less than 1/100 of its mass. For each R mark all rank-two
and rank-three spans of diffuse subsets of X_R with mass
≥a/100³. As in RM §4 there are O(1/a) distinct spans globally
of each rank. Here are the details needed for summation.

A qualifying line contains three points, lies on the quadric
and belongs to R by h=o(a). Distinct lines intersect in at
most one point. A qualifying rank-three plane cuts a conic
without a line component, since two lines cannot support a
diffuse set and the quadric contains no plane. Representative
subsets in distinct planes thus overlap in at most two points.
For either family with q spans and summed representative
mass V, Cauchy gives V²≤V+2q²/n. Since q≤100³ V/a, (2) gives
V≤2. For lines the argument also bounds the sum of their
**full surviving pool masses** by 2, using those masses instead.

Let Y_R be X_R outside all its own qualifying lower spans.
If its mass is ≥a then it spans H and is diffuse there.
Otherwise, in the event of a failure of span or diffuseness
at that mass, pass to a proper subspace containing ≥1/100
of current mass and repeat inside the new span until diffuse.
At most three dimension drops give mass ≥a/100³, too much
for rank one by (2). Rank two or three contradicts exclusion.

For each H with such a large remainder choose an R maximizing
its mass m_H=μ(Y_R). Five independent draws from Y_R include
a marked pair, so two draws are marked with probability ≥1/10.
At least 1/20 of Y_R by mass consists of anchors with ≥m_H/20
among their marked neighbors in Y_R. Apply (3) at each anchor
and integrate against μ of total mass ≤1. This gives

    Σ_H m_H ≪ (η/a)².                                           (4)

## 4. Costs

Bound n times expected independent hit mass, using (1) and
the 2h completion bound in either order.

* A remainder of mass <a costs O(nh a E Σ_R w_R)
  = O(b^(−3δ) log b). Larger remainders cost by (4)
  O(b^δ t (η/a)²) = O(n² b^(−8+39δ)) = O(b^(−121δ)).
* If one endpoint uses a qualifying rank-three D and the other
  is outside D, sum the outside mass over H containing D at
  cost ≤1 by disjointness off D. This costs O(b^δ t/a).
  If both are inside D, their opposite generator is contained
  in D and unique there for R since opposite lines are skew.
  This costs O(n h² E Σ_R w_R / a)=O(b^(−2+12δ) log(b)/a).
* Otherwise both covered endpoints use lines of R. These must
  be distinct and skew, determining H. For each ordered line
  pair charge 2h times the full mass of the first line times
  O(t) by (1). The first masses sum to ≤2 and there are O(1/a)
  second choices. The cost is O(b^δ t/a).

Since 1/a≤b^(2−66δ), all costs save powers. This completes
the reduction without any new change to the large term.
At n comparable to N, the list pruning, separation of scales
in (2), and the costs above lose slack. No conclusion about
that endpoint or a nonzero signal follows.

## Checks

Run `sh replay.sh` with C++17 and UBSan. [check.cpp](check.cpp)
uses exact integer coordinates to test shared sections, deletion
of both generators and the overlap sums, and checks the affine
exponent bounds at both ends of the n interval. See [check.txt](check.txt).
These finite examples do not verify the probabilistic rank input.
