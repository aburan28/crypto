# A finite harmonic test for critical rank-gap fluctuations

At a uniform k-subset of Z/N for N prime, take all unordered triples
with repetition, grouped by sum t. Let D,R,C count distinct-letter
triples, doubles and constants. Write Δ for row count minus rational
rank of the multiplicity matrix at that sum. X counts unordered
pairs of different sums with equal (D,R,C) and unequal Δ.

Use the critical window of [EW #8210](https://github.com/isogeny-labs/crypto/pull/8210),
[PW #8211](https://github.com/isogeny-labs/crypto/pull/8211) and
[SW #8212](https://github.com/isogeny-labs/crypto/pull/8212).
We also use [DD #8209](https://github.com/isogeny-labs/crypto/pull/8209).
Write m for the lower median of first dependence at a fixed sum,

    b=N^(1/4),    k=floor(m+xb),    m ~ c√N,    c=2.346830130… ,
    μ=binom(m,3)/N,     Q=Σ_{j≥0}(exp(−c²)c^(2j)/j!)²,
    p=Q/(2√(πμ)),       A=binom(N,2)p,       F=X/A.

Bounds are uniform for x in fixed compact intervals. All slice norms
use uniform probability. Write V_j for the squared norm of the
degree-j Johnson component of F. In particular Var F=Σ_{j≥1} V_j.

## Theorem

For large N, k<N/2 and for 1≤J≤k,

    V_1=V_2=0,       Σ_{j>J} V_j ≤ C/(J+1) + C log b / b.        (1)

For j≤k, let P_j(T) be the conditional mean of F given inclusion
of a prescribed j-set T. Let H_j project functions of j-sets onto
the kernel of summation over extensions of every (j−1)-set. Then

    V_j = binom(k,j) binom(N−j,j)/binom(N−k,j) ‖H_j P_j‖².     (2)

Thus nonconcentration at a fixed x forces a **fixed** j≥3 and
a subsequence with ‖H_j P_j‖ ≥ c_j k^(−j/2). Conversely any such
witness suffices. For an additive variance tolerance ε one needs
only degrees through O(1/ε) for sufficiently large N. Concentration
uniformly on compact windows is equivalent to

    ‖H_j P_j‖ = o(k^(−j/2)) for every fixed j≥3 and rational x.

Indeed SW gives tight continuous subsequential paths with locally
uniformly converging means. Determinism on the rational points
forces determinism of each such limit, and PW gives uniform
integrability of squared values by the tie count moment bounds.
This test concerns fluctuations about the mean, leaving uniqueness
of the mean curve separate.

In degree three H_3 P_3 is simply P_3−E F, a function of one
affine shape parameter. Section 4 rules out variance supported on
small collections of shapes in higher fixed degrees and gives an
additional necessary condition for an individual triple shape to
survive. We do not establish vanishing of the general degree-three
term.

## 1. A bounded-energy approximation

For a pair e={t,w} set H_e=Δ_t+Δ_w and I_e the profile tie indicator.
Let h=ceil(√(b log b)), and on the k and k−1 slices use the same
function and normalization

    G = average_e I_e min(1,H_e/h)/p.

We prove for S uniform of size k and v uniform in S,

    E(F−G)² = O(log b / b),
    E(G(S)−G(S without v))² = O(1/b²).                         (3)

The second estimate exploits cancellation of **signed** changes of
lattice probabilities. Smoothing the discrete degree tie itself is
unnecessary.

Here are the inputs for two disjoint uniformly random pairs.
They follow from SW §1, and we recall how exceptional events enter.

* Each pair has a group of Ω(m) independent fair choices contributing
  one D row at its first sum or nothing, with a private column.
  The groups affect no defects, repeats or other tested sums.
  They work simultaneously at sizes k−1,k by putting v last
  and excluding choices interacting with that position as in PW §1.
  Failure is superpolynomially small. After conditioning on everything
  except these choices, the two signed D differences have independent
  binomial shifts, with maximum mass O(1/b) and successive mass
  differences O(1/b²).
* For the event B_e={0<H_e≤h}, averaging over the sample and the
  two disjoint pairs e,f gives

      Pr(B_e B_f) ≤ C[(h/b)² + log b/b].                        (4)

  The same bound holds with both ties imposed and the right side
  multiplied by b^(−2). Indeed designate a positive target per
  pair. A small circuit costs O(1/m) and failure of witness isolation
  costs O(log b/b) by SW (2). On the remaining event each designated
  defect has Ω(m) downward pivotal choices in a separate group,
  except with superpolynomial error. The boundary inequality in
  SW §1 gives O(h/b) per group, conditioning on the other bits.
  This proof of SW (3) works with the degree constraints omitted
  as well. With ties, isolation exceptions retain both degree atom
  factors by the doubled-threshold argument of SW §2. For equality
  of positive defects within each pair the same proof with partner
  levels fixed gives the tied estimate with h replaced by 1.
  All uses of juxtaposition of events here mean intersection.

For the first estimate of (3), insert the normalized count of ties
with H_e>0. Its difference from F counts equal positive defects,
and the other error is bounded by the normalized count with B_e.
Square each separately and use the tied estimates above. Pairs
sharing a target cost O(1/(Np²))=O(b^(−2)) by counting alone.

For the second estimate let d_e count incident rows at v at both
targets combined. Write M_e for the event that deletion changes
a repeat count (double or constant) there. Let B'_e={0<H_e≤2h}
on the larger slice. Off d_e>h the change of the ramp is bounded
by d_e 1_{B'_e}/h, since deletion decreases H_e by at most d_e.
Maximum degrees are ≤log² m per target except with superpolynomial
error by DD §1. The quantities d_e, M_e, B'_e are unchanged by the
degree choices. Conditional on the other randomness, the absolute
**mean** change of the pair summand including division by p is at most

    C [ d_e/b + 1_{M_e} + d_e 1_{B'_e}/h ].                    (5)

Indeed the shift of the signed D difference is at most d_e and
the atom changes by at most O(d_e/b²). If repeat marks change use
the full atom bound. Choices at the two sizes are shared.
Exceptional large d_e can be discarded since it is invariant under
the choices and the summands are polynomially bounded.

The conditional means multiply for disjoint pairs. To average their
product, conditional on S and the targets, the average of d_e²
over v is bounded by a constant except with superpolynomial error,
by the degree-square concentration in DD §1. Hence the product of
the first terms costs O(b^(−2)). For a mixed first and third term
use Cauchy–Schwarz over v, then Pr(B'_e)=O(h/b+log b/b) by the
one-pair version of (4). For two third terms use (4) with 2h
and the same bound over v. Their cost is

    O(h^(−2) [(h/b)²+log b/b]) = O(b^(−2)).

Any term with M_e costs O(1/m), since its probability is O(1/m)
by the bounded expected repeat count and uniform deletion.
The other bracket is bounded on the degree cutoff. The O(1/N)
fraction of overlaps again costs O(b^(−2)). These arguments
bound the squared change of the average, proving (3).

## 2. The Johnson decomposition and the tail

Let U send a function of i-sets to its sum over the i-subsets of an
(i+1)-set, and Dn be its counting-measure adjoint, summing over
extensions. On level i direct counting gives

    Dn U − U Dn = (N−2i) Id.

For a harmonic h_j (Dn h_j=0), induction gives
Dn U^s h_j=s(N−2j−s+1) U^(s−1) h_j. Its lift to level k is

    L_{j,k} h_j = U^(k−j) h_j/(k−j)!.

The commutator gives injectivity of U below the middle and orthogonal
splitting into the lifted lower level and ker Dn at each step.
The displayed identity preserves orthogonality of the summands
under lifting. It also gives

    ‖L_{j,k} h_j‖² = θ_{j,k} ‖h_j‖²,
    θ_{j,k} = binom(k,j) binom(N−k,j)/binom(N−j,j),

by iterating in counting measure and then dividing by slice sizes.
These are the two-row Johnson spaces of type (N−j,j). No
irreducibility assertion is needed for the estimates.

For the uniform exchange replacing a member by a uniform nonmember,
the transition operator is (U Dn−k Id)/(k(N−k)). Its Laplacian
on degree j has eigenvalue j(N+1−j)/(k(N−k)) ≥ j/k.
By (3) and the triangle inequality through the common (k−1)-set,
the expected squared exchange difference of G is O(1/k).
Half this expectation is the Laplacian form. Therefore

    Σ_j j ‖G_j‖² = O(1).

Projection contraction and the first part of (3) give (1)'s tail.
In particular along a subsequence with coordinatewise limiting
energies v_j we even have Σ j v_j bounded, by finite truncation.
This last assertion does not bound the entire weighted sum for
the unsmoothed F at finite N.

## 3. Planting and symmetry

In probability inner products the adjoint of L_{j,k} is binom(k,j)
times conditional averaging given the j-set. Pairing against arbitrary
harmonics gives

    F_j = L_{j,k} [binom(k,j) H_j P_j / θ_{j,k}],

which proves (2). One can also compute the norms without constructing
harmonic bases. Lowering each component using §2 gives the triangular
identity

    ‖P_j‖² = Σ_{l=0}^j V_l binom(j,l) binom(N−k,l)
                            / [binom(k,l) binom(N−j,l)].         (6)

Indeed a lift from l lowered by conditional averaging to j equals
the lift to j multiplied by binom(N−k,l)/binom(N−j,l). This
follows by iterating Dn divided at each step by the extension count.
The norm formula gives (6), with V_0=(E F)².

The affine maps y ↦ ay+d, a≠0, permute targets by t ↦ at+3d,
preserving F. All projections commute with this action. Transitivity
on ordered distinct pairs forces P_1 and P_2 constant, hence
V_1=V_2=0. At j=3 the centered planting table already sums to zero
over extensions of any pair. In particular

    V_3 = binom(k,3) binom(N−3,3)/binom(N−k,3)
          × average_{r≠0,1} (P_3({0,1,r})−E F)².               (7)

Every ordered triple normalizes uniquely by its first two entries.
Permuting entries identifies r with its orbit under r ↦ 1−r and
r ↦ 1/r. The arithmetic progression orbit has size three, the
roots of r²−r+1=0 when present form a size-two orbit, and all others
have size six for primes >3. This follows by testing fixed points
of the three involutions and two order-three maps. Thus the first
possible term is explicit. Vanishing requires root mean square
o(k^(−3/2)), much smaller than a generic bounded-change estimate.

## 4. Which shapes could carry variance?

For fixed j≥3 let a shape be an orbit of unordered j-sets under
affine transformations. For **any** sequence of collections of

    o(N^((j−3)/2)) shapes

their contribution to the sum of squares on the right of (2)
tends to zero. This excludes any bounded number of exceptional
shapes at j≥4. At j=3 a single shape is potentially relevant.
We give a necessary interaction test for that case below.

### Smooth approximation for fixed plantings

For this section only, F can be approximated in L² to arbitrarily
small fixed error by a bounded pair average W. In each summand
use the repeat equality indicator, a smooth compactly supported
kernel in (D_t−D_w)/b, and a smooth bounded function of H_e/b
equal to zero at zero and one above a small positive cutoff δ,
with values in [0,1]. Use a nonnegative smooth bump supported
in [−η,η] for the kernel, divided by p times its sum over the
lattice b^(−1) Z. Assume the bump positive at zero. For fixed η,δ
the functions and their first two derivatives are uniformly bounded
for large N.

To verify approximation, first keep the exact tie and smooth only
the activation. The argument for (3) bounds the squared error by
O(δ²+log b/b) for fixed δ. Replacing the exact degree atom by
the normalized bump costs O(η²)+o(1) in squared norm. Indeed
expand the square over disjoint pairs. Conditional on the private
degree choices' exterior the two signed mean errors multiply,
each O(η) by the binomial difference bound. Overlaps are negligible
at fixed η. Thus all limiting estimates for W below transfer via
arbitrarily small L² error whenever the operator tested is a
contraction, including restriction of the rescaled harmonic
planting table to any collection by (2).

For fixed j, conditional means of W on any j-set differ from E W
by O_{j,η,δ}(1/b). Couple an unconditional sample to the conditioned
one by forcing the planted labels through at most j replacements,
uniformly evicting nonplanted members as needed. Equivalently
swap each missing planted label with a uniformly selected surplus
letter. Permutation symmetry on the complement gives the desired
law. A single replacement changes O(k²) triples and O(k) repeats,
counting all targets. Averaging over pairs, Lipschitz continuity
costs O(k²/(Nb)+k/N)=O(1/b) deterministically.

The same sup bound holds after H_j. For clarity the projection on
level j is

    H_j = Σ_{s=0}^j a_s U^s Dn^s,    a_0=1,
    a_s=−a_{s−1}/[s(N−2j+s+1)].

Applying Dn and using the commutator shows cancellation, and the
operator is self-adjoint and fixes harmonics. Since a_s=O_j(N^(−s))
and the summation operators here have sup norm O_j(N^s), the
projection has bounded sup norm at fixed j and kills constants.
Each shape has at most N(N−1) members. By (2) its contribution for
W is at most O_{j,η,δ}(k^j N^(2−j)/b²)=O_{j,η,δ}(N^((3−j)/2)).
Sum and then pass to F as above.

### A necessary test for a single triple shape

Let B be a uniform (k−3)-set independent of a random affine image
T={u,v,w} of the prescribed triple, and t an independent uniform
target. Define the nonnegative excess

    J_t(B,T) = Δ_t(B∪T)−Δ_t(B)
               − Σ_{y in T} [Δ_t(B∪{y})−Δ_t(B)].

Nonnegativity follows by increasing marginal defect, DD §4.
If E J_t(B,T)=o(1), the contribution of this shape to (7) vanishes.
This test applies also to shapes varying with N.

Indeed evaluate W on B∪T, allowing the same normalization for smaller
sets. The chance of intersecting B is O(k/N)=o(1/b), so conditioning
on disjointness costs o(1/b). Compare with an independent uniform
triple in place of T, which after conditioning gives the original
mean. Expand each smooth factor product at B to first order in
the normalized D and H increments, freezing the repeat marks.
Mark changes cost O(k/N) in the pair average. Taylor remainders
cost O(1/b²) in expectation since added row counts at a uniform
target have bounded second moments. For each added letter use
the matching count for pairs in B from DD §1, plus boundedly
many rows through two or more new letters at a fixed target.
The same bounds hold if an added letter is already in B.

The sums of single-letter linear terms have equal expectations
for the two triple laws by their identical marginals. Extra D
rows involving two or more new letters cost O(k/N) before dividing
by b. The extra H increment at each target is exactly J_t. For the
uniform comparison triple one must also bound its excess. For a
uniform size-s set let a_s be the expected next defect increment
at a uniform target. Then a_s is bounded near m and nondecreasing.
Moreover a_{s+1}−a_s=o(1) there. To see this, represent a_s by the
mean contribution of deleting a uniform member at size s+1.
Couple adjacent sizes by conditioning the last added letter to be
isolated as in EW's isolation method, as detailed next.

Fix the target by translation. The statistic on a size-n set is
the average over members of the loss of defect on deleting that
member. It has bounded second moment by the incident degree bound.
In a nested uniform pair of sizes n,n+1 condition on the new
letter having no row. The smaller law is tilted by its number of
isolated extension choices, the larger by its number of isolated
members, each divided by its mean. Both tilts tend to one in L².
Indeed the extension fraction is the spatial zero-pair density
up to O(n/N) exclusions for sampled letters and repeats, and
concentrates by DD §4. The isolated member fraction concentrates
by EW §2. Both have positive limiting mean exp(−c²/2). Hence by
Cauchy–Schwarz conditioning changes either statistic's expectation
by o(1). On the conditioned pair the larger statistic is exactly
n/(n+1) times the smaller one. This proves the increment assertion.
For the uniform triple conditioned disjoint, expected J_t is
a_{k−2}+a_{k−1}−2a_{k−3}=o(1), and the intersection exception is
negligible by bounded second moments.

Thus the smooth planting discrepancy is o(1/b) under the stated
test. Its squared contribution in (7) is o(1) since k³/N=O(b²).
Pass to F by the contraction argument. Pairwise uniform marginals
of an affine triple do not control the gain from adding the third
letter after both others. The test leaves that joint interaction
open, as well as variance spread over many small shape deviations.
It does not deduce concentration from double transitivity.

## 5. Independent finite checks

Run `sh replay.sh` with C++17, GMP C++ headers and UBSan.
[check.cpp](check.cpp) uses the SW integer elimination routine and
computes raw X on all subsets at N=17. For k=6,7,8 it constructs
all planting tables by a superset transform, solves (6) exactly
in rational arithmetic and independently sums squared exchange
differences. The energy printed is Σ j(N+1−j)V_j for raw X.
It also pairs X directly with the lift of the centered triple
table to check (7). [check.txt](check.txt) has zero first and
second components but positive third components on all three
slices. This rules out an exact symmetry cancellation at degree
three in general. The checks give no asymptotic lower bound.
