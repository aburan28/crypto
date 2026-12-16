# Signed certificates on all eight positive-scale charts

Consider a symmetric probability table q on the binary triples
0 through 6 with all marginals m positive. For each directed
real bit difference w let s_w be the total on that label.
The cell costs z_ij=q_ij²/(m_i m_j s_{j−i}) vanish on absent
entries. A table passes at M if each row and directed label
sum of costs is at most M and

    Σ_i z_ii / (1−Σ_j z_ij²/(2M²)) ≤ M.

Write M* for the boundary minimum of
[#8449](https://github.com/isogeny-labs/crypto/pull/8449).

**Every such law passing at M* leaves strictly more than 5·10⁻⁷
mass outside each intact coordinate face.** This is five times the
threshold of #8464. The unrestricted interior comparison remains open.

## Reduction

Assume passage at M*. Permute bits to put a chosen intact face
at A={0,1,2,3}, write J={4,5,6}, and let U be the mass on J.
Assume U≤5·10⁻⁷. By [#8464](https://github.com/isogeny-labs/crypto/pull/8464)
we need only treat U>10⁻⁷. Normalize separately to obtain h=m/(1−U)
on A and l=m/U on J. Order the outer light sites by a common low-bit
swap so x₅≥x₆ where l_j=x_j²/Σ x_k² and Σ x_k=1.

Use the chart convention of [#8461](https://github.com/isogeny-labs/crypto/pull/8461).
Face site i in list order denotes actual vertex i XOR σ.
The normalized weights are h=n/S, S=Σ n_i, with

    n = (p,pt²,1−p,(1−p)t²w²)

or with the last two components interchanged. The case number
is four times the exchange flag plus σ. The four shifts and two
orders cover ties as well. Only the common low-bit swap acts as
a symmetry on the entire table.

At M=1.998055962>M* the table still passes. Put H=1.998056,
c=H/M, δ=1.9·10⁻⁸ and a=U/(1−U). All costs scaled by c pass at H.
In particular

    δ < c−1 < 2·10⁻⁸,     10⁻⁷ ≤ a ≤ α = .000000500001.

## First cover

At H use the starting window of
[#8458](https://github.com/isogeny-labs/crypto/pull/8458).

    15/32 ≤ p ≤ 17/32,  15/16 ≤ t ≤ 1,   7/8 ≤ w ≤ 1,
    23/64 ≤ x₄ ≤ 29/64, x₅ ≤ 27/64,     x₅ ≥ x₆ ≥ 11/64.

The triangle before upper caps has vertices (46,41,41),
(46,60,22), (84,22,22) divided by 128. The verifier window.cpp
uses the centered penalty of [#8459](https://github.com/isogeny-labs/crypto/pull/8459)
with the larger α above. For nonnegative equation prices λ put
P=Σ_A λ_i and Q=Σ_J λ_i x_i. Its penalty is the maximum of zero
and the following expression over the 24 corners and i in A.

    S [1.00000002 α ((1+α) Sλ_i/n_i − P + Q) − δ(P+Q)].

Indeed, the unscaled face deficits d_i=h_i−F_i satisfy
Σ d_i≤a² and d_i+a h_i≥0 by the horizontal label cancellation
in #8461. The light deficits satisfy l_j−F_j≤a l_j.
With row weights Sλ_i/h_i and Sλ_j x_j/l_j, concentrate the
face allowance a+a² at the largest λ_i/h_i. This largest value
dominates P by taking its h-weighted mean. Scaling multiplies
the residual by c and subtracts (c−1)S(P+Q). Rounding the bounds
outward gives the display. The dependence on x is affine and
S²/n_i is separately convex in p,t²,w². Taking corners suffices.

Adding the common penalty to the negative weighted residual
and verifying strict negativity outside the next window leaves

    31/64 ≤ p ≤ 33/64,  31/32 ≤ t ≤ 1,   15/16 ≤ w ≤ 1,
    3/8 ≤ x₄ ≤ 7/16,    x₅ ≤ 13/32,     x₅ ≥ x₆ ≥ 3/16.

All eight cases passed with 23,261 strict box exclusions.
This count omits upper-cap exits and boxes inside the new window.

## Signed cover

Start check.cpp at the last window with triangle (6,5,5),
(6,7,3), (10,3,3) divided by 16 before upper caps. The two
outputs F,G of #8464 use normalized cell roots √(r_i r_j z_ij)
for r=(h,l). Multiply each horizontal root by the sum of the
face roots on its label for F and the sum of the light roots
for G. For upward cells take the product with the sum on the
same upward label and credit the light endpoint in F and the
face endpoint in G. The actual label root is the sum of the
two horizontal root totals weighted by 1−U and U, respectively.
Each actual upward entry is U(1−U) times its product. Thus

    (1−U)F+UG = r,
    r−cF = a(cG−r) − (1+a)(c−1)r ≤ a cG − (a+δ)r.

For the same row weights as before, bound weighted r below by L
and weighted cG above by B. Use the slots of the scaled costs
z'=cz and write d_i=√z'ᵢᵢ. Before taking interval bounds, the
terms in weighted cG are

* S λ_i l_j (d_i d_j + z'ᵢⱼ) for i in A, j in J,
* S λ_i x_i l_j (d_i d_j + [i≠j] z'ᵢⱼ) for i,j in J,
* for every link (i,j,u,v), the product

      S √(l_u l_v) (λ_i √(n_j/n_i) + λ_j √(n_i/n_j))
        · (√(z'ᵢⱼ z'ᵤᵥ) + √(z'ᵢᵤ z'ⱼᵥ)).

Here u<v are light sites and i→j has the same directed step
as u→v after the face indices are converted. Equivalently i→u
and j→v have equal upward label. This counts the cross terms
of both products exactly once, as verified for every shift by
the incidence calculation in #8461.

Take component extrema x⁻,x⁺ over triangle vertices and n⁻,n⁺
from the positive factors of n. Exchange both lists at indices
2 and 3 exactly when their order differs from the #8464 order.
Use S⁺=Σ n⁺ and upper numerators and lower denominators in each
root ratio. Bound l_i above by (x⁺_i)² divided by that same
square plus the sum of the other lower squares. This gives B
because all terms are nonnegative. Use

    L = (Σ n⁻) (P + Σ_J λ_i x⁻_i).

For each corner let f be the corrected negative weighted residual
computed from cF−r. Its expectation is at least the actual weighted
cF−r by the interpolation below. A feasible law therefore requires
nonnegative expectation of

    f + a B − (a+δ)L.

Verify strict negativity at both scale endpoints for every corner.
This suffices by affinity in a. Common equation prices apply across
the entire box. Cost prices may vary between corners and endpoints.
Unlike the earlier case 7 run, the signed test is applied to every
orientation and shift here.

## Shared certification rules

Both programs use the corner interpolation from
[#8325](https://github.com/isogeny-labs/crypto/pull/8325).
Sample endpoints independently with means p,t²,w² and a triangle
vertex with mean x. The chord for 1/w in w² in the divided row
and tangents for first powers and √(p(1−p)) increase the expected
output. A nonpositive correction on the left only weakens the
row test. For an adjusted objective k+b·X and necessary cost
inequalities DX≤g, require nonnegative u with

    −k > u·g + 2 Σ_j max(0,b_j−(uᵀD)_j).

The 65 nonconstant slots lie in [0,2], including four unused
positions. The constraints include the row and label bounds,
geometric mean inequalities and nonnegative loop squares.
For the circle cuts put b_i=1−Σ_j z'ᵢⱼ²/(2H²). The circle
budget gives (Σ x_i d_i)²≤H Σ b_i x_i² for every direction x.
Replacing squares inside b_i by lower tangents increases the
right side. The LP solver only proposes directions and prices.

Discard a triangle beyond a cap only if all vertices strictly
exceed that common cap. At every split both children must pass.
For signed jobs 0–6 there is no local exit. Jobs 7–10 partition
case 7 as in #8464. Starting at depth 26, use the first 16
decisions to form path P, and take the top two bits of
2654435761 P modulo 2³² as worker number 0–3. The geometric
splits are independent of the solver. Fix any path for a point.
Its assigned worker must certify either an ancestor or the
assigned subtree, including when other workers stop earlier.

## Local transfer

In case 7 the local exit uses the unchanged #8464 proxies and
the same strict comparison between .98001 and 1.01999 times
these proxies. Heavy comparisons after clearing S are separately
affine, so test all corners. Light comparisons use both bounds
on squared shares. Undoing the shift and swapping the low bits
gives the reference order 3,1,2,0,4,6,5.

Let C≤U be the one-way cross mass, D=1−U−C and ε=U/D.
Then 0<ε<1/1900000. For a face row with cross mass e its new
mass k after removing cross entries satisfies D(k−h)=Ch−e.
Thus |k−h|≤ε and the light proportions are unchanged. The
transfer and the 10⁻¹² comparison error fit inside 6·10⁻⁷.
Both the exact GMP reference audit and the Lean kernel verify
that widening each proxy interval by that amount stays within
two percent of the stationary masses of #8280. Dividing the
face block by D and the remaining blocks by U reproduces the
law at scale ε. The positive-scale strict gain of
[#8289](https://github.com/isogeny-labs/crypto/pull/8289)
contradicts passage at M* in any local region.

## Arithmetic and verification

Use binary64 nearest arithmetic without contraction. In window.cpp
the starting denominator 128 and depth range 21–63 leave room
for 42 exact bisections. The 10⁹ grid, five-unit outward padding
and signed 128-bit checks of #8459 apply. The larger penalty
still has n_i>.2, S≤2 and λ_i≤1. With fewer than 100 operations
on paths of total magnitude below .001, plus the final addition,
the extra error stays below 10⁻¹³.

In check.cpp the initial dyadic denominator is at most 64 and
the range 26–70 allows 44 bisections. For the first seven cases
the grid is 10⁹, for case 7 it is 10¹⁰. Even on the finer grid
the #8464 bound for the original terms is below 4.47 units.
Both orders have n_i>.39 and S⁺≤2.063. With x_i≥3/16 and
prices at most one, each additional coefficient is a sum of
nonnegative terms of total magnitude below 100 before scaling.
Even allowing 500 rounding errors along a path gives less than
10⁻¹¹ absolute error before multiplication by a. The resulting
error including final additions and rounding scale endpoints
is below 10⁻¹², or .01 grid units. Nearest rounding costs
another .5, still within five. The integer verifier checks the
original inequalities with rounded nonnegative prices. The
search cutoff on the center objective is only a retry heuristic.

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP and
GNU xargs. The two no-argument kernel checks each use 2,048
label and interpolation examples. The signed kernel also checks
each complementary row by grouping table entries directly on
all eight charts. Independently, audit.cpp constructs 2,048
actual positive-marginal laws with exact rational arithmetic,
including sparse supports and both boundary values of U.
It tests the complementary expansion, layer balance and signed
residual on all 14,336 rows. These samples check identities
without requiring that the sampled laws pass the budget.

Run `lean WideScale.lean` with Lean 4.35.0. The 29 named theorems
include the composition of row interpolation and both endpoint
tests in `signed_box`, the circle and loop cuts for arbitrary
finite lists and directions, and the enlarged transfer bounds.
The repository audit checked 33 declarations with zero failures
and no trusted native proofs. The analytic inputs, continuous
box checks, arithmetic error estimates and local stability
theorem remain external to this Lean module.

The signed runs recorded 105,330 terminal visits, including 67,224
in case 7 and 4,229 local exits. These counts include repeated
upper branches and cap exits. All eleven signed jobs passed.
We ran the components separately and matched their combined output
to check.txt. Visit counts may vary with the search.
