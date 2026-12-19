# Seven chart exclusions at positive scale

For any positive-marginal punctured-cube law passing at the
boundary minimum M*, suppose an intact coordinate face has
off-face mass 0<U≤10⁻⁷. Then **only case 7 survives** in the
eight charts of [#8326](https://github.com/isogeny-labs/crypto/pull/8326).

Here is a version with no chart indices. Permute bits to put
the face at A={0,1,2,3} and sort the two outer light vertices
so m₅≥m₆, where m denotes the original marginals. Then

    m₃ > m₂,     m₀ > m₁,     m₂ m₀ > m₁ m₃.                  (1)

These are strict even if ties were allowed in the chart choices.
If the light ordering is tied, they apply for either choice.
This leaves case 7 in the interval 3.2·10⁻⁸<U≤10⁻⁷ by
[#8459](https://github.com/isogeny-labs/crypto/pull/8459).
Exclusion of that case and the unrestricted interior comparison
are not claimed here.

## Positive-scale inputs

Take a symmetric probability table q on bit triples 0 through 6
with positive marginals m. Let s_w sum q on real differences
w=j−i. The costs z_ij=q_ij²/(m_i m_j s_w) vanish on absent
entries. At budget M require row and directed label sums at
most M and

    Σ_i z_ii/(1−Σ_j z_ij²/(2M²)) ≤ M.

Use M* < M=1.998055962 < H=1.998056. Put h_i=m_i/(1−U) on
A and l_j=m_j/U on J={4,5,6}. Write x proportional to √l
with unit sum. The result of #8459 for actual interior laws
gives the starting window

    31/64≤p≤33/64,    31/32≤t≤1,    15/16≤w≤1,
    3/8≤x₄≤7/16,      x₅≤13/32,     x₅≥x₆≥3/16.

For the face pairs 01 and 23, choose as first the one with
larger smaller-to-larger mass ratio. Call its larger endpoint
the shift σ. Index a in the chart refers to a XOR σ on the
face, leaving the light vertices fixed. In chart order h=n/S,
where S=Σ n_i and

    n=(p,pt²,1−p,(1−p)t²w²)

with the last two entries exchanged if the flag is one.
The case number is four times the flag plus σ. The only
remaining case has σ=3 and flag one, so in **original** order
the four weights are proportional to

    (1−p, (1−p)t²w², pt², p).

This gives the weak versions of (1). A tie within the first
pair permits a different shift. A tie within the second permits
a different flag. Equality of the pair ratios permits choosing
the other pair first. Each would give an excluded case, proving
strictness. The bit swap used to order the light sites acts on
the whole law. The shift is just an indexing choice.

## Certificate with a positive-scale correction

A boundary exclusion alone would not justify this implication.
Use the actual costs and the boundary row outputs F defined
in #8459. In particular if e_i is the mass lost by thinning
horizontal labels in proportion to the face share and erasing
cross entries in face rows only, then

    F_i=(m_i−e_i)/(1−U)² on A,   F_j=(m_j−e_j)/(U(1−U)) on J.

Let a=U/(1−U), α=.000000100001. For d_i=h_i−F_i the aggregate
identity of [#8456](https://github.com/isogeny-labs/crypto/pull/8456)
gives Σ_A d_i≤a², and d_i≥−a h_i. Also l_j−F_j≤a l_j by
the light loss bound of [#8455](https://github.com/isogeny-labs/crypto/pull/8455).
For nonnegative prices λ put P=Σ_A λ_i and Q=Σ_J λ_j x_j.
Weighting the face deficits by Sλ_i/h_i and the light deficits
by Sλ_j x_j/l_j gives an upper bound

    a S [(1+a) max_i Sλ_i/n_i − P + Q].

Indeed d_i+a h_i are nonnegative with sum at most a+a².
The chart equations are precisely the seven residuals with
these row normalizations, using the divided equation for the
smaller member of the second pair.

Multiply costs by c=H/M to pass the cost tests at H. The
weighted residual becomes c times its previous value minus
(c−1)S(P+Q) by homogeneity of the outputs. Thus an upper
bound on the new weighted residual is the maximum over i of

    S [1.00000002 α ((1+α) Sλ_i/n_i − P + Q)
       − 1.9·10⁻⁸ (P+Q)].                                    (2)

This uses max_i Sλ_i/n_i≥P, a≤α and 1.9·10⁻⁸<c−1<2·10⁻⁸.
As in #8459, S²/n_i is separately convex in p,t²,w² by
convexity of the quadratic divided by a positive variable.
The coefficient of Q is positive. Therefore (2) is bounded
by taking the maximum over eight face corners and three
light vertices. Clipping the maximum below at zero is safe.

## Cover and independent checks

The initial triangle has vertices (6,5,5), (6,7,3), (10,3,3)
divided by 16. A subtriangle is discarded if every vertex
strictly exceeds a common inherited cap on x₄ or x₅.
For cases 0 through 6 the local exit always returns false.
Both children of every split must pass.

The cover adapts #8326 with the common penalty (2) added to
the negative weighted residual at all 24 corners. Use the
same seven prices across the region. The corrected interpolation
from [#8325](https://github.com/isogeny-labs/crypto/pull/8325)
takes expectations at means p,t²,w² and x. It upper bounds
right sides by the chord for 1/w and tangents for square roots.
The extra left correction is nonpositive. A feasible point
would therefore have nonnegative expected objective after
adding the penalty.

For each accepted corner the verifier instead proves strict
negativity. With objective c₀+c·X, including the penalty,
and necessary cost inequalities DX≤b, it checks

    −c₀ > u·b + 2 Σ_j max(0,c_j−(uᵀD)_j)

for nonnegative cost prices u. These may vary by corner.
All 65 nonconstant slots lie in [0,2]. The inequalities
are the row and label bounds, loop squares, circle tangents
and geometric mean bounds of #8325. The numerical solver
only proposes prices and directions.

For the seven cases use binary64 nearest arithmetic without
contraction, and signed 128-bit verification with outward
padding of five units on the 10⁹ grid. The #8326 formula
bounds cost less than .45 grid units here. For (2), n_i>.39,
S≤2 and λ_i≤1. Fewer than 100 operations per path on terms
of total magnitude below .001 give error below 10⁻¹⁵.
Adding to the objective constant costs less than 10⁻¹³ more.
The depth guard allows 44 halvings from denominator 16,
so endpoints and midpoints remain exact.

Run `sh replay.sh` with GNU C++17 and GMP on x86-64 Linux.
Only cases 0 through 6 are requested. The chart kernel also
checks 2,048 direct label and interpolation identities.
The separate rational audit constructs unscaled losses with
the entire face allowance U at one site and maximal light
losses. It compares the resulting scaled residuals to the
corner formula at 4,096 choices, including all four sites
for each chart and sample. These tests supplement the
continuous argument, and the audit checks the case 7 index
conversion without asserting case 7 feasibility.

## Lean verification of the loss bounds

[LayerLoss.lean](LayerLoss.lean) proves the loss estimates over
a linearly ordered commutative ring. For horizontal label j let
T_j be the square root of its total mass. Write p_j,r_j for
the actual face and light contributions and let A_j,B_j be
the sums of the normalized cell roots on each layer. Thus

    T_j=(1−U)A_j+U B_j,  p_j=(1−U)A_j T_j,  r_j=U B_j T_j.

This follows by substituting the cost definition, including
zeros for an absent label. The two sums of p and r are 1−U
and U minus the same cross total. The theorem `aggregate`
subtracts to get 1−Σ A_j² = a²(1−Σ B_j²). For b_ij the
normalized face root in row i on label j, `row_budget`
regroups F_i=Σ b_ij A_j and proves 1−Σ F_i≤a².

The theorem `row_mix` derives the signed equation of
[initial.md](initial.md) from horizontal and cross credits.
Then `heavy_loss` gives the lower bound on d_i from G_i≥0.
For a light row i the directed nonzero differences are
unique within the light triangle, so

    G_i = l_i Σ_j l_j (√z_ii √z_jj + [i≠j] z_ij).

The theorem `light_loss` uses both row budgets to bound
each bracket by H≤2 and gives l_i−F_i≤a l_i.

Run `lean LayerLoss.lean` here with Lean 4.35.0. This module
and [#8460](https://github.com/isogeny-labs/crypto/pull/8460)
prove algebraic implications. The geometric incidence inputs,
machine error estimates and numerical cover are external.

The finite checks in `CubeIncidence` enumerate the six directed
light steps and verify all five links at each shift against both
horizontal and upward differences. The slot formulas use positions
1–34 and 39–65 exactly once. Positions 35–38 can be set to zero.

The recorded run accepted 32,671 terminal regions across cases
0–6, including cap exits. No local exits were used. The combined
native output matched check.txt. The Lean module has 18 named
theorems and passed the repository axiom audit.
