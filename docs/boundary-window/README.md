# The punctured-cube boundary minimum exceeds 1.997

For the finite additive problem of
[#8308](https://github.com/isogeny-labs/crypto/pull/8308) we obtain

    1.997 < M∂ < 1.9980559619682794498962229.

The new lower bound improves 1.990001 and applies to all supports.
The upper bound is from [#8280](https://github.com/isogeny-labs/crypto/pull/8280).
The remaining gap is less than .001056. These are boundary results
for the cube punctured at 111. They leave open the exact minimum,
uniqueness up to symmetry and the unrestricted interior problem.

There is a second exclusion, independent of the light distribution.
For a reduced law at budget at most **1.998056**, the four heavy
masses must satisfy

    max h_i / min h_i > 257/256.

In particular exact balance cannot minimize, even with unequal
light masses or missing labels.

## Starting window and residual region

We use the boundary reduction, ordering and proved window of #8308.
It suffices to exclude reduced square-face laws. Write x for the
three square roots of the light masses divided by their sum. Swap
the low bits throughout the law if needed so x₅≥x₆. At the larger
budget #8308 already confines every candidate to

    1/4 ≤ p ≤ 3/4,  5/8 ≤ t ≤ 1,  1/2 ≤ w ≤ 1,
    .209 ≤ x₄ ≤ .611,  x₅ ≤ .631,  x₆ ≥ 5/64.

We enlarge the light domain to x₄≥13/64, x₅≥x₆≥5/64 with sum one.
The vertices, in units of 1/128, are (26,51,51), (26,92,10)
and (108,10,10). This enlargement makes every split dyadic.

For the first exclusion take all four XOR shifts of the heavy
square and both choices of order on its second pair. The
unnormalized heavy masses are

    n = (p, pt², 1−p, (1−p)t²w²)

with the last two optionally exchanged. Write S=Σ n_i and h=n/S.
The eight cases cover the displayed box, times the light triangle.
Each is excluded at 1.997 by the certificate below. Monotonicity
covers smaller budgets. The strict bound on the boundary infimum
uses attainment in the boundary reduction. Equivalently, the
relaxed tests retain compact mass domains and bounded cost slots
and yield a strict separation on a finite cover.

## Excluding balance in a single chart

For the second exclusion keep the original heavy indices after
the light ordering. Use no shift and no exchange, and define

    p=h₀/(h₀+h₂),  t=√(h₁/h₀),  w=√(h₃h₀/(h₂h₁)).

The same formula for n applies. The mass equations of #8308 are
algebraic identities for positive ratios. The restrictions t≤1
and w≤1 were used to choose a chart and are unnecessary here.
For δ=1/256 we exclude the entire box

    |p−1/2| ≤ δ,  |t−1| ≤ δ,  |w−1| ≤ δ

times the same triangle at 1.998056. Indeed, if the largest heavy
mass divided by the smallest is at most R=257/256, then p lies
between 1/(1+R) and R/(1+R), while t and w lie in [1/R,R].
These intervals fit the box. More generally any survivor in the
starting window must violate at least one displayed box condition
in this original ordering.

## Certificate

Use equations (2) and (3) and the static inequalities of #8308.
The 66 coordinates are a constant slot, the 28 symmetric products
U_ij=d_i d_j of the loop square roots, 21 off-diagonal costs and
16 mixed geometric means. All nonconstant slots lie in [0,2].
Every genuine law satisfies all seven mass equations, row and
label bounds and the circle inequality. Missing cells cost zero.

The change is how we search for inequalities on U. The example
in [initial.md](initial.md) shows why coordinate projections can
miss a negative direction. Given a trial matrix, start E at the
identity and perform seven sweeps over pairs of indices, applying
a plane rotation on the left of E and a simultaneous row and
column rotation of the trial matrix. When the resulting diagonal
entry is below −10⁻⁸, use the corresponding row v of E to add

    −Σ_ij v_i v_j U_ij ≤ 0.

This follows directly from −(v·d)²≤0. The test uses the actual
binary vector, with each component checked to have absolute value
below two. Accuracy of the diagonalization, orthogonality and
the sign of any computed eigenvalue are immaterial to validity.

We also keep the circle tangents and geometric mean tangents
from #8308. For a direction a and targets q, the former are

    aᵀUa + Σ_ij a_i² q_ij z_ij/M
        ≤ M Σ_i a_i² + Σ_ij a_i² q_ij²/(2M).

Here z is the cost table including the loop costs U_ii. This
follows by weighted Cauchy from the circle and z²≥2qz−q².
The latter use 2√(AB)≤uA+B/u with positive u. None of these
constraints depend on the mass parameters. We therefore pass
groups of cuts down the subdivision tree and remove them upon
return. A failed numerical solve can still leave useful earlier
multipliers. No numerical solver status accepts a region.

### From corners to the entire box

Fix the candidate costs. Independently draw endpoints matching
the means of p,t²,w² and a triangle vertex matching the mean x.
The heavy masses before normalization, S, and Sx_j are separately
affine in these parameters. Divide the last small-site equation
(row 3−flip) by w. The mixed coefficient then contains 1/w,
convex in w², so replacing it by the chord increases its mean.
The additional subtraction 2Ue_w(1−p)t²/w on the left, where
U is the upper endpoint of w and e_w is one quarter of its
squared width, only weakens the equation.

For each remaining first power of a ratio y in a mixed term
use (c+y²/c)/2 with c its positive midpoint. For √(p(1−p))
use (p v+(1−p)/v)/2 with the positive v chosen by makeRows.
All these upper bounds on the right are separately affine
in the sampled variables, including their products on distinct
variables. This argument still holds above one. The expected
corrected left-minus-right residual is therefore at most zero
for each equation of a genuine law.

Select seven common nonnegative multipliers for the whole
region. At each of its 24 corners form the negative weighted
residual c₀+c·X. Let AX≤b be the current list of cost inequalities.
For any nonnegative price vector u,

    c₀+c·X ≤ c₀+u·b+2 Σ_j max(0,c_j−(uᵀA)_j).

Strict negativity at every corner contradicts the expected
residual bound. The prices may vary by corner. The routine
verify checks precisely this strict inequality, independently
of the floating-point simplex search, including when reusing
prices from a different iteration.

### Arithmetic and replay

As in #8308, use nearest binary64 without fast math or
contraction. Check the rounded prices as independent choices,
in units of 10⁻⁹. Round c and b upward and A downward with
five units of padding after rounding to nearest, including
the constant coefficient. Each corner uses fewer than 800
rows, prices at most 100 and coefficients below 100, well
within signed 128-bit range for sums of scaled products.
The dyadic triangle starts with denominator 128 and the
global cover allows at most 44 splits per path. The second
cover starts at depth 22 with denominator 256. All endpoints
and midpoint subdivisions are exact.

The coefficient error estimate of #8308 applies unchanged.
The directions are binary choices, even when obtained from
trigonometric functions. A new matrix coefficient uses at most
two products of components of magnitude below two. The ratios
are between 1/2 and 257/256, and p is between 1/4 and 3/4.
The coarse bounds of 200 terms of magnitude below 100 and
200 operations along each product path still hold, including
decimal conversion and the sum of seven weighted equations.
For example, the circle constant has seven budget terms and
49 squared targets. A mixed light coefficient expands at most
three two-term factors. Thus the error in scaled units is below
10⁹·200·100·201·2⁻⁵³ < .45. Skipped zero entries in A are
structural or products with zero factors, up to negligible
underflow covered by the objective padding.

Run `sh replay.sh` on x86-64 Linux with GNU C++17 and GMP.
The script builds with signed overflow trapping, runs the
independent exact audit and 2,048 original-label and interpolation
checks, and requires every branch of each continuous cover
to pass. It compares the output with check.txt. A depth failure
or a missing task is fatal. Counts may vary with the search.

With the eight global cases run separately we certified 119,551
terminal regions. The single original-order balance test certified
148 more. The combined driver uses task numbers 0 through 7 for
the global cover and 8 for the balance test.
