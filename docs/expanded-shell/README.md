# A one-percent stability region for the punctured cube

Write M and m* for the exact boundary budget and chart masses of
[#8280](https://github.com/isogeny-labs/crypto/pull/8280). In particular

    1.9980559619682794498962228 < M < 1.9980559619682794498962229.

For **every support** with

    s = max_i |m_i/m*_i − 1| ≤ .01,      0 ≤ ε ≤ .01,

every passing budget strictly exceeds

    M + .0004 s² + .18 ε

whenever s or ε is positive. At (0,0) the unique minimizer is the
root by #8280. The result also holds after simultaneous relabelling
by the low-bit swap. This increases the root-relative radius of
[#8282](https://github.com/isogeny-labs/crypto/pull/8282) from .00031
to .01, preserving its linear gain. It leaves the global minimum open.

## Definitions and input

Use vertices 0 to 6 as bit vectors with directed real differences.
Take a symmetric nonnegative table q with blocks X,Y,Yᵀ,Z on the
square 0–3 and triangle 4–6. X sums to one and Y,Z together sum to
one. The chart masses m are the row sums of X and of [Yᵀ Z].
For ε>0 the probability table is

    [ X   εY  ] / N,     N=1+ε(1+Σ y_i),     y_i=Σ_j Y_ij.
    [ εYᵀ εZ  ]

Thus ε is light mass divided by heavy-heavy mass. Write A_i=1+εy_i/m_i
on the square and 1 elsewhere. For each directed horizontal difference
let D sum X plus ε times Z, and for upward differences sum Y. The
symmetric costs, including the reduced problem at ε=0, are

    z_ij=N q_ij²/(m_i m_j A_i A_j D).

Zero entries have zero cost and zero denominators require zero entries.
At budget B every row and directed label cost sum must be ≤B, as must

    Σ z_ii/b_i(B),       b_i(B)=1−Σ_j z_ij²/(2B²).

Use the priced residual of #8282 at B=M+.18ε. It sums the nine priced
row and axial residuals and the last residual multiplied by g N D₀.
Its lower bound F follows by completing squares whenever b_i(B)>0.
The argument allows arbitrary upward premiums δ, since the same δ
occurs in the direct coefficients and in εN δ·y. We use the root
potential π_i* plus .11 on rows 0–2 and plus .17 on row 3. All other
transport choices are those of #8282. The verifier checks the singleton
03 and omitted upward label inequalities on the enlarged region.
No support assumptions are imposed on the competitor.

We prove F ≥ .0028 s² + .001 ε. First bound its boundary value F₀,
then apply the 15 simplex comparisons of #8282.

## Keep the cubic sign and the quadratic inside the square

Use the moving dual at m_i=m*_i(1+s x_i) from #8280. Directions lie
in the unit box with each layer's m*-weighted sum zero. Its vertices
are products of the layer vertices obtained by fixing all but one
coordinate per layer at ±1 and solving for the last. There are 72.
For s>0 take max |x_i|=1.

All response slopes are linear in x. The prices p and potentials π
are affine in s. The loop tangent is t_i*(1+s x_i)(1+s u_i), where
the star indicates the root value. For each of the 20 retained cells
ik let P be the sum of its incident prices and set

    U_i=(1+s x_i)²(1+s u_i)²,     C=Σ_distinct endpoints c_i U_i,
    c_i=g(t_i*)²/(2M²),
    T=T₀ (1+s x_i)(1+s x_k)(1+s h)²/(1+s j),    W=T−P.

Here h,j are relative slopes of the direct and denominator coefficients.
They are set by the matching equations of #8280. Subscripts on
functions of s denote power coefficients. The loss is

    −F₀ = M Σ p + g Σ (t_i*)² U_i − Σ m_i π_i + Σ W²/(4C).

Its constant and linear terms vanish exactly by root stationarity
and the two layer normalizations as in #8280. The replay rebuilds
the contraction and checks the active set. Interval containment of
zero is only a cross-check of the linear identity.

On each cell put R=W₀/(2C₀), the root cost, and define

    d=(W₁−2R C₁)/(2C₀),     E=W₂−2R C₂−2d C₁.
    W²/(4C)=(R+s d)W−(R+s d)² C+[W−2(R+s d)C]²/(4C).

The last numerator before squaring is s²(E+s L). The quadratic and
cubic coefficients Q and K of the whole loss use respectively

    R W₂−R² C₂+C₀ d²,
    R W₃−R² C₃+d(W₂−2R C₂)−d² C₁

from this cell. The code adds the other polynomial terms directly.

### Explicit remainder estimates

Write [f]_r for an upper bound on the absolute tail starting at
degree r after division by s^r. Set ρ=.01. With b=max |u_i|,

    [U_i]_3 ≤ 2(1+b)b+ρ b²,     [U_i]_4 ≤ b²,
    [U_i]_2 ≤ 1+4b+b²+ρ [U_i]_3.

Sum with weights c_i to get C bounds. Jensen's inequality gives
C ≥ Cmin=(1−ρ)² C₀ (1−ρ Σ c_i max|u_i|/C₀)² > 0.
For T, division gives

    T₃=T₀[(2h−j)x_i x_k+(h−j)²(x_i+x_k−j)],
    (T−Σ_{r=0}^3 T_r s^r)/s⁴=T₀(h−j)²(x_i−j)(x_k−j)/(1+s j).

Bound the last expression by replacing |x| by 1, linear forms by
their vertex maxima in absolute value and the denominator by
1−ρ max|j|. Add ρ times this bound to the analogous absolute bound
on T₃ to get [T]_3. With D=max |d|,

    |L| ≤ Lmax=[T]_3+2R[C]_3+2D[C]_2,
    (E+s L)² ≤ 1.1 E²+11 ρ² Lmax².

The verifier bounds the remaining fourth-order coefficient by

    g Σ (t_i*)² [U_i]_4
    + Σ_cells (R[T]_4 + D([T]_3+2R[C]_3) + D²[C]_2
               + 11 ρ² Lmax²/(4 Cmin)) < 36.

The negative term −R² times the fourth coefficient of C was dropped.

### Matrix test

Let K(w,x,x) and E(w,x) denote symmetric polarizations. For each
vertex w the five-dimensional form in x

    −Q(x) − .0065 ‖x‖₂² − ρ K(w,x,x)
    − 1.1 ρ² Σ_cells E(w,x)²/(4 Cmin)

has five strictly positive elimination pivots. It is concave in w
for each fixed x, so the bound holds at w=(s/ρ)x. This substitution
restores the exact cubic term and the retained square. Hence

    F₀ ≥ s²(.0065 ‖x‖₂² − 36 s²) ≥ .0028 s².

## Interior continuation

The moving ratio W/(2C) equals R+s d with absolute error at most

    ρ² (max |E(w,x)| + ρ Lmax)/(2 Cmin),

where the maximum uses all ordered vertex pairs by bilinearity.
This is the input rb to transport. Recover T from P and the
moving ratio using T = P + 2C·(W/(2C)).

To preserve cancellation, Aff stores a constant, five linear
coefficients in the free coordinates of (s/ρ)x, and an interval
error. For products retain the linear part and bound the product
of the two deviations by interval multiplication. For a quotient
a/b with formal constant u and linear part l the residual is

    (err_a−u err_b−l (b−b₀))/b.

All free coordinates have absolute value ≤1. The initial ratio error
uses the actual direction polytope even though subsequent interval
operations may use this larger box.

On each of four closed ε intervals of length .0025 the divided
differences from zero in #8282 are evaluated over Aff. All 15
polarized pairs have positive C and gain greater than .001 ε
for ε>0. The divisions use the algebraic difference identities,
so even the first interval requires no division by ε. Convexity
of the penalty gives the same bound for every y.

## Conversion to budget

Suppose a law passes at B+a, a=.0004 s². Smaller budgets imply this
by monotonicity. Put r=a/B ≤ 4·10⁻⁸. The row tests imply b_i(B+a)≥1/2,
hence b_i(B) ≥ (1−2r−r²)b_i(B+a)>0. The circle residual at B is
at most (B+a)/(1−2r−r²)−B ≤ 4a. The price sum is below 2 and
g N D₀ ≤ 1.02·1.01 since g<1. Thus the priced residual is at most
6.13a, strictly below the proved lower bound whenever s or ε is
positive. This proves the claim.

## Native replay

Run `sh replay.sh` with C++17 and GMP. The replay uses outward
256-fractional-bit intervals and signed-overflow checks. Floating
point only proposes rational response coefficients. Independent
of the Taylor bounds, direct evaluates the boundary expression at
all 72 outer vertices. At ε=.01, endpoint reconstructs the tangents
and direct coefficients by scanning labels and evaluates the 15
pair bounds at the root and all 72 vertices, giving 1,095 checks
without the divided differences. These checks supplement the interval
proof over the full region. initial.md records the starting approach.
