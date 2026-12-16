# A sharp budget-two endpoint and a unique extremizer

In the one-percent region of [#8284](https://github.com/isogeny-labs/crypto/pull/8284),
among scales 0 < ε ≤ .01, the feasible set is exactly **(0,E]** with

    .005506546922140701922655 < E < .005506546922140701922656.

The reduced law at zero passes as well. There is exactly one labelled
law at E in this region, even allowing arbitrary supports. It has 20
positive unordered cells. The same theorem holds after relabelling
the region and the law by the low-bit swap. This is a local result in
the chart masses, and does not address scales beyond .01.

The proof uses #8284 for exclusion from .0055145 through .01.
Below that cutoff the main new step is to let the price on total
upward mass decrease with the light-to-heavy mass ratio. This makes
the dual bound strictly curved in that ratio. A separate construction
proves feasibility for every smaller scale.

## Definitions

Use symmetric nonnegative probability tables on the three-bit vectors
0 through 6. Labels are directed real differences of the bit vectors.
Each cost z is the square of a cell divided by its two probability
marginals and the probability of its label. Zero cells have zero cost.
Row and label sums of costs must be ≤2, and so must

    Σ z_ii/b_i,      b_i=1−Σ_j z_ij²/8.

Write the blocks before overall normalization as X, εY, εYᵀ, εZ
on the square 0–3 and triangle 4–6. X sums to one and Y,Z together
sum to one. Chart masses are row sums of X and [Yᵀ Z] respectively.
Each must be within 1% relatively of the corresponding boundary root
mass of [#8280](https://github.com/isogeny-labs/crypto/pull/8280).

For the dual we switch to t=ε/(1+ε y), y=Σ Y_ij. Write U=(1−t y)X.
The probability table and the two normalized mass vectors are now

    [ U   tY  ] /(1+t),      m = row sums of [U tY] and [Yᵀ Z].
    [ tYᵀ tZ  ]

Use q for the blocks U,Y,Yᵀ,Z. For i≤j let D_w sum U plus t times Z
on horizontal label w and Y on upward labels. Then

    z_ij=(1+t) q_ij²/(m_i m_j D_w).

At zero use the reduced convention of #8280, requiring zero cells
on a zero denominator.

## Isolating the endpoint

Use the exact fixed-scale system and notation of #8284, with the
following specifications to reproduce the new equations. The cells are

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

Take the seven row prices and two positive axial prices p, with row
5 unpriced. Use the same fixed g as #8284. At the unknown scale τ
set the budget to 2 and write

    u_i=(1+τ)q_ii/(m_i b_i),       C=g Σ_distinct endpoints u_i²/8,
    A_e=(P+2C z_e)z_e,             H=2A_e/q_e,       J=A_e/D_w.

P sums the incident row and axial prices. Let L_w sum J by label.
Set π_i equal to the layer multiplier plus

    [2g u_i(1+τ)q_ii/m_i + Σ_incident A_e]/m_i,

counting loops twice. Match H on each cell so that

    H − a L_w + 1_{i=j} g(1+τ)(2u_i/m_i−2a)

is the coefficient of that cell in Σ π_i m_i + λ₀ y, where a=τ on Z
and 1 otherwise. In particular a cross cell targets π_j+τπ_i+λ₀.

The final equation is the scale condition

    λ₀ = τ² Σ_e q_e [H_e/(2(1+τ)) − h_e].

Here h is the derivative of the matched H at fixed prices, potentials,
masses, tangents, J and premium. It is π_i on Y, L_w on Z and zero
on U, with the following additional terms on loops

    g [2r − 2u_i/m_i],     r=1 on U and 1+2τ on Z.

The 20 matching equations, two mass normalizations, eight priced
tight tests, tight circle and scale condition give 32 equations
for 20 cells, eight prices, two layer multipliers, τ and λ₀.
The enclosure gives a passing law with y=y*, and we define

    E=τ/(1−τ y*).

The verifier checks a contraction on a box of radius 10⁻³⁰. The
center correction is below a quarter radius and the preconditioned
iteration has derivative infinity norm below 1/2. It reconstructs
the boundary law separately with τ=0, the budget free and λ₀=0.
Only the endpoint system fixes the budget to 2.

## An explicit feasible path

Convert both roots to X,Y,Z by dividing their U blocks by the
respective block sums. At ε=rE, 0≤r≤1, interpolate the three
blocks linearly with weights 1−r and r. The chart masses stay
in bounds by convexity. For interval differentiation put N equal
to the total of [X εY; εYᵀ εZ]. Use row sums of [X εY] and [Yᵀ Z],
and horizontal label sums from X plus ε times Z. In the cost formula
use N in place of 1+t and the interpolated unscaled entries. This
identity removes all division by ε.

The verifier scans ordered positions on eight closed r intervals.
Every endpoint-active row and axial test and the circle has
derivative above .0016 in r. The remaining tests are strictly below
2 throughout. Thus the whole path passes, with strict slack for r<1.

## A fixed-scale bound at τ

Suppose a competitor passes with E≤ε≤.0055145. Its t lies in
[E/(1+E),.0055145]. The coverage argument of #8284, recomputed
around the new center, gives

    m_i=m_i* (1+s x_i),      s≤ρ=.0184,      max |x_i|=1 if s>0.

Indeed the heavy row cross totals satisfy y_i≤.51√y by row
Cauchy and the chart bounds. If its chart mass lies in [lo,hi],
a heavy mass lies between lo(1−.0055145) and
hi+.0055145(.52−hi). Light masses stay unchanged.

Use the priced residual at 2 with circle multiplier g(1+t)D₀.
As in #8284, the tangent and two completed squares give a lower bound

    F = Σ m_i π_i + λ y − 2 Σ p − g Σ u_i² − Σ (T−P)²/(4C),
    T = H² m_i m_j/[4(1+t)J].

The matching formula uses t and λ at the evaluation point. The
unpriced singleton 03 is paid strictly by its endpoint prices if
positive. The weighted Cauchy tests for omitted upward labels are
strict even allowing premium .000030. These checks use upper
mass bounds, vertex maxima for convex reciprocal prices and
the positivity tests in curvature. The squares allow zero labels.

First evaluate at τ and y*, with λ₀. At the root F=0. The linear
mass term vanishes by the same envelope identity as in #8284.
Holding the root table fixed makes the added λ₀ y* constant,
so the two layer normalizations still cancel the first variation.
We establish

    F(τ,y*) ≥ .0016 s².

Here and below F is an algebraic function of masses, scale and
total y. The intermediate evaluations need no table realizing them.

### Directional control of fourth-order terms

Use the expansion and polarization of
[#8283](https://github.com/isogeny-labs/crypto/pull/8283) at fixed τ.
The moving prices, potentials and J are affine in s. Tangents are
multiplied by (1+s x_i)(1+s v_i). The fixed premium adds no slope
to H. For clarity write W=T−P and use subscripts for power coefficients.
For each cell let

    R=W₀/(2C₀),   l=(W₁−2R C₁)/(2C₀),   B₂=W₂−2R C₂−2l C₁.

In the identity

    W²/(4C)=(R+s l)W−(R+s l)² C+[W−2(R+s l)C]²/(4C)

the final numerator before squaring is s²(B₂+s L). Bound L as
in #8283, with [f]_r denoting a uniform absolute tail bound after
division by s^r. Thus |L|≤[T]_3+2R[C]_3+2 max|l|[C]_2.
Use (B₂+s L)²≤1.5 B₂²+3ρ² max|L|².

Unlike a scalar bound on the other fourth-order terms, a quadratic
bound in x preserves enough curvature. Here are the charges used by
the verifier. Let h,j be relative slopes of H,J in the mass direction
(unrelated to the scale derivative above), b_i=max|v_i| for this
paragraph only, D=max|l|, q=max|j| and β=max|2h−j|. Take maxima
over the 72 vertices. Charge g Σ (u_i*)² b_i² x_i² for the tangent
squares. For a cell with endpoints i,k charge

    T₀ [(R+ρD)(1+q)²/(1−ρq)+D(2+q)] (h−j)²
    + [C]_2 l² + D T₀ β (x_i²+x_k²)/2
    + 2 R D Σ_distinct endpoints c_i [
          ((1+b_i)b_i+ρ b_i²)x_i² + (1+b_i)v_i²/b_i ],

where c_i=g(u_i*)²/8. The first and third charges follow from the
exact T₃ and fourth tail in #8283 and 2|x_i x_k|≤x_i²+x_k².
The last follows from 2|x_i v_i|≤b_i x_i²+v_i²/b_i. The negative
fourth term from −R² C can be discarded.

Subtract ρ² times this total quadratic charge in each of the 72
matrix tests of #8283. They all retain five positive pivots after
also reserving .002 ‖x‖₂² and including the polarized cubic and
1.5 B₂² terms. Concavity in the polarized vertex variable extends
the tests to (s/ρ)x. The remaining scalar charge
Σ 3ρ² max|L|²/(4 Cmin) times ρ² is below .0004. This proves
the fixed-scale bound.

## Joint strictness and uniqueness

Put d=t−τ, κ=.65 and λ=λ₀−κd. The verifier checks |d|≤.000024
and 0<λ<.000030. Since ε≥E, we may use y≥1/t−1/E.
Hold the moving dual at the selected masses fixed except for
rematching H. Write H(t)=H+d h+d² c, now using the scale derivative
above at these masses, subtracting κ on Y. The coefficient c is
2g on Z loops and zero elsewhere. With a=1/(1+τ) and
V=m_i m_j a/(4J), the exact change of T is

    d B + d² G,    B=V H(2h−a H),
    G=V [2H c+(h−aH+d c)²]/(1+d a).

Put R'=(T−P)/(2C) at τ and the selected masses. The penalty
increases by d R' B + d² [R' G+(B+d G)²/(4C)]. The verifier
bounds the sum of the bracketed terms above by 220.

Write S=Σ R' B. At the root R'=z and z V H=q_e/2, so the scale
equation gives S* = −λ₀/τ²−κ y*. The affine error check gives
|S−S*|≤3.2 s. In detail, use the #8283 linear approximation
R'=R+s l with error bounded by s²(max|B₂|+ρ max|L|)/(2 Cmin).
The maximum of the polarized B₂ uses all ordered vertex pairs.
The Aff calculation encloses variations at radius ρ. For a smaller
s each linear term scales by s/ρ and each error by at most that
factor, by the product and quotient remainder identities of #8283
with the same denominator bounds. The resulting variation radius
divided by ρ is below 3.2.

The exact premium change at the lower bound on y is

    (λ₀−κd)(1/t−1/E)−λ₀ y*
       = d S* + d² (κ+λ₀/τ)/(t τ).

The linear terms therefore cancel at the root. The resulting bound

    F ≥ .0016 s² − 3.2 s |d| + 20000 d²

is positive definite. It is strict also for ε>E at s=d=0 by the
positive premium. Thus a passing law requires ε=E, t=τ and the
root masses. Equality forces all omitted cells to vanish. On each
retained cell the cost square forces z=R>0 and the perspective
square forces H q_e=2J D_w. Substitution gives q_e=2T z/H,
uniquely recovering the root.

## Verification

Run `sh replay.sh` with C++17 and GMP. Floating point proposes
rational dual slopes only. All tests use outward-rounded intervals
with 256 fractional bits. The ordered check independently differentiates
the scalar constrained residual in the 20 cell variables and t,
including the term −λ₀(y−1/t+1/E). The 21 derivative enclosures
cross-check the equations. Existence uses the contraction, and the
exact cancellations above follow algebraically. The earlier outer
exclusion is invoked from #8284 and is not rerun here.
