# Sharp leading stability in the two-percent chart

Let M and Q* be the optimal budget and chart table from
[#8289](https://github.com/isogeny-labs/crypto/pull/8289).
Among tables passing at M+a take the largest absolute entry error
and, separately, the largest omitted mass (one copy per unordered
pair outside the support). Uniformly for 0 ≤ ε ≤ .01 these are

    C(ε) √a + o(√a),       L(ε) a + o(a).

Both coefficients increase strictly. The following numbers are
lower endpoints of **open intervals of width .00000001**. The last
column gives the fraction on 24 in the optimal leakage pattern.

| ε | C | L | fraction |
|---|---:|---:|---:|
| 0 | .74459784 | 2.65198891 | .57019021 |
| .01 | .76531954 | 2.69705074 | .55861324 |

Thus the second row gives the sharp uniform leading constants.
Only loop 66 realizes the first maximum to leading order, with
either sign. Only the two cells 24 and 35 carry leading mass
for the second maximum, with the fraction on 24 strictly decreasing.
The two maxima cannot occur together. At fraction s of the leading
omitted maximum the sharp remaining entry coefficient is C√(1−s)
for 0 ≤ s ≤ 1, in the limiting region below.

## Coordinates and constraints

Use the setting and uniform bounds of
[#8290](https://github.com/isogeny-labs/crypto/pull/8290).
Sites are the three-bit vectors numbered 0 through 6. Labels are
directed differences over the reals. The symmetric nonnegative
chart table has blocks X,Y,Yᵀ,Z split after 3. Let T be the two
linear totals of X and of Y together with Z, both required to
equal one. Chart row sums of X and [Yᵀ Z] are within two percent
relatively of the [#8280](https://github.com/isogeny-labs/crypto/pull/8280)
boundary masses. Put y=sum Y and N=1+ε(1+y). The probability
blocks are X, εY, εYᵀ, εZ divided by N. In chart coordinates set

    m = row sums of [X εY] and [Yᵀ Z],
    D_w = label sum of X plus εZ horizontally, of Y upward,
    z_ij = N Q_ij² / (m_i m_j D_w).

Use reversal for downward labels. Zero cells cost zero, and
a zero denominator requires a zero cell, including at ε=0.
All row and directed label sums of z must be ≤ B, as must

    circle = Σ_i z_ii / b_i,    b_i = 1 − Σ_j z_ij²/(2B²).

Write x for retained unordered coordinates and o for omitted ones,
in the following respective orders.

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66
    03 05 06 16 24 25 34 35

At Q* the six rows other than 5, the first two positive coordinate
labels and the circle bind. Reverse labels duplicate their tests.
The remaining tests and the chart bounds have strict slack.

## A smooth part and the new labels

Let G(x,o,B) be the nine binding left sides minus B in the order
above, with omitted z set to zero **only in the cost sums**.
Keep o in N, m and all label masses. All retained denominators are
positive. Evaluate derivatives at (x*,0,M), holding ε fixed.
Weight G by the eight positive row and axis prices (p₅=0 omitted)
and the positive circle price c from the optimizer. Write F for
this weighted sum, and W for the sum of all nine prices.

For clarity, in the heavy coordinates of
[#8287](https://github.com/isogeny-labs/crypto/pull/8287),
τ=ε/(1+εy), U=(1−τy)X and c=g(1+τ)(tr U+τ tr Z).
Freeze prices when taking variations. The root equations give
stationarity of F minus the two heavy-coordinate mass constraints
with their multipliers and minus λy in the retained heavy variables.
Its partial derivative in τ is S with λ=τ²S. This follows also
by differentiating each cost using

    dz/z = d log(1+τ) + 2 d log q − d log m_i − d log m_j − d log D_w

in heavy coordinates q=(U,Y,Z), with τ replacing ε in m and D.
The circle multiplier can be frozen since its residual vanishes.
On a normalized chart variation dτ=−τ²dy and the two heavy
mass constraints stay fixed. Hence dF=λdy+S dτ=0 there.

Consequently F_x=α T_x, where α consists of the derivatives at
00 and 44 (unit columns of T). Define

    H = F_xx,    ℓ = F_o − α T_o,    D = −F_B,
    A = stack of the first eight rows of G_x and the two rows of T_x,
    K = [ H   Aᵀ ]
        [ A    0 ].

The replay proves D>1 and K nonsingular, so A has rank ten.
The circle gradient is dependent by stationarity.

Each omitted label is new. Group unordered cells using the orientation
i<j. Direct bit subtraction gives singleton groups except {24,35}.
All these label masses are the corresponding sums of o, since 03
is in X and the other omissions are in Y. None is a priced axis.
Define at the optimum

    d_ij = (p_i+p_j) N/(m_i m_j),
    Φ(r) = ℓ r + Σ_groups R (Σ_{e in R} d_e r_e²)/(Σ_{e in R} r_e).

A zero group contributes zero. Each quotient is continuous on
the nonnegative orthant, bounded by a constant times its group
mass. The formula counts both row contributions once. In the
circle these new costs enter only through squares.

## Exact limiting region

For h=√a>0 rescale to v=(x−x*)/h, r=o/h². The feasible sets
converge in Hausdorff distance, uniformly in ε, to

    A v=0,    r≥0,    vᵀ H v / 2 + Φ(r) ≤ D.                 (1)

First, #8290 bounds v and r uniformly. Along any converging
subsequence (allowing ε to vary), the linear tests give G_x v≤0
and T_x v=0 in the limit. Positive prices and stationarity force
equality throughout. For the second-order bound subtract α times
the exact normalization residuals from the weighted true residual.
Its linear retained term cancels identically. Divide by h².
Taylor expansion of the smooth part gives vᵀHv/2+ℓr−D+O(h).
For each omitted cost the scaled quotient is exact apart from
the smooth factor N/(m_i m_j), which changes by O(h). The circle
correction after division is O(h²). This proves necessity, with
uniform remainders even for arbitrarily small group totals.

Conversely take any strict point of (1) and use x=x*+hv+h²w,
o=h²r. Impose T_x w=−T_o r. The h² coefficients of the nine
true residuals are affine in w with linear part G_x. Their
weighted sum is vᵀHv/2+Φ(r)−D independently of w. Prescribe
the first eight coefficients to equal this negative number
divided by W. Full row rank of A solves these ten equations.
The circle coefficient must then have the same value. For small
h all tests pass, by strict slack elsewhere, positivity on the
retained cells and the exact normalizations. This construction
also preserves the zero-denominator convention.

On ker A the quadratic form is positive definite. Otherwise
arbitrary multiples of a nonzero nonpositive direction with r=0
would be strict points, contradicting #8290 by the construction.
The same argument gives Φ>0 on the unit simplex. Compactness and
continuous full rank give uniform positive minima on the tangent
unit spheres and the simplices. Hence (1) is uniformly bounded.
Dilation (v,r) ↦ (θv,θ²r) for θ<1 approximates all boundary
points with uniform slack for fixed θ. The right inverse
Aᵀ(AAᵀ)⁻¹ is uniformly bounded, so the construction works uniformly
on these dilates. For the outer inclusion along varying ε, project
a strict dilate of any subsequential limit onto the nearby kernels
using the same right inverse, keeping its dilated r fixed. Continuity
preserves strictness, and θ can approach one. This proves the stated
uniform convergence.

## Optimizing (1)

Let P be the retained block of K⁻¹. For an orthonormal kernel
basis V, solving the bordered equations gives
P=V(VᵀHV)⁻¹Vᵀ. By Cauchy–Schwarz the squared coefficient for
entry i is 2D P_ii. The replay separates 66 (above .54) from
every other retained entry (below .42). Omitted entry errors are
of smaller order. Thus C=√(2D P_ii) for i=66 and equality requires

    r=0,    v=±√(2D/P_ii) P e_i.

On the unit simplex Φ is a convex combination of the individual
group losses per unit mass. Each singleton costs more than .8.
For the pair put u=d_24, t=d_35 and minimize

    k(b)=u b²+t(1−b)²+ℓ_24 b+ℓ_35(1−b).

Its unique minimizer b=(2t+ℓ_35−ℓ_24)/(2(u+t)) lies between
.55 and .58 and 0<k(b)<.5. Therefore L=D/k(b) with equality
only at v=0, r_24=bL, r_35=(1−b)L and no other leakage.
Scaling the latter r by s leaves precisely (1−s)D available for
the quadratic form, proving the joint bound and attainment.
Uniform Hausdorff convergence now gives both matching asymptotics.

## Native verification

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP. The
script checks the deterministic transcript with signed overflow
trapping. The proof uses the optimizer and stability theorems cited
above. The numerical inequalities here are checked anew.

* The continuation uses the heavy equations of #8287 with the
  scale range of #8290. The 7,000 slabs cover 0≤τ≤.01. Each
  affine predictor has a radius 10⁻⁸ tube. For root equations R
  and approximate inverse B, the replay bounds the infinity norm
  of I−B R' below 1/2 and the preconditioned predictor defect
  below a quarter radius. Thus the root is within half a radius.
  Adjacent predictor endpoints differ by less than half a radius,
  identifying the same root starting at the #8280 bins. Implicit
  first and second derivatives use the same contraction. The
  ordered scan rechecks costs, stationarity and budget derivatives.
  The derivative of ε in τ exceeds .99. Separate interval solves
  join both endpoints to the tube, using τ(100+y)=1 at ε=.01.
* In chart coordinates the code differentiates log costs in the
  unordered cells. For the circle put E_i=1−b_i. Its Hessian
  contribution from a loop z divided by b is the sum of
  z''/b, the two cross products of dz and dE divided by b²,
  z E''/b² and 2z dE dEᵀ/b³. All derivatives here hold B fixed.
  The budget derivative includes the variation of b with B.
  A second differentiation path along the optimizer in τ moves
  the prices too.
* For K the verifier bounds ‖I−BK‖∞ below 1/2 with a fresh
  approximate inverse. It encloses each inverse column starting
  from the geometric series bound, then iterates the affine
  fixed point map seven times. For column w the diagonal
  derivative is −wᵀK'w. The checks give d(C²)/dτ>2, dL/dτ>3
  and db/dτ<0. Endpoint intervals are compared to rationals,
  squaring the bounds for C.
* As a separate finite check, at each endpoint the verifier
  proposes both signs for 66 and a leakage table at a=10⁻⁸.
  It corrects eight tests twice, normalizes the resulting point
  entries by their exact layer totals and evaluates all ordered
  costs directly. All six pass and exceed 95% of the corresponding
  leading prediction. These examples do not bound the remainder.
* Interval endpoints use packed binary64 with negated lower
  endpoints and upward-rounded SSE operations. Each worker checks
  rounding and underflow modes and checks for invalid operations,
  overflow and division by zero. Midpoints, approximate inverses
  and floating square roots in proposals need no accuracy assumption.

The leading limit leaves open which sign of the 66 deviation wins
at positive excess and how far the limiting supports persist.
