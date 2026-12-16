# The optimized punctured-cube budget through the crossing

In the one-percent chart region of [#8286](https://github.com/isogeny-labs/crypto/pull/8286),
the least passing budget M(ε) is **analytic, strictly increasing and
strictly concave** on the whole interval from 0 to the budget-two
crossing E. The same 20 unordered cells support the unique minimizing
law at every scale, with arbitrary competing supports allowed. Uniformly,

    .349 < M'(ε) < .358,       −1.6 < M''(ε) < −1.2.

These claims include the reduced limit at zero. The replay continues
a little farther, to ε between .005509264 and .005509265. It uses
the crossing enclosure from #8286,

    .005506546922140701922655 < E < .005506546922140701922656.

For a simple approximation let L be the straight line joining
(0,M(0)) and (E,2), where M(0) is the budget from
[#8280](https://github.com/isogeny-labs/crypto/pull/8280).
Comparison of second derivatives with the same endpoint values gives

    .6 ε(E−ε) ≤ M(ε)−L(ε) ≤ .8 ε(E−ε).

The following are rounded samples. See check.txt for both coordinate
enclosures. The theorem is local in the chart masses.

| ε | M(ε) |
|---:|---:|
| 0 | 1.9980560 |
| .00091692 | 1.9983827 |
| .00183436 | 1.9987084 |
| .00275232 | 1.9990331 |
| .00367078 | 1.9993567 |
| .00458977 | 1.9996793 |
| E | 2 |

## Problem and parametrization

Use symmetric nonnegative probability tables on bit vectors 0 to 6.
A cell costs its square divided by its two marginals and its directed
real-difference label sum. Zero cells cost zero. Row sums and label
sums of costs z must be ≤ M, as must

    Σ z_ii / b_i,      b_i = 1−Σ_j z_ij²/(2M²).

Before normalization the blocks are X, εY, εYᵀ, εZ on the square
0–3 and triangle 4–6. X sums to one and Y,Z together sum to one.
The row sums of X and [Yᵀ Z] must each differ relatively by at most
.01 from their counterparts at the #8280 root.

Let y sum Y. In the heavy normalization the parameter is
τ=ε/(1+ε y), and U=(1−τ y)X. Write q for the unscaled blocks
U,Y,Yᵀ,Z. The masses m are row sums of [U τY] and [Yᵀ Z]. Each layer
sums to one. Write D_w for the sum of U plus τ times Z by horizontal
label, or Y by upward label. For unordered cells i≤j this gives

    z_ij=(1+τ)q_ij²/(m_i m_j D_w),    ε=τ/(1−τ y).

At zero take the reduced convention requiring a zero entry on any
zero denominator.

## Equations for the curve

Use the 32 equations of #8286 with τ now given and M unknown.
For reproducibility the cells in order are

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

The variables are their entries, eight free prices p (row 5 is
unpriced), M, two layer multipliers and the upward premium λ.
Six row tests, both positive axial labels and the circle are tight.
Add the two layer normalizations. For the remaining equations use
the fixed g of #8286 and the following quantities, with P summing
applicable row and axial prices, each counted once.

    u_i=(1+τ)q_ii/(m_i b_i),   C=g Σ_distinct endpoints u_i²/(2M²),
    A=(P+2Cz)z,   H=2A/q,   J=A/D_w,   L_w=Σ_label J.

Let π_i be its layer multiplier plus

    [2g u_i(1+τ)q_ii/m_i + Σ_incident A]/m_i

with loops counted twice in the incidence sum. For each unordered
cell match the following expression to its coefficient in Σ π_i m_i+λ y

    H−a L_w+1_{i=j} g(1+τ)(2u_i/m_i−a M),

where a=τ on Z and 1 otherwise. Finally impose

    λ=τ² S,     S=Σ q [H/(2(1+τ))−h].

Here h is π_i on Y, L_w on Z and zero on U, with additional terms
g(Mr−2u_i/m_i) on loops, r=1 on U and 1+2τ on Z. This formulation
has no singularity at zero. Denote the resulting residual by R(x,τ).

## Connected interval proof

Divide [0,.0055] into 3,000 equal closed intervals. At each center c
the verifier proposes an approximate root x₀, inverse B and velocity v.
Use the affine predictor p(t)=x₀+(t−c)v with infinity radius δ=10⁻⁸.
Over the enclosing box of the entire tube it verifies

    q = ‖I−B R_x‖∞ < 1/2,
    ‖B R(x₀,c)‖∞ + max|t−c| ‖B(R_x v+R_t)‖∞ < δ/4.

The second line bounds the defect along the predictor by integration.
For each t the map x ↦ x−B R(x,t) contracts the corresponding box
into itself. Its unique root lies within δ/2 of the predictor.
Adjacent predictors differ by less than δ/2 at their common endpoint.
Thus one root belongs to both boxes and local uniqueness joins the
analytic branches. The first box contains the exact #8280 root with
λ=0. The array bins uses that proof's coordinate floors coarsened to
10⁻¹³, with the last layer multiplier zero by homogeneity.

The first derivative correction w=x'−v satisfies

    w=(I−B R_x)w−B(R_x v+R_t).

For x'' the same formula holds with the forcing replaced by the
negative preconditioned directional second derivative of R along
(x',1). Start each solve with the forcing norm divided by 1−q and
apply five enclosing iterations. The chain rule gives

    M_ε = M_τ / ε_τ,     M_εε = (M_ττ − M_ε ε_ττ)/ε_τ².

The replay verifies .99 < ε_τ < 1.01, all chart bounds, strict
unused tests and positive entries and free prices. The final interval
lies above ε=.0055066 with M>2. Thus the branch covers the crossing.

### Independent derivative check

The routine ordered scans all ordered positions and forms the scalar
priced residual with circle multiplier g(1+τ)D₀, subtracting both
layer multipliers times the normalization residuals and λ y. Call
this expression F and hold the multipliers and prices fixed at the
point of differentiation. The matching equations give F_q=0 and
F_τ=S at fixed q,M. Put D=−F_M, checked above 1. Along the solution
F equals −λ y because the priced constraints stay tight. Hence

    M_τ=(F_τ+λ y')/D,    M_ττ=(F_line''+λ y'')/D,

where F_line'' uses the straight direction (q',1,M_τ) with zero
acceleration. This second calculation bypasses the implicit budget
derivative solves in the final formulas, sharing the enclosures
for the table derivatives. Both calculations establish the stated
bounds and their intervals overlap on every piece.

## Uniform optimality and uniqueness

Apply the two completed squares, directional fourth-order bounds and
polarized matrix proof of #8286 at every enclosed root, replacing
budget 2 by its enclosed M. Here are the uniformity details.

* A competitor at the same ε has ratio t=ε/(1+ε y), with y now its
  own cross total. The proof uses ε<.00552 and M<2.01. In the coverage
  calculation of #8284, Cauchy gives y_i≤.52√y since heavy masses
  are below .27 and light masses below .48. Thus a heavy chart row
  in [lo,hi] yields mass in [lo(1−.00552),hi+.00552(.52−hi)].
  Light masses stay fixed under the normalization change. The routine
  cover verifies relative radius ρ=.0184 about the moving root.
* Write s for the maximum relative mass displacement. The direction
  polytope is the unit box with the two weighted layer sums zero.
  The vertex enumeration keeps every possibly admissible solution
  with all but one coordinate fixed per layer. The response slopes
  are rational candidates chosen afresh on each piece. For each root
  the matching identities are exact, including T=P+2Cz at the center.
  Only the candidate slopes use an approximate solve.
* The function curvature repeats the positive-pivot tests of #8286
  with the same .002 reserve. The scalar remainder leaves more than
  .0006 s² at fixed τ and root cross total y*. The omitted singleton
  and label tests are strict for premiums through .000040. They are
  evaluated over the full mass region with vertex bounds on prices.
* For τ>0 put d=t−τ and use premium λ−κd with κ=.65. Since
  d=τ t(y*−y), one has |d|≤τ ε<.000031. The checks
  S>κ y*/(1−τ y*) and .00552² S+κ·.00552 τ<.000040
  guarantee a positive admissible premium. The fixed-ε identity
  y=1/t−1/ε gives the exact quadratic contribution
  (κ+τ S)d²/(t τ) after linear cancellation by λ=τ² S.
  The affine scale comparison of #8286 bounds the mixed loss by
  5s|d| and the additional quadratic penalty by 1000 d². In its
  formula for the change in H the light loop second coefficient
  is now gM. The resulting lower bound on the priced residual is

      .0006 s² − 5s|d| + 20000 d².

  This is positive definite. At τ=0 both ratios vanish and the
  fixed-scale bound alone applies. No division by zero is used.

A passing law has nonpositive priced residual. Equality therefore
requires the root masses and scale. The strict omitted-cell bounds
force every omitted entry to vanish. On each retained cell the two
squares force the root cost and then the root entry as in #8286.
A smaller budget would leave strict slack at M in a positively
priced row. This proves optimality and uniqueness among all supports.
In particular the crossing identified in #8286 is on this curve.

## Native verification

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP. The four
workers check intervals independently before the join tests. The
binary64 interval type stores (−lower,upper) in two lanes. Packed
addition, multiplication and division use explicit SSE instructions
under upward rounding, with sign and endpoint selection before each
operation. Integer inputs are split when needed for exact conversion.
The verifier checks the rounding mode, disables no assertions, rejects
flush-to-zero modes and checks for invalid operations, overflow and
division by zero. Midpoints, predictors and preconditioners are
proposals verified by the interval inequalities. The final seven
sample rows use the certified half-radius about the endpoint predictors.
