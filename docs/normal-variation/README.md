# Positive normal variation at the punctured-cube boundary

Giving the light layer positive mass **increases the optimized
budget locally**, even with every table entry free to change.
Let M be the boundary minimum isolated in
[#8280](https://github.com/isogeny-labs/crypto/pull/8280), with

    1.9980559619682794498962228 < M < 1.9980559619682794498962229.

In the same .00030 relative marginal region, the optimum at
fixed light scale ε is unique for sufficiently small ε>0. It
is analytic from the right, with expansion

    B(ε) = M + α ε + β ε² + O(ε³),
    .35700056533159 < α < .35700056533160,
    −.724602343425 < β < −.724602343423.

We also give a finite-scale certificate requiring no estimate
of the Taylor remainder. For 0<ε≤.01 and the explicit table
neighborhood below, every passing budget is **above M+.30 ε**.

The analytic result gives no numerical continuation radius.
The finite-scale result has an additional entrywise restriction.
Neither excludes a better interior law elsewhere. The negative
quadratic coefficient does not predict a turning point without
further control at larger scales.

## Variables and the two neighborhoods

Use the three-bit vertices 0 through 6 and real differences
w_ij=v_j−v_i. A normalized symmetric nonnegative probability
table Q has masses m_i=Σ_j Q_ij and directed label sums S_w.
Use costs Q_ij²/(m_i m_j S_w), zero on zero cells. At budget B
each row and directed label sum of costs must be ≤B and

    Σ_i z_ii/b_i ≤ B,     b_i=1−Σ_j z_ij²/(2B²).

The heavy square H is 0 through 3 and light triangle J is
4 through 6. Write the full probability table as

    Q = [ X   εY  ] / N,        N=1+ε(1+Y₀),
        [ εYᵀ εZ  ]             Y₀=Σ Y_aj.

The unscaled table q has blocks X,Y,Yᵀ,Z. Require X to sum
to one and Y,Z together to sum to one. Write h for row sums
of X and l for row sums of [Yᵀ Z]. Thus ε is the ratio of
light marginal mass to heavy-heavy mass. The actual light
fraction is ε/N. The chart covers every nearby interior law
by dividing out those two totals. Here interior means positive
site masses, with zero table entries allowed.

Let q* be the reduced law of #8280, m*=(h*,l*) its chart
masses and m⁰ the masses of W normalized separately by the
two totals above. The analytic optimization is over all q
with |(h,l)_i/m⁰_i−1|≤.00030 for every i. The explicit
finite-scale bound uses

    |q_ij−q*_ij| ≤ .0001,       |(h,l)_i/m*_i−1| ≤ .00031.

These conditions concern the unscaled entries and chart masses.
The statements also apply after exchanging the two low bits.

## Exact change of costs

For a horizontal label let D_w and G_w sum X and Z on that
directed difference, respectively. Let F_w sum Y on an upward
label. Define boundary costs z⁰ on X,Y,Z by dividing squared
entries by h_i h_j D_w, h_i l_j F_w, l_i l_j D_w respectively.
A zero denominator requires a zero entry. Write y_a=Σ_j Y_aj,
r_a=y_a/h_a for a in H, and r_i=0 on J.

For a horizontal cell put k=G_w/D_w. On cross cells put k=0.
Near q* each horizontal label used by the triangle has D_w>0.
On the opposite diagonal 03 put k=0 since G_w vanishes identically.
Then exact cancellation in the normalized costs gives

    z(ε) = z⁰ N / [(1+εr_i)(1+εr_j)(1+εk)],
    ∂_ε z = z [(1+Y₀)/N − r_i/(1+εr_i) − r_j/(1+εr_j)
                             − k/(1+εk)].                         (1)

Use symmetry for reverse cells. This includes the limiting value
at ε=0. A new upward cost is bounded at zero scale by Y_aj/(h_a l_j)
since F_w≥Y_aj. The singleton 03 has cost X₀₃/(h₀ h₃).
Thus (1) extends continuously even when a whole new label appears.

## Explicit finite-scale bound

We use the moving prices of #8280 at the candidate chart masses.
At scale zero and budget M, let Ψ be the weighted sum of the
seven row and two positive axial label residuals, plus g tr X
times the circle residual. Here g=.227525095 divided by the
heavy trace of the normalized W. The centered dual there proves
Ψ≥0 in the stated marginal region. The proof is an inequality
on the costs, valid whenever the circle denominators are positive,
whether or not the constraints pass. The replay repeats its
interval checks and verifies that each moving price differs
from its center by at most three times the relative marginal
radius, with the row 5 price fixed at zero.

Hold q and these prices fixed while moving along
(ε,B)=(t,M+.30 t). Put E_i=Σ z_ij². The circle term z_ii/b_i
has partial derivatives

    ∂_t = (∂_t z_ii)/b_i + z_ii (∂_t E_i)/(2 B² b_i²),
    ∂_B = −z_ii E_i/(B³ b_i²),

where the first expression holds B fixed. Apply (1) and
∂_t E_i=2Σ z_ij ∂_t z_ij. Include the budget subtractions
in all residuals. The interval calculation in derivatives()
checks b_i>0 and

    ∂_t Ψ + .30 ∂_B Ψ > .014

on 64 closed subintervals covering [0,.01]. It uses independent
entry intervals, intersecting the resulting marginal radius
bound with the imposed .00031 cap. On omitted cells it uses
the preceding bounds without dividing by a possibly zero label.
Integrating gives Ψ>0 at every positive t in range, proving
the claim by nonnegativity of prices and monotonicity in B.

## Why the active branch gives the reoptimized minimum

The remaining argument proves the sharp asymptotic over the
whole marginal region. Write x for the 20 supported unordered
cells in check.txt order and v for the other eight, initially
zero. The active inequalities are rows 0,1,2,3,4,6, both
positive axial labels and tr X times the circle residual.
The remaining inequalities, apart from symmetry duplicates,
are strict. Use the two normalization equations as well.
Denote these eleven residuals by R. On v=0 they are analytic
near (q*,M,0) using (1). For derivatives off the normalization
planes keep the displayed formula for N.

Let L be the priced sum with the two normalization residuals
subtracted with multipliers λ_H,λ_J. Fix the circle multiplier
g. The equations R=0, L_x=0 have 31 unknowns consisting of
x, B and ten free multipliers. Their Jacobian at zero scale is
exactly the nonsingular matrix certified by #8280 and replayed
here. Thus there is an analytic equality branch with positive
active prices and positive supported entries. Inactive inequalities
stay strict. Write its budget as B(ε) for now.

### Curvature on the equality manifold

The last eleven equations R=0 have independent differentials
in (x,B) by nonsingularity. Write den=−L_B>0 at the root.
On the tangent space of R=0 we have dB=0 since L_x=0.
The restriction of the Hessian of L in (x,B) to this tangent
space is positive semidefinite. Indeed any tangent vector is
realized by an equality curve, and differentiating L=0 twice
gives the quadratic form as den times the second derivative
of its budget. At zero scale #8280 gives a minimum.

In fact the restriction is positive definite. The ten columns
in the stationarity equations belonging to the free multipliers
are independent by nonsingularity. They span the range of
R_xᵀ since the positive circle price gives a dependence among
all eleven rows of R_x. A null vector (d,0) of the restricted
form would have L_xx d orthogonal to ker R_x. A change of
the ten multipliers would then cancel it, yielding a nonzero
Jacobian kernel vector. This contradiction proves strictness.

### Allowing omitted labels

For v≠0 define smooth residuals by setting just the eight
omitted costs to zero while retaining the actual masses and
label sums. On the proposed support the omitted cells are 03
and entire upward labels absent at q*. Thus the retained
denominators are smooth and positive. Use these smooth residuals
also for R and L in the rest of this argument. All inequalities
are weakened on feasible tables.

At the center, the derivative of this smooth L with respect
to an omitted cell is minus its marginal price. This equals
−(π₀+π₃) on 03 and −π_j on upward cell aj, by the fixed-mass
coefficient calculation of #8280. An omitted cell contributes
no retained denominator at zero scale. The strict inactive
tests there show that restoring the omitted costs gains more
than these marginal prices in the priced sum. Specifically
(p₀+p₃)/(h₀ h₃)>π₀+π₃, and on each absent upward label

    (max_{j in J} π_j) Σ_{aj on label} h_a l_j/(p_a+p_j) < 1.

Weighted Cauchy gives the latter gain per unit of total label
mass. The change of circle cost is nonnegative. The strict
inequalities persist uniformly by (1) and continuity of the
branch prices. Consequently there are fixed positive vectors
d and d' with d'>d componentwise, d exceeding the center
marginal prices, such that for nearby feasible laws
L≤−d'·v. We also have L≤−c ‖R‖₁ for some c>0 by strict
positivity of the active prices and exact normalizations.

Freeze prices at the branch point for each scale and consider

    T = L + den(ε) [B−B(ε)] + K ‖R‖² + d·v,

where den(ε)=−L_B on the branch. At the branch T=0 and
its (x,B) gradient vanishes. For sufficiently large fixed K
its (x,B) Hessian is positive definite at the root, since
2K R'ᵀR' supplies curvature off the tangent kernel. This
follows also by compactness of the unit sphere. Positivity
persists nearby, as do positive partial derivatives in v.
Thus T>0 locally except at the branch for v≥0. On feasible
laws combine the two upper bounds on L, giving the first
enough weight to dominate d·v. The remaining negative multiple
of ‖R‖₁ absorbs K ‖R‖² after shrinking the neighborhood.
Hence T≤den(ε)[B−B(ε)]. This gives uniform strict minimality
against simultaneous table changes, including new labels.

### Passing from a local branch to the marginal region

If competitors at scales tending to zero passed at or below
the branch budgets, take convergent subsequences of their chart
tables, costs and budgets. The chart masses stay bounded away
from zero. Budgets stay positive in the limit since some heavy
entry stays positive and its cost cannot vanish. For internal
cells the equation before dividing by D_w has denominator
proportional to D_w+εG_w. Thus a vanishing limiting D_w forces
the corresponding entries to vanish by bounded costs. The
same argument applies to upward labels. At every positive
denominator the limiting cost is the boundary cost, and at
zero denominators it dominates the assigned zero cost.
Consequently the limit passes the reduced tests at budget at
most M, by monotonicity and the row bounds on circle denominators.
Uniqueness in #8280 forces the limit to be q* at M. This
places the competitors in the uniform strict neighborhood,
where only the branch can pass at or below its own budget.
The branch stays in the region since the root is interior.
This proves the asserted uniqueness for sufficiently small ε.

## Computing the two coefficients

All derivatives below are evaluated at the root. Hold the
prices fixed when differentiating the Lagrangian. The first
derivative along the equality branch gives

    α = L_ε / den,           den=−L_B.

One calculation uses (1) directly on all ordered cells. An
independent expression uses the root data of #8280. Let J_e
be the positive cost derivative times z_e/D_e as there, and
let π_i be the marginal potentials. Set y_i=0 for light sites,
m=(h,l), and w_e equal to the oriented label of e. Then

    L_ε = Σ_i (π_i−λ_layer(i)) [(1+Y₀)m_i/2−y_i]
          − Σ_{internal e} J_e G_{w_e} − g M G_0.

To see this, put the effective masses (m_i+ε y_i)/√N in the
boundary formula and replace D_w by D_w+εG_w. The independent
mass derivatives are −(π_i−λ_layer(i)). In the homogenized
circle the trace factor becomes D_0+εG_0. Its derivative
multiplying the original circle residual vanishes by activity,
so the result also applies with the original factor tr X.
In particular the normalization multipliers cannot be dropped
when differentiating effective masses. Both calculations give

    .44797 < L_ε < .44798,       1.25482 < den < 1.25483.

For the second coefficient let A be the Jacobian of the 31
stationary equations and r their partial derivative in ε.
Solve A u=−r for the branch velocity. The replay checks this
linear solve by an interval contraction about a point proposal.
Substitute the affine path x+ε u_x, B+ε u_B into the priced
residuals with frozen multipliers. Its quadratic coefficient
divided by den equals β. Indeed the correction from the actual
branch acceleration in x vanishes by stationarity, and the
budget correction contributes −den β. Normalizations are linear.
The verifier uses degree-two series carrying first derivatives
in the supported cells to obtain both r and this coefficient.

## Replay and dependencies

Run `sh replay.sh` with GNU C++17, GMP and 64-bit long.
The first part of check.cpp adapts the root contraction and
moving-dual verification of [#8280](https://github.com/isogeny-labs/crypto/pull/8280),
adding a check on the nine price responses. See that proof
for exact cancellation and the continuum curvature bound.
The replay uses integer endpoints in units of 2⁻²⁵⁶, outward
products and quotients, and strict interval comparisons.
Numerical solves only propose centers or responses. The new
checks compare the two normal derivatives, certify the linear
velocity solve and both Taylor coefficients, and bound the
finite-scale derivative over the stated intervals. The
analytic continuation, support argument and compactness step
are paper proofs. The initial note records the starting formulas.
