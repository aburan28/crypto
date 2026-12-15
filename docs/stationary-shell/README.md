# Isolating a strict local minimum on the punctured cube

Let m⁰ be the reference masses of
[#8279](https://github.com/isogeny-labs/crypto/pull/8279).
Among **all reduced laws** with positive masses m' satisfying

    max_i |m'_i/m⁰_i − 1| ≤ .00030,

there is a **unique minimizing law**. Its budget M satisfies

    1.9980559619682794498962228 < M < 1.9980559619682794498962229.

In particular it is a strict local minimum. Exchanging the two
low bits gives a distinct labelled copy with the same budget
in a disjoint region. The two are equivalent under symmetry.
This improves the global upper endpoint slightly. The global
lower bound remains 1.97, and lower minima elsewhere are not
excluded. Uniqueness of the minimum in this region does not
exclude other stationary points at higher budgets.

The argument has two parts. A contraction certifies a root
of the stationarity equations on the proposed support. A dual
bound centered at this exact root compares it with every other
support. The second part is essential to the region claim.

## Tables, costs and active constraints

Use the bits of 0 through 6 as real vectors and w_ij=v_j−v_i.
Let H={0,1,2,3}, J={4,5,6}. Use symmetric nonnegative tables q
with blocks X,Y,Yᵀ,Z. The heavy masses are the row sums of X,
the light masses the row sums of [Yᵀ Z]. Each layer sums to one.
To obtain m⁰ normalize the heavy block of W in check.cpp by its
total and the other entries by the sum of the last three rows.

For i≤j, let D_e with e=ij be the directed difference sum on
w_ij in X for internal cells and in Y for upward cells. At
masses m put z_e=q_ij²/(m_i m_j D_e), extending symmetrically.
Zero denominators require zero entries and give zero cost.
Row and directed label sums of z must be ≤M. Also require

    Σ z_ii/b_i ≤ M,     b_i=1−Σ_j z_ij²/(2M²).

The row bounds ensure b_i≥1/2. Multiplying by tr X gives the
equivalent inequality Φ≤0 where

    Φ=Σ_i (q_ii/m_i)²/b_i − M tr X.

All loops vanish if tr X=0.

The positive unordered cells of the certified law, in order, are

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

The tight rows are 0,1,2,3,4,6. Both axial label bounds (and
their reverses) and the circle bind. All remaining label bounds
and row 5 are strict. Write p for seven row and two positive
axial prices, with p₅=0 and the other eight positive. The two
positive axes follow low-bit then second-bit order. Fix the
circle price g=.227525095 divided by the normalized reference
heavy trace. This chooses a scale for the multipliers.

## A 31-dimensional system

Let Ψ be the sum of the priced row and axial residuals (cost
sum minus M) plus g Φ. Use the 20 entries above, eight free
prices, M and two multipliers λ_H,λ_J, in that order. Enforce
the nine tight inequalities as equations and both normalizations.
The other 20 equations are partial derivatives in the supported
cells, holding M fixed, of

    Ψ − λ_H(Σ_H m_i−1) − λ_J(Σ_J m_i−1).

Here the masses are functions of the table. Scaling Y,Z together
leaves all costs and Φ unchanged, so at a normalized root
λ_J=0 by the directional derivative along that scaling.

For clarity define A_e as the row and axial incidence vector
of cell e, counting loops once. At a positive supported table put

    t_i=q_ii/(m_i b_i),     c_i=g t_i²/(2M²),
    P_e=A_e·p,              C_e=Σ_{distinct endpoints} c_i,
    T_e=P_e+2C_e z_e,       J_e=T_e z_e/D_e,     2H_e=2T_e z_e/q_e.

Treat the masses temporarily as independent variables. Their
partial derivatives in Ψ are −L_i/m_i, where

    L_i=2g t_i q_ii/m_i + Σ_{ends at i} T_e z_e.

This last sum counts a loop twice because its cost contains
m_i² in the denominator. Put π_i=λ_layer(i)+L_i/m_i. The
marginal price of e is π_j for a loop or an upward cell and
π_i+π_j for an internal edge. With masses fixed, the partial
derivative of Ψ in e is

* 2H_e,
* minus the sum of J_f over supported cells with w_f=w_e if
  i is heavy, because q_e enters those denominators,
* plus 2g t_i/m_i on loops and minus g M on heavy loops.

Parallel edges in increasing bit index order agree in orientation.
The 20 equations equate these derivatives to the marginal prices
by the chain rule. This is the system differentiated by the
interval program. A separate check builds the scalar Lagrangian
from ordered cells and differentiates it directly.

## Root certification

Write the system as R(u)=0. Six numerical Newton steps from
the rational reference propose a dyadic center u₀ and a point
matrix B approximating the inverse Jacobian. Let I be the cube
about u₀ with radius δ obtained by rounding 10⁻³⁰ upward to
a multiple of 2⁻²⁵⁶. The replay verifies

    ‖B R(u₀)‖∞ < δ/4,       ‖Id−B R'(I)‖∞ < 1/2.

The second norm is the maximum absolute row sum with interval
bounds. Thus u ↦ u−B R(u) contracts I into its interior.
The norm bound implies B is nonsingular, so the unique fixed
point is a root. Positive entries, positive free prices, and
strict unused constraints hold on the enclosure. All seven
root masses m satisfy |m_i/m⁰_i−1|<10⁻⁶.

The output in check.txt gives the floor of each coordinate
times 10²⁵, except the exact zero. Coordinates 0–19 specify
the law, 20–27 the free prices, 28 the budget and 29–30 the
normalization multipliers. Every nonzero coordinate is strictly
inside its reported decimal bin since the root is interior to I.

## A dual centered at the exact solution

From now on q,m,M denote the root. A competitor has table a
and masses m'_i=m_i(1+s x_i), where s=max |m'_i/m_i−1|.
For s>0 use ‖x‖∞=1, Σ_H m_i x_i=Σ_J m_i x_i=0. We cover
s≤ρ=.00031. For s=0 use x=0. This covers the entire claimed
reference region since (.00030+.000001)/(1−.000001)<ρ.

Use the moving dual of #8279 with these center data. Choose
linear responses y,v,u,j in x and set

    p'=p+s y,   π'=π+s v,   t'_i=t_i(1+s x_i)(1+s u_i),
    J'_e=J_e(1+s j_e).

Determine 2H'_e by the derivative matching equation above,
using π', J' and the loop coefficient 2g t'_i/m'_i. This is
affine in s. Its constant term is exactly 2H_e by stationarity.
Put

    T'_e=m'_i m'_k (H'_e)²/J'_e,    P'_e=A_e·p',
    C'_e=Σ_{distinct endpoints} g(t'_i)²/(2M²)

for cell e=ik. At s=0 these agree with the definitions above.

Evaluate the priced residual Ψ' of a at budget M, with prices
p',g. Any competitor passing at budget ≤M has Ψ'≤0. The
circle tangent at t'_i lower bounds each fraction by
2t'_i a_ii/m'_i − (t'_i)² b_i(a). For each supported reference
cell and candidate cost z, use

    P' z + C' z² ≥ T' z − (T'−P')²/(4C'),
    T' z ≥ 2H' a_e − J' D_e(a).

Both are completed squares, including the closed zero case for
the perspective. The resulting linear coefficients on supported
cells are the marginal prices by construction. On 03 use
z₀₃=a₀₃/(m'₀ m'₃) and the strict row price test below. On
omitted upward labels use weighted Cauchy. Thus

    Ψ' ≥ F(s,x) = Σ_i π'_i m'_i − M Σ_l p'_l − g Σ_i (t'_i)²
                  − Σ_{supported e} (T'_e−P'_e)²/(4C').          (1)

### Why both low-order terms vanish exactly

All bounds are equalities at q with s=0. In particular
(T_e−P_e)/(2C_e)=z_e, and the prices multiply tight constraints
or vanish. Hence F(0,x)=0.

For the derivative, hold the table at q but insert the varying
masses m' independently in the cost and circle formulas. The
same lower bound holds, now with Σ π'_i m_i in place of
Σ π'_i m'_i because the linear coefficients sum against the
fixed table. The difference is differentiable and nonnegative
for both signs of small s, with value zero at the center, so
its derivative vanishes. Empty cells remain zero. In the priced
expression the price variation contributes zero because row 5
has identically zero price and all other priced constraints
bind. The mass variation gives −Σ L_i x_i. Restoring the
varying marginal term in (1) gives

    ∂_s F(0,x) = Σ_i (π_i m_i−L_i)x_i = 0

by the two normalizations. This identity uses the exact root.
An interval containing zero alone would not prove it.

## Interval curvature check

Here are details to reproduce the bound without requiring
floating-point equality of the response or the stationary law.
Expand F(0,x)−F(s,x) through order two. Write Q for its
quadratic coefficient. For a site put

    U_i=(1+s x_i)²(1+s u_i)²,
    U_i1=2(x_i+u_i),       U_i2=(x_i+u_i)²+2x_i u_i.

Then C'=Σ c_i U_i, with coefficients C₁,C₂. On a cell ik
write H'=H(1+s h), J'=J(1+s j), suppressing cell indices.
The coefficients of T'−P' are

    B₁=T(x_i+x_k+2h−j)−A_e·y,
    B₂=T[x_i x_k+(2h−j)(x_i+x_k)+(h−j)²].

Indeed (1+s h)²/(1+s j)=1+s(2h−j)+s²(h−j)²/(1+s j).
Putting R=z_e, use the identity

    (T'−P')²/(4C') = R(T'−P') − R² C' + (T'−P'−2R C')²/(4C').

The resulting Q is

    Σ_i [g t_i² U_i2 − m_i x_i v_i]
    + Σ_e [R B₂ − R² C₂ + (B₁−2R C₁)²/(4C)].

The five free coordinates are 0,1,2,5,6. Solve for 3 and 4
from the two weighted sums. The program proposes a response by
quadratic elimination with a .01 penalty on squared changes
u,v,j and holds y₅=0. It rounds the response to units of 10⁻⁸.
The proof uses the rounded map, with no penalty. Interval
polarization on the free basis and five positive elimination
pivots certify

    −Q ≥ .007 Σ_i x_i².

### Vertices and the cubic remainder

For each layer enumerate all signs except one free coordinate,
solving for that coordinate. An extreme point cannot have two
coordinates strictly inside the cube since they could move in
opposite weighted directions. Interval tests distinguish the
admissible choices for the enclosed masses, giving 72 product
vertices. Linear extrema and upper bounds on convex functions
are therefore certified by these vertices. Tests at s=ρ also
cover smaller s by shrinking x.

At every vertex the verifier checks nonnegative prices with
sum above .95, positive tangent denominators and the following
strict inequalities, using V to bound all light π' above.

    p'₀+p'₃ > (1+ρ)² m₀ m₃ (π'₀+π'₃),
    V Σ_{ik on label} (1+ρ)² m_i m_k/(p'_i+p'_k) < 1.

The second test is for each absent upward label. The reciprocal
sum is convex in prices and all denominators are positive.
Cauchy gives Σ (p'_i+p'_k) z_ik ≥ V Σ a_ik, strictly if the
label is used. These bounds justify the omitted cells in (1).

For completeness let |·|_* denote a maximum absolute linear
value from the vertices. Set a_i^*=|u_i|_* and

    W_i=2(1+a_i^*)a_i^* + ρ(a_i^*)²,    N_i=1+4a_i^*+(a_i^*)².

The remainder in U_i is bounded by s³ W_i and |U_i2|≤N_i.
For a cell put β=|2h−j|_*, d=|h−j|_*, n=|j|_* and

    W_T=T[β+d²(2+ρ+n)/(1−ρ n)],    W_C=Σ c_i W_i.

The ratio identity above gives a remainder at most s³ W_T
for T', since (1+s x_i)(1+s x_k) differs from 1+s j by
at most s(2+ρ+n). Define

    A=T(1+2β+d²)+ρ W_T + 2R(Σ c_i N_i+ρ W_C),
    D=B₁−2R C₁,     a*=Σ c_i a_i^*/C,
    C_low=C(1−ρ)²(1−ρ a*)².

All site sums in these cell formulas count distinct endpoints.
Then |T'−P'−2R C'|≤s(|D|+s A) and by weighted Cauchy
C'≥C(1−s)²(1−s a*)². The upper bound on the last square in
the penalty identity, divided by s², is convex in s by its
nonnegative power series. Bound it by the chord from 0 to ρ.
Thus an upper bound on the cubic loss coefficient is
g Σ t_i² W_i plus the sum over cells of

    R W_T + R² W_C + [(|D|+ρ A)²/(4 C_low) − D²/(4C)]/ρ.

This is convex in x since C_low≤C. The replay verifies a total
below 21 at all vertices. It also directly evaluates the
unexpanded (1) at the outer vertices as a separate check.

## Strictness and recovery

For s>0 the exact cancellations and interval estimates give

    F(s,x) ≥ s²(.007−21ρ) > .00048 s².

This contradicts Ψ'≤0. At s=0 a passing competitor must give
equality throughout. The strict unused-cell bounds force zero
on every omitted cell. Each supported C_e is positive, so the
first completed square fixes every cost at its positive root
value. Then the second square fixes a_e/D_e(a)=H_e/J_e.
Since z_e=a_e [a_e/D_e(a)]/(m_i m_k), this recovers each
entry of q. Tight constraints prevent this law from passing at
any smaller budget. Finally the reference masses satisfy
1.0003 m⁰₅ < .9997 m⁰₆, separating the swapped regions.

## Replay

Run `sh replay.sh` on 64-bit Linux with GNU C++17 and GMP.
All verification intervals use integer endpoints scaled by
2²⁵⁶. Multiplication encloses all four products and division
uses directed integer rounding with denominators excluding
zero. Strict comparisons separate endpoints. Midpoint inverses
and floating elimination only propose data. The contraction,
active set and curvature tests use outward bounds. The direct
ordered-cell derivative check and unexpanded vertex checks
supplement the proof. The initial note records the starting
system. This result concerns the reduced problem only.
