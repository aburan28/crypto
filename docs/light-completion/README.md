# Light completion and the support of every boundary minimizer

Consider the punctured binary cube boundary problem from
[#8269](https://github.com/isogeny-labs/crypto/pull/8269).
At **every** reduced minimizer the following hold.

* All three light loops are positive.
* A light edge occurs exactly when the heavy square uses its difference.
* For each upward difference, either every possible cross cell occurs
  or none does.

The new upper endpoint is tiny progress numerically but separates two
completions rigorously. We obtain **1.97 < M∂ < 1.998055961974**.
We also give an exact dual at fixed heavy table and trial direction.
The lower endpoint is inherited. Neither the global target 1.99 nor
a statement for interior laws follows.

## Setup

Use vertices 0 through 6 as three-bit vectors and real differences
w_ij = j−i in bit coordinates. The heavy square is 0 through 3 and
the light triangle is 4 through 6. In the reduced law X,Y,Z denote
the symmetric heavy table, upward table and symmetric light table.
The row sums h of X are positive with total one. The light row sums
l of Yᵀ and Z combined are positive with total one. Write D_w and
F_w for the corresponding label sums of X and Y, and s_w=√D_w.
The symmetric costs on the three blocks are

    z_ab = X_ab²/(h_a h_b D_w),   z_aj = Y_aj²/(h_a l_j F_w),
    z_jk = Z_jk²/(l_j l_k D_w).

Here a,b are heavy and j,k light. Zero denominators require zero
entries and give zero costs. Put d_i=√z_ii, E_i=Σ_k z_ik² over
all sites. Each row sum and each directed difference sum of costs
must be ≤ M. Also require

    circle = Σ_i d_i²/(1−E_i/(2M²)) ≤ M.

We use attainment from the boundary reduction and the spectral
criterion of [#8270](https://github.com/isogeny-labs/crypto/pull/8270).
With X fixed, allow independent symmetric light and cross costs.
For 1<M≤2 form

    Q_jk=s_w √z_jk,   U_wj=Σ_{a:w_aj=w} √(h_a z_aj),   K=Q+UᵀU.

A passing cost table with ρ(K)≥1 suffices for existence. Divide
light roots and cross costs by ρ, use the positive unit Perron vector
x, take l_j=x_j², Z_jk=x_j Q_jk x_k and
Y_aj=x_j √(h_a z_aj) (Ux)_w with updated data. Unused light
labels can be discarded. Conversely an actual passing law gives
K√l=√l. In particular a trial score xᵀKx≥1 suffices for any
nonnegative unit x.

## An exact dual including zero capacities

Fix X and x. If heavy costs alone fail, completion is impossible.
Otherwise zero is feasible. Use a compact box B of three light
loop roots in [0,√M], three unordered light edge costs and twelve
cross costs in [0,M]. The score f is concave. Each upward label
contributes

    (Σ_e c_e √z_e)²,     c_aj=x_j √h_a,

so its mixed terms are positive multiples of geometric means.
The row and label sums L_p are convex, counting each incidence
as in the original table. On their feasible set circle is convex
by quadratic over linear composition with a concave denominator
at least 1/2.

For each unordered pair e,k within an upward label replace
2√(z_e z_k) by u_ek z_e + z_k/u_ek with u_ek>0 in the expansion,
calling the result f_u. Use prices μ_p≥0, γ>0 and v_i≥0 with r_i≥v_i²/γ. Then

    max feasible f = inf_{μ,γ,v,r,u} max_B [
        f_u + Σ_p μ_p (M−L_p) + γ M
        + Σ_i (r_i(1−E_i/(2M²)) − 2v_i d_i) ].             (1)


Indeed the lifted price domain is convex and the expression is
affine in r, concave in primal variables and convex in prices.
For each box point violating any L_p bound the infimum is −∞.
Otherwise minimizing over r,v gives −γ circle for the last sum,
by completing squares. Sending γ to infinity excludes violations,
and γ tending to zero handles slack. The u infimum recovers the
score even at zeros by limits. Sion's minimax theorem now applies
with compact primal box. There is no need for strict feasibility
or finite attaining prices. With independent r the inner maximum
separates into univariate maxima of the forms

    a d − p d² − q d⁴,     a √z − p z − q z²,     a z − q z².

Here p,q≥0 and the square-root coefficient is nonnegative. Endpoints
and interior stationary points suffice, with constant terms handled
directly. Maximization over X and x remains outside this dual.

## A degeneracy at budget two

We need s_0>0 and some circle contribution that decreases on
shrinking the free costs. We prove that **if all light loops vanish,
all four heavy loops are present** in any passing law at M≤2.
Increase the budget to two for this step.

Use the trace estimates of
[#8263](https://github.com/isogeny-labs/crypto/pull/8263).
Let P_ab=X_ab/√(h_a h_b). Split off √h, then the plane spanned
by the two centered bits multiplied by √h, then the last direction.
Let a be the plane trace, u the last diagonal, d the maximum of
zero and a/2 minus either standardized bit Rayleigh quotient.
Put b=Σ Z_jk, s=D_0, T=1+a+u and

    A=(1−a/2+d)/4,    S=a+b−1,    H=1+a²/2+u²+2d².

The estimates used are s≤S, D_w≤A for w≠0, and

    H+L ≤ 2(1−s)+V ≤ 2,

where V sums diagonal squares of P,Q and L=b² in general,
strengthened to 3b²/2 when tr Q=0. Indeed the two squared
matrix norms dominate H+L by summing diagonal squares in adapted
bases, and weighting label bounds by D_w gives the upper bound.
A changed bit bounds each oriented mass by its crossing probability.
For s≤S, the heavy rows weighted by h contribute at least
2−a+s from X by the odd projection estimate of #8263 and at
least 1−b from Y by labelwise Cauchy. Since b≤1, a≥0 and |u|<1
by a+b≥1 and H+L≤2. Thus T>0 and s>0 in general.

Now suppose tr Q=0 and one heavy loop is missing. Then
S≤√(8/3)−1<.64 and a²/2+3b²/2≥3/8, giving 0<A<.40.
Keep only the other three heavy rows. They contain all diagonal
squares. The deleted row contributes at most 2A to the squared
norm of P since its loop is absent. Thus J, the sum of √E_i/2
on the retained rows, satisfies

    2J ≥ ‖( V/s, (H−2A−V)₊ / √(A(1−s)/2) )‖₂.

Indeed within a row the nonzero heavy differences use at most one
of each opposite pair, so their squared masses sum to at most
A(1−s)/2. Apply Cauchy to off-diagonal entries and the triangle
inequality to the two components. Use V≥T²/3 in the first and
V≤2s in the second. Replace s by S since the positive part of
(H−2A−2s)/√(1−s) decreases until zero by H−2A≤2.

Let B be the affine tangent of H−2A−2S at
(a,u,d)=(.755,−.333,.035), leaving S linear. Set

    R=(2−A/.34−(1−S)/1.30)/.23506,
    J'=[.7700(2qT−3q²S)+.6379 B R]/2,   q=1.31.

R is positive and minorizes √(2/(A(1−S))) by the tangent at
(.17,.65) with denominator rounded up. Thus J≥J' by a unit
ball dot product and the square tangent, also when B<0.

For p_i=P_ii, e_i=E_i/8 put G=Σ p_i² e_i/(1−e_i).
The circle gives V+G≤2s, hence G≤2−H−L. With w=.55,
α=w/(1+w), this implies

    H+L−2+w(V+G/α−2S) ≤ 0.

Weighted Cauchy gives V+G/α ≥ T²/(3−Σ g(√E_i/2)) on the
retained rows, with g(y)=y²/(2α+(1−α)y²). Its tangent at
t=.4 lies below g on [0,1] since curvature changes sign once
from positive to negative after t and the endpoint passes.
The square inequality with r=.59 gives the lower bound

    K' = 2rT−r²[3(1−g(t)+t g′(t))−g′(t) J'].

But H+L−2+w(K'−2S), substituting b=1+S−a, has global
minimum above .013. The replay verifies this four-variable
quadratic by rational interpolation and square completion.
This contradiction proves the degeneracy claim.

## Why every minimizer fills these cells

First, if a passing table has trial score strictly above one,
a smaller budget is possible. The previous lemma applies to the
reconstructed law, so s_0>0. Either some light loop is positive
or all heavy loops are positive and some cross cost is positive.
Indeed if both light loops and cross costs vanish then b=1 and
H+3b²/2>2. These alternatives carry back to the input costs.

Multiply all free costs by 1−ε (including squared loop roots).
The circle decreases to first order in ε, through a loop numerator
or the energy of a heavy row with a positive loop. Light rows and
upward labels gain slack. For fixed h replace X by

    X_t=(1−t)X+t diag(h).

Heavy off-diagonal costs scale by 1−t, and each heavy diagonal
cost is at most (1−t)z_aa+t by convexity of the quadratic over
D_0. For t≤ε each heavy row is thus at most (1−t)M+t<M.
Nonzero horizontal labels gain slack and the zero label is
bounded by the circle. Take ε small and then t small enough
to preserve both circle slack and score above one by continuity.
All inequalities now permit a smaller budget. This proves the
claim and shows that at a global minimizer (1) equals one for
its own trial vector.

More quantitatively take ε=Ct for a sufficiently large fixed C.
The change in the circle from moving X is O(t) uniformly near the
original point since D_0>0 and denominators stay positive. The
first-order decrease above therefore ensures slack at least a
positive multiple of t in every constraint. The score at the
original positive vector changes by O(t) since nonzero heavy
label roots scale by √(1−t) and the zero root is smooth.

Insert cost κt into a missing light loop, a missing light edge
with positive heavy difference mass, or a missing cross cell on
an occupied upward label. Use both orientations for an edge.
For small fixed κ>0 the slack suffices by bounded derivatives
in costs. The gain is at least a positive multiple of √t in Q
or in the mixed term with an existing cross cell. This beats
the O(t) loss and contradicts the strict-score argument. The
reverse implication for light edges follows from their cost
definition. No positivity on wholly absent labels is asserted.

## Rational comparison and independent dual check

Take W in check.cpp from [#8267](https://github.com/isogeny-labs/crypto/pull/8267).
Normalize X by the heavy block total and Y,Z by the sum of the
last three rows. Fix x=√l. Write ε=10⁻¹². The reference score is
one by the row identities. At M₁=1.998055961974 the reference
violates the circle by more than ε/4. Multiply all cross costs
by 1+8ε and light loop root 5 by 1−20ε. The score rises by

    ε (8 Σ Y_aj − 20 Z_55) > ε/4.

All constraints pass strictly at M₁ after this change, giving
the claimed upper endpoint by reconstruction and continuity.

At M₂=1.998055961980 both completions pass. The optimum for
this X,x is **between 1+ε/4 and 1+15ε**. Here are details for
checking the upper bound independently of a numerical optimizer.
Use the row prices mu, two positive axial label prices nu and
circle price gamma in check.cpp, all other prices zero. Evaluate
at reference costs z, e_i=E_i/(2M₂²), taking v_i=γ d_i/(1−e_i)
and r_i=v_i²/γ. Start the gap account at the sum of priced
slacks. For each free cell let p sum its row and label prices,
and r sum r_i/(2M₂²) over incident rows counted once.

* For positive off-diagonal reference cost z, tangent-bound
  its objective in costs. The slope g is Z_jk/z for a light
  edge and Y_aj/z for a cross cell, by the reconstruction
  identities and equality in the geometric mean bound.
  The remaining variation at cost y is at most
  (g−p−2rz)(y−z)−r(y−z)². Add (g−p−2rz)²/(4r).
* For a loop set B=p+2rz and C=Z_jj/(2z)−γ/(1−e_j).
  Tangent-bound −r y² at z. The remaining expression varies
  as 2C√z √y−B y. Add z(C−B)²/B by completing the square.
* On each empty upward label the replay checks Σ h_a l_j/p<.68.
  Weighted Cauchy bounds the whole label by its linear charges.
  Every occupied upward label is full in W.

All divisors are checked positive. The final gap is below 15ε.
The lifted prices handle empty labels without choosing a finite
geometric mean ratio there. This comparison leaves open the
gain from moving the trial vector or heavy table.

Run `sh replay.sh` with C++17 and GMP on a 64-bit Linux host.
It compares exact rational assertions and output against check.txt.
The replay checks the numerical inequalities. The analytic steps
and cited reductions remain paper proofs. The initial note records
the starting plan.
