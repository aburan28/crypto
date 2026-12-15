# The joint region for omitted mass and displacement at 66

Fix **0 ≤ ε ≤ .01 and 0 < a ≤ 10⁻⁸** in the two-percent
punctured-cube chart of [#8303](https://github.com/isogeny-labs/crypto/pull/8303).
Let M be the minimum budget. For tables passing at M+a let
d denote the change at 66 from the optimizer and m the total
unordered mass outside its support.

The attainable region is exactly

    d₋(0) ≤ d ≤ d₊(0),       0 ≤ m ≤ R(d).

The analytic upper boundary vanishes at both ends and satisfies
**2 < −R″(d) < 34**. Every point on this arc has a unique
table, binding exactly the original nine distinct tests.
The two ends have the original support. Everywhere else on
the arc the support adds exactly 24 and 35.

Equivalently, every fixed mass from zero to the maximum m*
gives a full interval [d₋(m),d₊(m)]. The two endpoints have
unique tables and coincide just at m*. Below we construct
the arc, give its leading law including the coalescence, and
compare against every support. At a=0 only the base point occurs.

## Setup

We use the base optimizer and residual conventions of #8299.
Symmetric chart blocks X,Y,Yᵀ,Z split after 3 on the three-bit
sites 0–6. Entries are nonnegative. X sums to one, as do Y and
Z together. Row sums of X and [Yᵀ Z] are within two percent
relatively of the [#8280](https://github.com/isogeny-labs/crypto/pull/8280)
masses. With y=sum Y, the chart cost is

    z_ij = N Q_ij²/(M_i M_j D_w),     N=1+ε(1+y).

M_i are row sums of [X εY] and [Yᵀ Z]. For directed real bit
differences w, D_w sums X plus εZ horizontally and Y upward,
using reversal downward. A zero cell costs zero and zero
denominators require zero cells. Row and label cost sums and

    circle = Σ_i z_ii/(1−Σ_j z_ij²/(2B²))

must be ≤ B. Write x in the retained order

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

The omitted masses o and label-canceled numerators t are
independent inputs to the smooth extension, with omitted costs
N t_ij/(M_i M_j). Physically t=o on 03,05,06,16,25,34.
On 24 and 35 use o=r(b,1−b), t=r(b²,(1−b)²).

Let G contain the six row residuals excluding 5, two positive
horizontal axis residuals and two normalization residuals.
All residuals are left minus right. Use the fixed positive
circle price c and write

    F=p·G+c(circle−B),   D=−F_B,    A=G_x,    H=F_xx,
    K=[ H Aᵀ ; A 0 ].

The last two prices are signed normalization multipliers.
At the optimizer G=0, circle=M, F_x=0. We use infinity norms
unless indicated. Put h=10⁻⁴ and u=√a≤h.

## A family with prescribed mass, share and force

Use only the pair 24,35 among omitted cells, so m=r. Solve

    G=0,    circle=B,    F_x=λ e₆₆

for x,p,B in the rectangle

    |λ|≤3.55h,    0≤r≤4h²,    .54≤b≤.59.

We first keep b independent. At the point of evaluation put

    k(v)=v F_o24+(1−v) F_o35+v² F_t24+(1−v)² F_t35,
    φ=k′(b).

Hold the four coefficients fixed in the polynomial derivative.
Differentiating the equations gives the identities

    D δB = λ δd + k(b) δr + r φ δb,
    K δ(x,p) = (e₆₆,0) δλ − f δB − J_r δr − J_b δb,

where f,J_r,J_b are the partials of (F_x,G) in B,r,b.
The normalization prices are determined by stationarity at
00 and 44 since neither is forced. This explains the pivot
subtractions in the definition of the radial derivatives in
the verifier.

### Bounds used in continuation

We use the candidate box and the r=0 force branch proved in
#8303. For each scale slab, let v₀ be column 19 (zero based)
of the point inverse proposal for K at the base. The candidate
radii on x and the eight positive prices are c_i h, where

    c_i=max(.26,3.6(|v₀ᵢ|+.01)).

The budget radius is 16h². The last two multipliers are
unrestricted and do not enter K. In this box the retained
cells and active prices are positive, the chart and inactive
tests are strict, 1.2<D<1.3, and the inverse row sums are
below 5 on the first 28 rows, below 30 throughout. The
leading coefficient of k lies in (5,7), its minimum in
(.42,.52) and its minimizer in (.55,.58). Hence

    .42<k(b)<.532,   |φ|<.56,
    ‖f‖≤5,   ‖J_r‖≤100,   ‖J_b‖≤600r.

Indeed the gradient bound for the physical radial direction
is 100, with test derivatives bounded by 80. For changes in
the independent o,t inputs use 300 for the gradient and 80
for tests, with input velocity at most 2r per unit b.
Normalization derivatives obey these bounds as well.

The replay verifies two more estimates throughout these boxes.
Use a subscript I for the first 28 components, and put
w=K⁻¹(e₆₆,0). Then

    ‖w_I‖<.30,    .17<w₁₉<.30,
    ‖[K⁻¹(J_r+βf)]_I‖<8       for 0≤β≤.60.                 (1)

Here w₁₉ refers to the coordinate for 66. The radial estimate
keeps the derivative of each test together with its own
budget term. Bounding the right side first by its largest
entry and multiplying by the inverse norm would lose too much.

### Closing the box

The equations are regular because the scalar feedback after
solving with K is at most 3.55h·25/1.2<.008. Start at r=0
and continue at fixed λ,b. Write β=B_r. The crude estimates

    |d_r|≤5(100+5|β|),    1.2|β|≤.532+3.55h |d_r|

give |β|<.60. The lower bound on k then gives β>0. By (1)
the first 28 radial velocities are below 8 in modulus.
At r=0 the velocities in λ differ from v₀ by less than .01
on those components by #8303. Thus total travel is at most

    (3.55/3.6)c_i h + 8·4h² < c_i h.

The initial budget travel is at most .24(3.55h)²/(2·1.2)
by the r=0 slope bounds of #8303, and the radial addition is
at most 2.4h². The other two multipliers stay bounded by the
full inverse estimate. These strict inclusions give analytic
continuation on the entire rectangle, with analytic dependence
on parameters by local uniqueness along the paths.

## Selecting the interior share

Write Y for the first 28 solution variables in this section.
At independent b the equations give

    ‖Y_λ‖≤.30+25|B_λ|,     |B_λ|≤3.55h ‖Y_λ‖/1.2,
    ‖Y_b‖≤3000r+25|B_b|,   |B_b|≤(3.55h ‖Y_b‖+.56r)/1.2.

Thus ‖Y_λ‖<.31, d_λ>.16 by (1), and ‖Y_b‖≤3100r.
The normalization prices cancel from φ. The directional
bounds of #8303 give 5200 as a bound on changes of φ through
its coefficients per unit infinity-norm change of Y,B,o,t.
In fact each raw gradient and charge has bound 1300 and the
absolute weights sum to four. Consequently

    φ_b≥10−5200·3100r>9,
    |φ_λ|≤5200·.31,       |φ_r|≤5200·8.

At the ends of the share interval φ has opposite signs.
There is exactly one analytic zero b(λ,r), including the
limiting share at r=0. It satisfies |b_λ|<180 and |b_r|<4700.

From now on all derivatives include this choice of share.
Using the preceding estimates gives

    ‖Y_λ‖<.34,    .13<d_λ<.34,    ‖Y_r‖<9,
    B_λ=λ d_λ/D,       B_r=(k(b)+λ d_r)/D>.32.             (2)

## Slicing the region

Write B₀(r)=B(0,r) and d₀(r)=d(0,r). The mass m* is the
unique root B₀(m*)=M+a, with m*<4a. This is the omission
maximizer of #8303 because the λ=0 family agrees with that
continuation. At either outer force and r=0 the budget excess
is at least .21(3.55h)²/(2·1.3)>h² by #8303. It grows with r.

For 0≤m<m*, (2) therefore gives exactly two forces solving
B(λ,m)=M+a, one of each sign. Define d₋(m),d₊(m) by their
displacements. At m=m* set both equal to d₀(m*).
The intermediate forces pass at M+a since their own budgets
are smaller and the circle decreases with budget. Their
strictly increasing displacements fill the entire interval.
The force signs need not be the signs of the displacements.

### Why competitors cannot extend an interval

Fix an endpoint candidate at mass m and freeze its prices
and budget. For a competitor of the same mass let l be its
singleton mass, s=m−l its pair mass and j the absolute
difference of pair shares (arbitrary competitor share if s=0).
Set U=2l, m₀=U+2sj and X₀=‖Δx‖. Let S denote its first eight
slacks weighted by the candidate prices.

The comparison from #8303 applies with this candidate. To
make explicit why the two optimizations can be combined,
change x first and then the omitted inputs. The retained
linear term is exactly λΔd. The averaged inverse estimate
only uses the candidate radii, the competitor localization
and stationarity at the normalization pivots. It gives
retained quadratic cost at least

    .4 X₀² − .03 S − 400000 m₀².

At the competitor retained point replace l units of pair
mass by singletons at the candidate share. The cost is at
least (.75−.58)l≥.08U by the corrected pivot bounds of
#8303. Changing the remaining share costs at least

    2sj² − 6.76·10⁶ s(X₀²+U²).

Indeed φ vanishes at the candidate. The derivative in share
after the first changes is bounded by 5200s(X₀+U) and the
second derivative is at least 9s. Neither fact requires
λ=0. Apply Young's inequality. With m₀²≤2U²+8s²j²,
s≤4h² and U≤8h² the combined losses are bounded by
.271 X₀²+.065U+.129sj². As the competitor has F≤−S,

    λΔd + .129 X₀² + .015U + 1.871sj² + .97S ≤ 0.

This proves both extremal inequalities and uniqueness, also
at the meeting point where λ=0. At m=0 the choice of share
describes the same table. The claimed supports follow from
positivity and the strict interior share.

## Curvature of the upper arc

Parametrize the level B=M+a by λ between its two solutions
at r=0. There is a unique r for each such λ by (2).
Use dots for differentiation along this level. Then

    ṙ=−λ d_λ/(k+λ d_r),     |ṙ|<.00030,
    .12<ḋ=d_λ+d_r ṙ<.35,     R′(d)=−λ/k.

This parametrizes a graph from the lower to the upper
zero-mass endpoint. At each positive height its superlevel
interval is precisely the slice proved above.

For clarity, ‖Ẏ‖<.35 and |ḃ|<182, so the velocities of
o,t are also below .35. The direct share derivative of k
is zero. In differentiating its coefficients the pivot
correction uses only 44, with raw derivative bound 240.
The bound 1300 applies to the sum of the absolute raw
gradient and charge derivatives for each omitted cell.
Since the share squares are bounded by their shares,

    |k̇|≤(1300+240)·.35=539,
    −R″(d)=(k−λ k̇)/(k²ḋ).

Substituting .42<k<.52 gives the strict bounds 2 and 34.

## Leading law, including the meeting point

Put g=M+a−B₀(m) and C(m)=√(2D(0,m)d_λ(0,m)). Uniformly,

    d±(m)=d₀(m) ± C(m)√g + O(g).

Indeed B−B₀ has a double zero at λ=0 with quadratic
coefficient d_λ/(2D)>0. Using λ times the positive square
root of the divided difference gives an analytic signed
coordinate. The inverse is regular by (2), including at
zero. Compactness of the parameter range makes the error
uniform. Thus as m increases to m* the two branches meet
with leading half-width C(m*)√(B₀′(m*)(m*−m)).
The graph itself is regular and horizontal there.

Equivalently, set κ=B₀′(0)=k/D at the base with optimal
limiting share. Throughout the arc,

    a = κm + d²/C(0)² + O(a^(3/2)).

This follows by expansion since m=O(a), d₀(m)=O(m) and
d=O(√a). The exact gap g in the first formula preserves
the meeting point even where the leading approximation
a−κm becomes inaccurate.

## Verification

Run `sh replay.sh` with GCC and OpenMP on x86-64 Linux.
Run `python3 bounds.py` for the exact rational checks of the
continuation, comparison and curvature margins.
The verifier uses the base continuation, moving dual, energy
and averaged inverse calculations of #8303. The zero-mass
force branch and its travel and slope estimates are cited
from that result. This replay replaces the cubic sign analysis
with the two new solves in (1) on 7,000 joined scale slabs.

For the radial right side, mode 7 differentiates the
unordered formulas at fixed budget and adds the budget
derivative separately. The independent ordered calculation
in direct builds both orientations of the physical pair
with a nonzero allowed constant mass and an increment.
It propagates the mixed derivative of the priced cost
and the first derivative of every residual. Both interval
right sides must overlap componentwise and both solves
must independently give the bound 8. The replay also checks
four finite displacements by the ordered route and enables
signed-overflow and floating-point exception checks.
