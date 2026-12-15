# The largest entry error on every fixed-mass slice

In the two-percent punctured-cube chart fix 0≤ε≤.01, let M
be the minimum budget and fix **0<a≤10⁻⁸**. Measure errors
from the minimizing table at this ε. Prescribe the mass m off
its support, counting each unordered cell once, and allow
all tables passing at M+a.

**Cell 66 wins strictly against every other cell** for every
attainable m, including the maximum m*. Let d₋(m) and d₊(m)
be the displacement endpoints from
[#8304](https://github.com/isogeny-labs/crypto/pull/8304).
The largest absolute error on the entire slice is

    max(−d₋(m), d₊(m)).

The winning tables are therefore exactly those of
[#8305](https://github.com/isogeny-labs/crypto/pull/8305).

* Below the unique switch μ the increase wins.
* At μ there are exactly two maximizing tables, with opposite
  displacements at 66. Here .004a<μ<.57a.
* Above μ the decrease wins. At m* the two endpoint
  descriptions coincide and there is a single maximizing table.

The winners have the original support at zero mass and add
exactly 24 and 35 for positive mass. They bind the original
nine distinct tests. For a=0 there is just the minimizing
table and all errors tie at zero.

## The quantitative comparison

Write Q⁰(m) for the unforced table on this slice from #8304,
B₀(m) for its budget, g=M+a−B₀(m) for the remaining budget
and R for the magnitude of its displacement at 66. Then

    R ≥ 2.05m,
    −d₋(m) ≥ R + .69√g,
    |error at any other cell of any competitor| ≤ R − .06m + .67√g.

Thus the margin is at least **.06m + .02√g**. The first term
keeps the comparison strict when the two endpoints meet.
The second works at zero mass. The proof centers the quadratic
comparison at Q⁰(m) so its right side scales with g.

## Setting and prior estimates

We use the base optimizer and residual conventions of [#8299](https://github.com/isogeny-labs/crypto/pull/8299).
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

Use the analytic family from #8304 with r=m, only the pair
24,35 added, G=0, circle=B and F_x=λ e₆₆. Its share b is
the unique interior zero of φ=k′(b), where

    k(v)=v F_o24+(1−v) F_o35+v² F_t24+(1−v)² F_t35.

Differentiate in v holding the coefficients fixed.
The force λ is zero at Q⁰(m). We use |λ|≤3.55h, m≤4h²,
1.2<D<1.3 and the displacement d at 66. For the family with
the share optimized, D δB=λ δd+k(b) δm. For independent b
the extra term is mφ δb. For fixed m, d increases with λ.
The first 28 variables mean x and the eight positive prices.
They move by at most 9m from the original minimum on the
unforced path by #8304. The normalization prices are fixed by
stationarity at 00 and 44 and do not affect K.

We use the competitor localization and integral comparison of
[#8303](https://github.com/isogeny-labs/crypto/pull/8303).
In particular, let σ be the first eight slacks at M+a and
S their sum weighted by the center prices. Then σ_i≤620a,
the positive prices exceed .008, their sum is below two, and
S<.000013. The omitted mass is below 4a. All estimates below
are uniform, including the reduced chart at ε=0.

## Radial separation at the center

At fixed share, the derivative in m at the chosen unforced
point solves

    K (x_m,p_m) = −J_m − f k(b)/D,

where J_m and f are partial derivatives of (F_x,G) in mass
and budget. The replay encloses this solve throughout the
center box of radius .0036h on the first 28 coordinates.
This radius suffices since 9·4h²=.0036h. Write w for the
negative of this velocity. Both independent constructions
of the right side give

    w₆₆>2.15,     w₆₆−|w_i|>.26 for i≠66,     ‖w_first 28‖<8.

Here and below cell subscripts refer to the retained order.
Importantly the difference is tested within each scale slab
before taking uniform bounds.

The coefficient contribution to the derivative of φ is bounded
by 900 per unit change in x, the positive prices, B, o and t
in infinity norm. The verifier evaluates the derivative of

    raw_grad₂₄−raw_grad₃₅ + 2b charge₂₄ − 2(1−b) charge₃₅

with b in the center share interval. The raw gradients are in
o without normalization prices and the charges are in t.
The normalization terms cancel. This estimate is checked also
on the larger chord box below with the share frozen at its
center value. For the independent-share m derivative the
input speed is bounded by 8, since B_m=k/D<.45 and physical
o,t speeds are at most one. The total φ_b along the
independent-share family exceeds 9 by #8304. Thus optimizing
the share gives |b′(m)|<800. Each retained velocity changes
by at most 3100m·800≤.0992 using the share velocity estimate
of #8304. The 66 velocity stays below −2.05 and its magnitude
exceeds every other retained speed by more than .06.

Integrating from zero proves R≥2.05m and bounds each other
retained center error by R−.06m. Every omitted entry of
every competitor is at most m, already sufficient for those
cells.

### A lower bound for the negative endpoint

The force calculation below sharpens s=d_λ to s>.20 after
share optimization. Hence |λ|≤|d−d(0,m)|/.20. At fixed mass
the budget derivative in d is λ/D. Integration down to the
negative endpoint gives

    g ≤ (d₋(m)−d(0,m))²/(2·1.2·.20).

Since d(0,m)=−R and d₋(m)≤d(0,m), this proves the second
quantitative bound. We need only this one endpoint to exclude
other cells, even when the positive endpoint is the winner.

## Comparing every competitor at fixed mass

Freeze the prices and budget of Q⁰(m). Change retained
variables first, then omitted inputs, then budget. Write
Δx for the retained change and X₀=‖Δx‖. The competitor has
singleton mass l and pair mass r=m−l with absolute share
change j, taken as zero if r=0. The changes of the physical
o,t inputs are bounded by 2(l+rj).

### The retained chord

Let Ā be the uniform average of A on the retained chord and
Ĥ the average of H with density 2(1−t) from the center.
Write the inverse of the bordered matrix as

    [ P W ]
    [ Wᵀ T ].

The replay repeats the two-endpoint integration of #8303.
Here the first endpoint uses .0036h for each of the first
28 variables. The second uses the individual competitor caps
from the four energy passes for x and keeps the center prices.
The verifier checks the following bounds with row norms
taken as absolute row sums.

| rows | upper bound on P_ii | upper bound on ‖W_i‖₁ |
|---|---:|---:|
| other than 66 | .165 | 1.1 |
| 66 | .24 | 2.4 |

Also |W_ki|≤6p_i on the eight test columns. The first eight
rows of T have norm below 5, the last two below 30.
The averaged Hessian is positive on ker Ā by continuation
from the base as in #8303.

Put y=ĀΔx=−σ+e, padding σ by two zeros. The test derivatives
under omission changes have norm below 80, so

    ‖e‖ ≤ d₀ = g+160(l+rj).

The two normalizations have |e_i|≤d₀/40 since their changes
are at most twice the singleton mass each. With z=Δx−Wy and
E=zᵀĤz/2, the bordered identities give

    ΔF_ret = E − yᵀTy/2,    |z_i|² ≤ 2P_ii E.

Indeed ĀW=I, ĤW=−ĀᵀT, and P is the inverse quadratic form
on the kernel, so the coordinate inequality follows by Cauchy.
The linear term vanishes because the center is unforced.
Using the T row bounds and price lower bound gives

    |yᵀTy|/2 ≤ (5/.008)(310a+d₀)S + 21d₀²
              ≤ .02S + .001g + .044(l+rj²).

For the last step use d₀≤h²+160m, g≤h² and
(l+rj)²≤m(l+rj²), so d₀²≤2g²+51200m(l+rj²).

### The omitted inputs

Exchange l units of pair mass for singletons at the old share.
As in #8304 the singleton derivative exceeds .75 and the
pair derivative at that share is below .58 even with frozen
normalization prices. Hence this costs at least .17l.

The first derivative in the remaining share is bounded at
the old share by 900r(X₀+2l), using cancellation at Q⁰(m)
and the larger-box coefficient estimate above. The second
derivative along the share segment is at least 9r by #8303
(the polynomial part exceeds 10r and the correction is at
most 10400r²). Taylor's inequality and Young's inequality
give a cost at least

    3rj² − 270000r(X₀²+4l²) ≥ 3rj² − .011X₀² − .001l.

At budget M+a the competitor has F≤−S. The budget change
costs at most 1.3g in absolute value since D<1.3. Combining
all three steps yields

    C = E + .97S + .12l + 2.95rj² ≤ 1.301g + .011X₀².       (1)

### Closing the coordinate bounds

For a coordinate with bounds P_ii≤p and ‖W_i‖₁≤w, use

    |Δx_i| ≤ √(2pE) + 6S + w[g+160(l+rj)].

Weighted Cauchy and the preceding bounds give

    |Δx_i| ≤ √(L C) + wg,
    L = 2p + 36·.000013/.97 + (160w)²·4h²/.12.

For all coordinates L<.53. Squaring with weights 1.01 and
101 gives X₀²≤.54C+.00001g. Substitution in (1) yields
C≤1.31g. For coordinates other than 66 we have L<.341,
so |Δx_i|≤.67√g. This proves the final quantitative bound
by addition of the center errors. All inequalities still
apply at g=0 without a division by the remaining budget.

## Native verification

Run `sh replay.sh` with GCC and OpenMP on x86-64 Linux and
`python3 bounds.py` for a separate rational check of the
scalar implications. The interval replay joins 7,000 slabs,
uses upward rounding with exception checks and enables
signed-overflow sanitization. It repeats the base and energy
calculations and checks four finite displacements against
ordered evaluations. Three inverse checks follow on each slab.

1. Stage 0 verifies the averaged chord estimates and the
   angular coefficient derivative bound.
2. Stage 1 restricts both endpoints to the center box. The
   unordered radial derivative and its separate budget term
   are checked against a calculation using ordered cells
   and a mixed derivative with the budget motion included.
   Both right sides must independently prove the same radial
   separation after solving.
3. Stage 2 uses the entire force family box of #8304. It
   repeats the preconditioned force-velocity refinement from
   #8305, including symmetry of the third derivative and the
   improvement from |b_λ|<180 to |b_λ|<3. The second solve
   checks s>.20 directly. The sign classification itself
   is invoked from #8305.
