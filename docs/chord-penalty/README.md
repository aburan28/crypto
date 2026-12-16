# A square completion for the punctured cube through excess 10⁻⁸

For the two-percent punctured-cube chart of
[#8302](https://github.com/isogeny-labs/crypto/pull/8302),
uniformly for **0 ≤ ε ≤ .01 and 0 < a ≤ 10⁻⁸** above
the minimum budget M, the following conclusions hold.

* Both signed extrema at 66 are unique on the entire chart.
  Their supports are the original twenty cells listed below.
  With C from [#8292](https://github.com/isogeny-labs/crypto/pull/8292),
  the displacements satisfy .01a < d± ∓ C√a < 1.2a.
  The unique largest absolute error is the increase at 66.
* The unique maximizer of omitted unordered mass adds exactly
  24 and 35 to that support. All three tables bind exactly
  the original nine distinct tests.
* Every passing table has omitted mass below 4a and entry
  errors below .86√a at 66 and .69√a elsewhere.

This reaches the target of #8302. On the same first scale
slab the direct penalty estimate still fails. We complete a
square before interval evaluation so that only the nonlinear
part of the penalty needs a variable matrix bound. We also
control the omission path in its actual radial direction and
integrate the signed trajectories in segments.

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

## Retaining each square separately

In this section use the heavy coordinates of
[#8290](https://github.com/isogeny-labs/crypto/pull/8290).
Set T=ε/(1+εy), replace X by X/(1+εy) in q, and leave Y,Z
alone. Use marginals of the resulting blocks with T on the
upper right. Write d for the change in T and s for maximum
relative heavy marginal change. Denote the heavy label mass
by L and a base value by a star. Cost is unchanged, with
factor 1+T in place of N and T in place of ε in label sums.

Write m for the total omitted mass counted once per unordered
cell. By #8290, m≤16a, s≤35u, and every chart entry differs by
at most 19u+22000a<22u. Therefore |d|≤.027u from the twelve
entries of Y. Retained cells and labels are positive. Use
the moving dual direct and denominator coefficients P,J
(called H,J in #8290). Write w, R, C₀ for its square weight,
cost target and positive cost-square coefficient. With Λ
the sum of discarded nonnegative squares, #8290 gives

    .00256 s² + Λ ≤ 3.1a,
    W + C₀(z−R)² ≤ Λ,     W = JL(Pq/(2JL)−1)².

The first inequality follows by minimizing .004s²−7.2s|d|+9000d² over
|d|. The square identity expands using w=Mᵢʰ Mⱼʰ/[4(1+T)J]
with heavy marginals Mᵢʰ,Mⱼʰ. The replay repeats the dual
curvature calculation with its full .036 marginal radius,
including the vertex tests. We recall the individual
entry recovery from #8301 for reproducibility.

### From the cost square to individual entry radii

For each retained cell take the verified linear, quadratic
and scale bounds for the target and the product αR, α=2wP.

    |R−z*| ≤ l s + t₂ s² + t₃ |d|,
    |αR−q*| ≤ b₁ s + b₂ s² + b₃ |d|.

These come from the same vertex and remainder formulas for
each cell, including loops. In curvature, l is dmax, t₂ is
R2 and t₃ is the absolute scale numerator bound divided by
twice den, the certified lower bound on C₀. For the second
line use vertex(direct), qtail and shift.

It follows that |z−z*| ≤ Z u with

    Z=35l+1225h t₂+.027t₃+√(3.1/den).

Use min(2.01,z*+hZ) for the cost in the bound on
E=4wz+α²/C₀. Since (q−αz)²=4wzW, Cauchy gives
|q−αR|≤√(EΛ). Applying Cauchy again to the shared budget,

    |q−q*|/u ≤ √[3.1(E+b₁²/.00256)] + 1225h b₂ + .027b₃.

On X multiply this coefficient by 1.01 and add 2.64 q*
to convert to the chart. Take the smaller of the resulting
bound and 22. These radii are used componentwise in the
physical copies of the linear forms from #8299.

### From W to the label ratio

Summing the entry radii by label gives a chart denominator
relative error ≤ ℓu. Horizontally the base chart mass is
L*/(1−T*y*) with T* the base scale. The numerator of this
error bound uses the base weights 1,T* inflated by 1.01
to cover 1,ε. Upward no conversion is needed. Therefore

    L/L* ≥ (1−ℓh)/(1+2.64h).

Let j₁,p₁,g₁ bound the relative mass-direction slopes of J,
of P and of their difference in relative units. These are
peak[30+k], maxH and gap in the replay. J is independent of
the subsequent scale move. Let p₂ bound the relative P change
from that move per u. It is .027 times the absolute scale
coefficient divided by P*, including the quadratic scale term.
The coefficients are obtained by differentiating the dual
matching equation, exactly as in the scale step of #8290.

Since P*q*=2J*L*, the first square implies

    |Pq/(2JL)−1| ≤ σu,
    σ²=3.1(1+2.64h)/[J*L*(1−ℓh)(1−35h j₁)].

Dividing by the base identity gives the relative error in q/L
bounded by γu, where

    γ=[35g₁+p₂+σ(1+35h j₁)]/[1−h(35p₁+p₂)].

The replay checks ℓ<2000 and γ<3000 on every retained cell.
This division is only
used on retained labels with positive lower bounds.

Now consider the retained chord with omissions removed. In
#8299 notation let x₀ denote a relative entry increment and
J₀=1+g the ratio of the new marginal product times label mass
divided by N to its base value. Then

    x₀−g = J₀[(1+x₀)/J₀−1].

The bracket is the relative change in cost per chart entry.
For the physical table use the heavy expression for z/q, the
ratio estimate above, two marginal factors and, on X, the
extra chart conversion. Removing omissions leaves retained
label masses unchanged. It changes each marginal by at most
16a and N by at most 16εa. Since retained marginals exceed
.01, the ratio of new to old cost per entry differs from one
by at most 4000a. Consequently an absolute bound on the
bracket is δu with

    δ = [(1+γh)(1+.027h)(1+2.64h)(1+4000h²)/(1−35h)² − 1]/h.

The power series with positive coefficients bounds both
signs and is largest after division by u at u=h. The verifier
intersects the original bound on |x₀−g| with J₀δh. In the
circle energy it also bounds the absolute change of each
retained cost by (Z+10000h)h since z≤2.01. The direct
finite-displacement tests bypass these feasible-table bounds.

## Energy iteration and localization

Use the exact chord identity and notation of #8299. In brief,
for a cell with relative marginal changes s₁,s₂, label change
l and total change n, set g₀=s₁+s₂+l−n. Its cost change is

    Δz = z* [2x₀−g₀+(x₀−g)²/J₀
              − (s₁s₂(1+l)+(s₁+s₂)l−n g₀)/(1+n)].

The ordered circle terms use the same exact reciprocal
remainder as #8299. A proposed frame U transforms the retained
displacement to Uv.

### A penalty estimate with no mixed interval products

Write twice the priced remainder as vᵀQv, put V=G_x U at
the base, and use the finite representation ΔG=(V+L)v.
To form L sum the cost terms after 2x₀−g₀ in the identity
above over each active test. In each square keep one copy
of x₀−g as a linear form with endpoint-dependent coefficients
and bound the other as a scalar. The last two rows vanish.
The verifier checks this decomposition independently against
ordered evaluations on four finite displacements.

For any nonnegative diagonal W one has

    2(V+L)ᵀW(V+L) = VᵀWV − 2LᵀWL + (V+2L)ᵀW(V+2L).

Thus the potentially large mixed products need no interval
bounds. For each chord the last term is positive semidefinite.
The cost of dropping it is doubling the penalty paid on actual
residuals. The argument uses the same L in both factors even
though the interval product enclosing LᵀWL may forget that
dependence.

The replay bounds the entries of |I−Q−VᵀWV+2LᵀWL| by E
and verifies ‖E¹⁸‖<δ₀¹⁸. Every eigenvalue of the enclosed
symmetric error has modulus below δ₀ by domination of its
eighteenth power. This also certifies the proposed frame is
invertible, since any vector in its kernel annihilates the
transformed forms. At base prices and budget with omissions
removed we obtain

    (1−δ₀)‖v‖₂²/2 ≤ ΔF + ΔGᵀWΔG.

| pass | weight scale | δ₀ | max squared frame row norm | except 66 |
|---:|---:|---:|---:|---:|
| 1 | 850 | .70 | .34 | .19 |
| 2 | 7500 | .21 | .26 | .166 |
| 3 | 7500 | .09 | .26 | .166 |
| 4 | 7500 | .07 | .26 | .166 |

Use individual entry radii throughout. Relative marginal
changes are bounded by 44h from the heavy radius 35h,
the X conversion (at most 2.64h relatively) and removal of
at most 16h² per marginal of base size above .01. The
weight proposal multiplies each positive test price by the
scale divided by its absolute base gradient row sum. Total
test weight is below 18 on the first pass and 160 thereafter.
Each normalization has weight 100.

We need a bound on the eight test slacks σ at M+a. In the
upper estimate for Ψ in [#8290](https://github.com/isogeny-labs/crypto/pull/8290),
keep the terms −pᵐ·σ at the moving prices, since each test
residual at M equals a minus its slack. The circle estimate
is unchanged. Thus 0≤Ψ≤3.1a−pᵐ·σ. The vertex slope check
at s≤35h gives pᵐ_i>.005. Hence σ_i≤620a and 2W_ii σ_i≤.25p_i
at base prices p_i>.008.

In each input box we freeze base normalization prices using
the negative raw gradients at 00 and 44. Direct minimization
of the radial cost over each singleton and all real pair splits
gives a lower bound η=.30 on pass one and .45 thereafter.
For the pair we evaluate the quadratic at .565 and subtract
its squared derivative there divided by four times its leading
coefficient. This avoids subtracting large interval terms.
The replay also checks D<1.3 and bounds the eight active test
derivatives under omission changes by 80. As in #8301,

    ΔF ≤ 1.3a−S−ηm,    S=p·σ,
    ΔG = −σ+e,    |e_i|≤a+80m on tests, ≤2m on normalizations.

Pad σ by two zeros. If m≤Ra and the total test weight
is bounded by T, then by (x+y)²≤2x²+2y²,

    ΔGᵀWΔG ≤ .25S + 2T(1+80R)a(a+80m) + 1600Ra·m.

For (R,T)=(16,18) the last two terms are below .001a+.038m.
Thus .262m≤1.301a, giving m<5a. On the remaining passes
use (5,160), giving at most .002a+.104m. Hence .346m≤1.302a
and m<4a. On all passes the right side of the energy bound
is at most 1.31a.
Intersect each entry coefficient with √(2.62‖U_i‖₂²/(1−δ₀))
after each pass. The last pass gives the claimed bounds.

## Local continuation and global comparison

Let R be the numerical inverse proposal at the slab center
of the interval matrix K and v₀=R(e₆₆,0). For the first 28
coordinates (retained cells and eight positive prices) put

    c_i=max(.26,3.6(|v₀ᵢ|+.01)),    b_i=max(c_i,final competitor cap_i).

Use zero competitor caps for prices. The candidate travels
within c_i h by the continuation arguments below. The enclosing
box uses b_i h, below h for cells and 5h for prices. It also
allows budget movement 16h² and o,t in [0,16h²]. The last
two prices have no effect on K or these derivative bounds.
Retained cells are positive, chart bounds
and inactive tests have strict slack. Prices exceed .008 and
1.2<D<1.3. The replay checks the same directional bounds as
[#8299](https://github.com/isogeny-labs/crypto/pull/8299) for D (40), the two raw gradient pivots (900), omission
derivatives (1300), F_x and G under omission changes (300,80)
and F_x under budget change (5).

For the local radial derivatives cancel the raw 00 and 44
pivots by choosing normalization prices temporarily. Singleton
derivatives exceed .8. The pair polynomial

    k(v)=F_o24 v+F_o35(1−v)+F_t24 v²+F_t35(1−v)²

has leading coefficient in (5,7), minimizer in (.55,.58)
and minimum in (.42,.52). Its coefficients are frozen when
evaluating the polynomial.

### Comparison with distinct endpoint bounds

Consider a retained chord at fixed candidate prices, omissions
and budget. Average H with density 2(1−s) and A uniformly,
starting at the candidate. Anchor at base x and prices with
the same omissions and budget. Let V_i,W_i enclose the
derivatives in coordinate i of the Hessian and off-diagonal
blocks respectively, embedded in K and left multiplied by R.
The absolute contribution to the preconditioned change for
each retained coordinate is bounded entrywise by

    h c_i |2V_i/3 + W_i/2| + h b_i |V_i/3 + W_i/2|.

Indeed integrate the derivative on straight rays from the
anchor to points of the chord. The two displacement factors
are (1−s) and s. Their integrals against the two densities
give the displayed weights, with each derivative evaluated
inside the enclosing box. For prices the displacement is
shared and contributes only h c_i |V_i|. Constant chords
cover candidate point solves. Scaling the displacements and
the independent omission and budget perturbations to zero
keeps these bounds and connects each matrix to the base.

For the entrywise absolute residual bound E we check ‖E²⁸‖<.5 and the sum of norms of
powers zero through 27 below 100. This gives inverse norm
below 200 for the preconditioned matrix. The 64 interval
iterations check inverse norm below 30 for point and averaged
K, and below 5 on its first 28 rows. All retained inverse
diagonals are below .33. Positive definiteness on the kernel
persists by nonsingularity and continuity from the base.

### Signed branches

With no omissions solve G=0, circle=B and F_x=λ e₆₆. Write
v=(x',p'), s=d', β=B' for derivatives in λ, d now denoting
66 displacement. With f=(F_xB,G_B) the equations are

    K v=(e₆₆,0)−β f,        β=λs/D.

Take |λ|≤3.6h. The feedback modulus is bounded by
3.6h·30·4/1.2<1 since ‖f‖<4. As in #8299 the scale and force
variation of the residual of v₀=R(e₆₆,0) is enclosed by
integrating derivatives from the center of the base slab and
then along the force branch.

A useful extra cancellation comes from symmetry. At fixed B,
K is the Hessian in (x,p) of F. For its derivative in those
variables, K'[v]v₀=K'[v₀]v. Thus the preconditioned force
drift applied to the proposal is evaluated as

    R K'[v₀]v₀ + (R K'[v₀])(v−v₀) + β R K_B v₀.

The last two normalization velocities contribute nothing to
the derivative. This keeps the small velocity correction
outside the matrix products. The first solve assumes the
first 28 velocities within .01 of the proposal and |β|≤2h.
The strict inclusion check gives ‖x'‖<.27, ‖v‖<1.3 and
.21<s<.24. Consequently |β|<2h. The bootstrap starts at
zero with zero force displacement and closes by continuity.
Integrating the .01 velocity enclosure gives exactly the
componentwise travel bounds c_i h. The bound on β allows
budget travel at most 7.2h².
The end budgets exceed M+h² since .21·3.6²/(2·1.3)>1.

After four whole-path passes the replay estimates the drift
separately on the two halves. Each half has six segments
of width .6h, each split into four force panels of width .15h.
Let D_i enclose the full preconditioned force drift integrand
on segment i, including the velocity correction there.
For a point a fraction t through segment j the average drift
is enclosed by

    (Σ_{i<j} D_i + t D_j)/(j+t).

This is in the interval hull of the two endpoint averages
for j>0. Use D₀ for the first segment. This argument also
applies in the negative direction, with the sign carried by
the force multiplying the average. No velocity is pulled
out of a variable integral.

The ordered series check
of #8299 gives, with q=(s+β(f·v+β F_BB))/(2D),

    1.6 < B_dd/2 = q/s² < 1.9,
    −5 < B_ddd/6 = (F[3]+p'·G[2])/(Ds³).

Brackets denote Taylor coefficients on the straight retained
increment x' t and budget change βt+qt². The omitted second
x correction y has Ay=−G[2] and y₆₆=0, so its contribution
to the cubic is (e₆₆−Aᵀp')·y=p'·G[2]. The ordered quadratic
is checked against stationarity independently. For each sign
let U_j be the running maximum of the cubic upper endpoints
through panel j, indexed from zero. Taylor's integral formula
weights B_ddd/6 by 3(1−t)² at displacement td. If panel j is
reached then t≥.21j/(.24·24) at its start by the slope bounds.
The integrated cubic is therefore bounded above by

    U₀ + Σ_{j=1}^{23} (U_j−U_{j−1})(1−.21j/(.24·24))³ < −.1.

This also covers endpoints inside any panel, since each
increment is nonnegative. Thus .72√a<|d|<.8√a by the quadratic
bounds and a=C⁻²d²−θd³ with .1<θ<5. Dividing θd³ by
C⁻²(d±C√a) with the matching sign proves the stated shifts.

### Omitted mass branch

With λ=0 and only the pair admitted, continue in r through
4h² for every b in [.54,.59]. Regularity follows from K and D.
The priced equations give B_r=k(b)/D and B_b=r k'(b)/D,
so .32<B_r<.45 and |B_b|<.5r. For the r solve use the physical
direction (b,1−b) in o and (b²,(1−b)²) in t. Mode 7 in
the verifier differentiates the full retained gradient in
that direction at fixed budget and prices. It gives a bound
of 100. The test derivatives are bounded by 80 and the
normalization derivatives by one. Thus the K solves have
right sides bounded by 100+5·.45 and r(600+5·.5). The first
28 inverse rows give velocity bounds 520 and 3100r there.
Since 520·4h²<.26h, the displacement bootstrap closes.
The remaining velocities are bounded by 10000 and 20000r by the
full inverse bound. The budget stays within 16h².

For φ=k'(b) along this family normalization prices cancel.
The four coefficient weights have absolute sum four. Only
the first 28 velocities contribute, along with budget and
omission changes. Thus
|φ_r|≤5200·10000 and φ_b≥10−5200·3100r>9. The opposite
endpoint signs give a unique analytic zero b(r), with budget
derivative k(b)/D. Each required budget occurs once, r<4a.

### Comparing arbitrary competitors

Freeze candidate prices and budget. Put X₀=‖Δx‖ and use S
for slack at those prices. Bound the independent o,t change
by m₀=m in the entry case. For leakage let r*,b* denote
the candidate and r,b the competitor pair with singleton
mass l. Set U=|r−r*|+l, j=|b−b*|, m₀=U+2rj≤16h².

For the averaged inverse [P W; Wᵀ T] the replay checks
|W_ki|<6p_i for each of the eight positive prices.
As before σ_i≤620a. The sum of candidate test prices is
below two by the base bound and the 5h price radius, so
S<.000013. Write g=ĀΔx=−σ+e. With d₀=80m₀ we have
‖e‖≤d₀ and the two normalization components are ≤d₀/40
in modulus. Using the row bounds 5 and 30 on the two
parts of T gives

    |gᵀTg|/2 ≤ (5/.008)(310a+d₀)S + (8·5+2·30/40)d₀²/2
              ≤ .02S + 21d₀².

For z=Δx−Wg the block identities of #8299 give
‖z‖²≤.33 zᵀĤz and retained quadratic cost zᵀĤz/2−gᵀTg/2.
Since X₀²≤2‖z‖²+144S²+100d₀² this cost is at least

    .4 X₀² − .03 S − 400000 m₀².

First change the retained point, then the omission coordinates.
The competitor has F≤−S and the candidate F=0. The frozen
normalization pivots differ from the pointwise choices by
at most 900·2h for 00 and 240·2h for 44 by the directional
checks. Singleton 03 exceeds 1.3 before the double pivot
correction. All corrected singleton derivatives exceed .75.
The corrected pair minimum exceeds .37. For signed candidates
m₀=m≤4a, so λΔx₆₆<0 unless the two tables agree.

For leakage assume r+l≥r*. Move to pair mass r at b* and
add the singletons at the competitor retained point.
The corrected pair derivative at b* is between .37 and .58
since the share differs from the frozen minimizer by at most
.03. Thus the cost is at least .08U even if r decreases.
The remaining share change costs at least

    2rj² − 6.76·10⁶ r(X₀²+U²).

Indeed the derivative at b* is bounded by 5200r(X₀+U)
using cancellation at the candidate. The second derivative
is at least 9r by the leading coefficient and the same
directional estimate (the correction is ≤10400r²).
Apply Young's inequality. With m₀²≤2U²+8r²j², r≤4h² and
U≤8h², losses on X₀², U and rj² are respectively below
.271, .065 and .129. Thus X₀=U=S=rj²=0, proving uniqueness.

## Reproduction and limits

Run `sh replay.sh` here with GCC and OpenMP on x86-64 Linux.
For a separate check of the scalar inequalities in this proof,
run `python3 bounds.py` using only the standard library.
The signed-overflow build checks check.txt. It includes the
7,000-slab base continuation, the moving dual calculations
from #8290 and the finite energy and ordered checks of #8299.
Each worker verifies upward SSE rounding and exception flags.
Square-root proposals in rootUp are verified by squaring their
interval lower bounds. The frame proposals are validated by
the energy test. On four signed finite displacements the
ordered evaluation checks all residual differences and the
priced remainder to 10⁻¹⁰ without assuming stationarity.

The first-slab diagnostic uses the same weight and frame
with the direct interval product of the residual chord rows.
Its power upper endpoint exceeds one. The square completion
passes on that slab and all others. The initial note records
the earlier idea of keeping the mixed terms. Completing the
square instead removes both mixed terms simultaneously. This comparison is about
certificate strength. The theorem makes no claim about the
first change of support beyond 10⁻⁸ or outside this chart.
