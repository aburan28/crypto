# Rare labels and stability through excess 5.29·10⁻¹⁰

For the two-percent punctured-cube chart of
[#8299](https://github.com/isogeny-labs/crypto/pull/8299), take
0 ≤ ε ≤ .01 and **0 < a ≤ 5.29·10⁻¹⁰** above the minimum budget M.
This includes the excess 4·10⁻¹⁰ where the previous initial
power test failed.

* The two signed extrema at 66 each have a unique table on the
  original support. With C from [#8292](https://github.com/isogeny-labs/crypto/pull/8292),
  their displacements satisfy .02a < d± ∓ C√a < .5a.
  The increase at 66 is the unique largest absolute error.
* Maximum omitted unordered mass has a unique table adding
  exactly 24 and 35. Its conditional share on 24 is interior.
  All three tables bind exactly the original nine distinct tests.
* Every competitor has entry error below .89√a at 66 and
  .70√a elsewhere. For omitted mass m and weighted slack S
  at base prices, .05m+.25S ≤ 1.31a.

The new estimates describe the two retained cells sharing the
small horizontal label (−1,1,0). All numbers in this table
multiply √a. Relative changes use the optimizer as reference.

| cell | preliminary absolute chart error | absolute cost error | relative change in heavy q/D | relative change in cost per chart entry after removing omissions |
|---|---:|---:|---:|---:|
| 12 | 1.2 | 25 | 27 | 100 |
| 56 | 1.3 | 80 | 110 | 185 |

The relative chart label-mass error is below 620√a for this
label. These preliminary bounds apply **before** the final
energy localization. At ε=0 the light cell contributes zero
to the horizontal denominator. Its heavy q/D is still defined
by the reduced formula, without dividing by ε.

The target 10⁻⁸ is open. At excess 1.6·10⁻⁹ a local inverse
estimate on the first scale slab has an upper endpoint above
one. This limits the proof and does not establish a transition.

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
unless indicated. Put h=23·10⁻⁶ and u=√a≤h.

## Retaining each square separately

In this section use the heavy coordinates of
[#8290](https://github.com/isogeny-labs/crypto/pull/8290).
Set T=ε/(1+εy), replace X by X/(1+εy) in q, and leave Y,Z
alone. Use marginals of the resulting blocks with T on the
upper right. Write d for the change in T and s for maximum
relative heavy marginal change. Denote the heavy label mass
by L and a base value by a star. Cost is unchanged, with
factor 1+T in place of N and T in place of ε in label sums.

By #8290, m≤16a, s≤35u, and every chart entry differs by
at most 19u+22000a<20u. Therefore |d|≤.025u from the twelve
entries of Y. Retained cells and labels are positive. Use
the moving dual direct and denominator coefficients P,J
(called H,J in #8290). Write w, R, C₀ for its square weight,
cost target and positive cost-square coefficient. With Λ
the sum of discarded nonnegative squares, #8290 gives

    .00256 s² + Λ ≤ 3.1a,
    W + C₀(z−R)² ≤ Λ,     W = JL(Pq/(2JL)−1)².

The first inequality minimizes .004s²−7.2s|d|+9000d² over
|d|. The second identity expands using w=Mᵢʰ Mⱼʰ/[4(1+T)J]
with heavy marginals Mᵢʰ,Mⱼʰ. The replay repeats the dual
curvature calculation with its full .036 marginal radius,
including the vertex tests. The following are changes to the
entry recovery in #8290.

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

    Z=35l+1225h t₂+.025t₃+√(3.1/den).

Use min(2.01,z*+hZ) for the cost in the bound on
E=4wz+α²/C₀. Since (q−αz)²=4wzW, Cauchy gives
|q−αR|≤√(EΛ). Applying Cauchy again to the shared budget,

    |q−q*|/u ≤ √[3.1(E+b₁²/.00256)] + 1225h b₂ + .025b₃.

On X multiply this coefficient by 1.01 and add 2.4 q*
to convert to the chart. Take the smaller of the resulting
bound and 20. These radii are used componentwise in the
physical copies of the linear forms from #8299.

### From W to the label ratio

Summing the entry radii by label gives a chart denominator
relative error ≤ ℓu. Horizontally the base chart mass is
L*/(1−T*y*) with T* the base scale. The numerator of this
error bound uses the base weights 1,T* inflated by 1.01
to cover 1,ε. Upward no conversion is needed. Therefore

    L/L* ≥ (1−ℓh)/(1+2.4h).

Let j₁,p₁,g₁ bound the relative mass-direction slopes of J,
of P and of their difference in relative units. These are
peak[30+k], maxH and gap in the replay. J is independent of
the subsequent scale move. Let p₂ bound the relative P change
from that move per u. It is .025 times the absolute scale
coefficient divided by P*, including the quadratic scale term.
The coefficients are obtained by differentiating the dual
matching equation, exactly as in the scale step of #8290.

Since P*q*=2J*L*, the first square implies

    |Pq/(2JL)−1| ≤ σu,
    σ²=3.1(1+2.4h)/[J*L*(1−ℓh)(1−35h j₁)].

Dividing by the base identity gives the relative error in q/L
bounded by γu, where

    γ=[35g₁+p₂+σ(1+35h j₁)]/[1−h(35p₁+p₂)].

The replay checks the two rare-cell bounds in the table and
ℓ<2000, γ<3000 on every retained cell. This division is only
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

    δ = [(1+γh)(1+.025h)(1+2.4h)(1+4000h²)/(1−35h)² − 1]/h.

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
displacement to Uv. With Q representing twice the priced
remainder and V representing ΔG in that frame, the replay
bounds the absolute entries of I−Q−VᵀWV by a nonnegative
matrix E, where W now denotes the diagonal penalty. It checks
‖E¹⁸‖<δ₀¹⁸. Symmetry gives the following finite inequality
at base prices and budget with omissions still zero.

    (1−δ₀)‖v‖₂²/2 ≤ ΔF + ΔGᵀWΔG/2.

| input radius in units of h | weight scale | δ₀ | max squared frame row norm | except 66 |
|---:|---:|---:|---:|---:|
| 20 | 850 | .40 | .34 | .19 |
| 1.6 | 7500 | .13 | .26 | .166 |
| 1 | 7500 | .10 | .26 | .166 |

The relative marginal bound 40h follows as in #8299 from
35h, the chart factor and removal of omissions. All input
radii are intersected with the individual entry bounds.
The weight proposal scales each positive test price by
the reciprocal absolute base gradient row sum. Normalization
weights are 100. The verifier checks total weight below 500
and W_ii σ_i≤p_i for the eight slacks σ_i at budget M+a.
It uses the test gradient bounds times the current input
radius plus 1281a, allowing for omission and budget changes.

The omitted radial derivatives are checked directly across
the 20h box with **base** normalization prices. These prices
are the negatives of the raw base derivatives at 00 and 44.
Each singleton costs more than .12 per unit, and so does
every pair split by minimizing its quadratic over the real
line. Also D<1.3 and the omission derivative of G has norm
below 80. As a result ΔF≤1.3a−S−.12m, where S=p·σ, and
ΔG=−σ+e with ‖e‖≤a+80m. Pad σ by two zeros. Then

    ΔGᵀWΔG/2 ≤ .75S + 750(a+80m)²
              ≤ .75S + .001a + .041m,

using a+80m≤1281a and a≤h² in one factor. This proves

    (1−δ₀)‖v‖₂²/2 + .25 S + .05m ≤ 1.31a.

After each pass, for each row i intersect its entry radius
coefficient with √(2.62‖U_i‖₂²/(1−δ₀)). The maxima justify
each next input radius and give the stated .89 and .70 bounds.
Omissions satisfy the latter directly by m≤16a.

## Local continuation and global comparison

Here are the revised details needed to apply the analytic
argument of #8299 outside its certified interval. Use local
radii h for x, 5h for the first eight prices, 16h² for B and
[0,16h²] for o,t. Retained cells are positive, chart bounds
and inactive tests have strict slack. Prices exceed .008 and
1.2<D<1.3. The replay checks the same directional bounds as
#8299 for D (40), the two raw gradient pivots (900), omission
derivatives (1300), F_x and G under omission changes (300,80)
and F_x under budget change (5).

For the local radial derivatives cancel the raw 00 and 44
pivots by choosing normalization prices temporarily. Singleton
derivatives exceed .8. The pair polynomial

    k(v)=F_o24 v+F_o35(1−v)+F_t24 v²+F_t35(1−v)²

has leading coefficient in (5,7), minimizer in (.55,.58)
and minimum in (.42,.52). Its coefficients are frozen when
evaluating the polynomial.

Use the same two-endpoint integral estimate as #8299 for
the bordered matrix K. The Hessian is averaged with weight
2(1−s) and the active gradients uniformly. Thus the two
endpoint displacements have respective coefficients 2/3,1/3
for Hessian derivative intervals and 1/2,1/2 for gradient
derivative intervals. Multiply by the point preconditioner R
before applying each displacement. For the entrywise absolute
residual bound E we check ‖E²⁸‖<.5 and the sum of norms of
powers zero through 27 below 100. This gives inverse norm
below 200 for the preconditioned matrix. The 64 interval
iterations check inverse norm below 30 for point and averaged
K, and below 5 on its first twenty rows. All retained inverse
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
The travel bounds .27·3.6h and 1.3·3.6h stay inside the box.
The end budgets exceed M+h² since .21·3.6²/(2·1.3)>1.

After four whole-path passes the replay estimates the drift
separately on the two halves. Each half has six force panels
of width .6h. The path from zero to each panel is covered by
the corresponding half-path bounds. The ordered series check
of #8299 gives, with q=(s+β(f·v+β F_BB))/(2D),

    1.6 < B_dd/2 = q/s² < 1.9,
    −2 < B_ddd/6 = (F[3]+p'·G[2])/(Ds³) < −.2.

Brackets denote Taylor coefficients on the straight retained
increment x' t and budget change βt+qt². The omitted second
x correction y has Ay=−G[2] and y₆₆=0, so its contribution
to the cubic is (e₆₆−Aᵀp')·y=p'·G[2]. The ordered quadratic
is checked against stationarity independently. The bounds
give .72√a<|d|<.8√a and a=C⁻²d²−θd³ with .2<θ<2.
Factoring the difference of squares proves the stated shifts.

### Omitted mass branch

With λ=0 and only the pair admitted, continue in r through
4h² for every b in [.54,.59]. Regularity follows from K and D.
The priced equations give B_r=k(b)/D and B_b=r k'(b)/D,
so .32<B_r<.45 and |B_b|<.5r. The K solves have right sides
of norm at most 300+5·.45 and r(600+5·.5). The resulting
velocities are below 10000 and 20000r. Since 10000·4h²<h,
the local region covers the whole rectangle.

For φ=k'(b) along this family normalization prices cancel.
The four coefficient weights have absolute sum four. Thus
|φ_r|≤5200·10000 and φ_b≥10−5200·20000r>9. The opposite
endpoint signs give a unique analytic zero b(r), with budget
derivative k(b)/D. Each required budget occurs once, r<4a.

### Comparing arbitrary competitors

Freeze candidate prices and budget. Put X₀=‖Δx‖ and use S
for slack at those prices. Bound the independent o,t change
by m₀=m in the entry case. For leakage let r*,b* denote
the candidate and r,b the competitor pair with singleton
mass l. Set U=|r−r*|+l, j=|b−b*|, m₀=U+2rj≤64h².

For the averaged inverse [P W; Wᵀ T], the replay uses the
slack bounds w_i of #8299 (twice the retained radius times
the gradient row bound plus 6000h²). It verifies S<.003,
Σ_{j<8}|T_ij|w_j<.3p_i and |W_ki|<6p_i on the first eight
indices. For g=ĀΔx=−σ+e, ‖e‖≤80m₀, this gives

    |gᵀTg|/2 ≤ .15 S + 3750‖e‖S + 150‖e‖².

The tangent component z=Δx−Wg satisfies ‖z‖²≤.33 zᵀĤz.
By the block identities of #8299 the retained quadratic cost
is zᵀĤz/2−gᵀTg/2. Since
X₀²≤3‖z‖²+108 S²+75‖e‖² and ‖e‖≤5120h², it is at least

    .2 X₀² − .24 S − 1.1·10⁶ m₀².

The competitor has F≤−S and the candidate F=0. The frozen
normalization pivots differ from the pointwise choices by
at most 900·2h=.0414. For entries the omission cost exceeds
.37m for m>0, forcing λΔx₆₆<0 unless the tables agree.
Other cells have already been excluded by localization.

For leakage assume r+l≥r*. First move to pair mass r at b*
and add the singletons at the competitor retained point.
The pair derivative at that share lies between .37 and .58,
and singleton derivatives exceed .71. Thus the cost is at
least .06U even if r decreases. The remaining share change
costs at least

    2rj² − 6.76·10⁶ r(X₀²+U²).

Indeed the first derivative at b* is bounded by
5200r(X₀+U) in modulus and the second exceeds 9r when r>0.
Apply Young's inequality. Using m₀²≤2U²+8r²j², r≤16h²
and U≤32h², the losses on X₀², U and rj² are respectively
below .058, .038 and .075. This forces X₀=U=S=rj²=0.

## Reproduction and limits

Run `sh replay.sh` here with GCC and OpenMP on x86-64 Linux.
The signed-overflow build checks check.txt. It includes the
7,000-slab base continuation, the moving dual calculations
from #8290 and the finite energy and ordered checks of #8299.
Each worker verifies upward SSE rounding and exception flags.
Square-root proposals in rootUp are verified by squaring their
interval lower bounds. The frame proposals are validated by
the energy test. On four signed finite displacements the
ordered evaluation checks all residual differences and the
priced remainder to 10⁻¹⁰ without assuming stationarity.

The first-slab diagnostic uses h=4·10⁻⁵ in the local inverse
test only. Its computed power upper endpoint exceeds one.
That observation neither excludes other certificates nor
proves a change of optimizer.
