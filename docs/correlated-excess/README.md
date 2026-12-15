# Keeping cell displacements coupled in the punctured-cube comparison

For every scale 0 ≤ ε ≤ .01, including the reduced endpoint,
the three extremizer conclusions of
[#8295](https://github.com/isogeny-labs/crypto/pull/8295)
hold throughout **0 < a ≤ 9·10⁻¹²**. This multiplies the previous
certified excess range by 900. Here a is excess over the minimum
budget M, and C, L, b₀ are the leading coefficients from
[#8292](https://github.com/isogeny-labs/crypto/pull/8292).

* The two signed extrema d₊, d₋ of the displacement at 66 each
  have a unique table on the original support. Both satisfy
  .05a < d± ∓ C√a < .5a. The largest absolute entry error is
  uniquely the increase at 66.
* Maximum omitted unordered mass ρ has a unique table. It adds
  exactly 24 and 35. Its conditional share b at 24 satisfies

      |ρ−La| ≤ 6·10⁸ a²,      |b−b₀| ≤ 2.7·10⁷ a.

* All three branches bind the original nine distinct tests.
  They are analytic in √a for the entry problems and a for mass.

The new localization applies to **every passing table**. Write
m for its omitted unordered mass and S for its first eight test
slacks weighted with base prices. Then

    .34 m + .59 S ≤ 1.31 a,
    |ΔQ₆₆| < .92√a,      |ΔQ_ij| < .68√a elsewhere.

There is also a joint tangent energy inequality below. It makes
the coarse comparison region small enough to prove uniqueness
in a second, narrower region.

The wider target 10⁻⁸ remains open. At excess 10⁻¹⁰ the first
scale slab already gives a power bound above 100 where this
certificate needs less than one. This is a loss of interval
control, not evidence of a change of support.

## Conventions

We use the two-percent chart and base optimizer of #8295. The
symmetric nonnegative chart blocks X,Y,Yᵀ,Z split after site 3
on the three-bit vectors numbered 0 through 6. X sums to one,
as do Y and Z together. Rows of X and [Yᵀ Z] stay within two
percent relatively of the [#8280](https://github.com/isogeny-labs/crypto/pull/8280)
masses. Let N=1+ε(1+sum Y), and let M_i be row sums of [X εY]
and [Yᵀ Z]. On directed real bit differences w, let D_w sum X
plus εZ horizontally and Y upward, using reversal downward.
A cell costs N Q_ij²/(M_i M_j D_w). Zero cells cost zero. Zero
denominators require zero cells. At budget B all row and label
sums of costs z must be ≤ B, as must the circle

    Σ_i z_ii / (1−Σ_j z_ij²/(2B²)).

Write x in the retained order

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

As in #8295, omitted masses o and their label-canceled numerators
t are independent inputs to the smooth extension. In a physical
table t=o on 03,05,06,16,25,34. For 24,35 set o=r(b,1−b),
t=r(b²,(1−b)²). Omitted costs are N t_ij/(M_i M_j).

G consists of the row residuals except 5, the first two positive
axis residuals and the two normalization residuals, all left
minus right. Freeze the positive base circle price c. With p
including two signed normalization multipliers, put

    F=p·G+c(circle−B),    D=−F_B,    A=G_x,    H=F_xx,
    K=[ H Aᵀ ; A 0 ],     K⁻¹=[ P W ; Wᵀ T ].

The base satisfies G=0, circle=M and F_x=0. By #8292 A has
full row rank and H is positive definite on ker A there. We
use infinity norms and their induced matrix norms. Set h=3·10⁻⁶.

## Two comparison regions

1. At the base allow retained displacements up to 20h. This
   covers all competitors by the bound 19√a+22000a in
   [#8290](https://github.com/isogeny-labs/crypto/pull/8290).
   Use base prices. The averaged matrices below are needed only
   at B=M and zero omissions.
2. After localization use radius 1.1h for x and 8h for the
   first eight prices. All retained entries remain positive,
   chart inequalities and inactive tests strict. For this
   region the verifier allows independent matrix entries within
   their enclosures, respecting symmetry.

In both regions the scalar and gradient estimates allow B within
16h² of M and each o,t in [0,16h²]. The competitor bound m≤16a
is from #8290. First eight prices exceed .008 and 1.2<D<1.3.
The derivative of G in independent o,t has norm <80. We also
use these verified bounds from the chart routine, with each input
direction independently bounded by one and c fixed.

* D varies at rate <40. The raw 00,44 derivatives of F (before
  adding normalization multipliers) vary at rate <900. Each raw
  derivative in o,t varies at rate <1300. Varying only o,t gives
  rate <300 for F_x. The local budget derivative of F_x has
  norm <5.
* Temporarily choose the last two multipliers to cancel the
  raw 00,44 derivatives at the evaluation point. The singleton
  derivatives F_o+F_t exceed .8. Form the polynomial

      k(u)=F_o24 u+F_o35(1−u)+F_t24 u²+F_t35(1−u)²

  with these derivatives held fixed. Its leading coefficient
  lies in (5,7) and its minimum exceeds .4. In the local region
  the minimizer is in (.55,.58) and minimum in (.44,.49).

## Coupled matrix certificate

For a retained chord u from a reference x take

    Ā=∫₀¹ A(x+s u) ds,     Ĥ=2∫₀¹(1−s) H(x+s u) ds.

All other inputs are fixed. Use these two blocks in K. In the
coarse region the reference is the optimizer. The key step is
to apply the approximate inverse R **before** bounding the
individual displacements. Write K₀ for the base matrix. For
each retained coordinate j let V_j enclose the derivative of
the bordered matrix in that coordinate along the whole chord.
Divide its top left block by three and its two off-diagonal
blocks by two to obtain U_j. Then

    I−R K ∈ I−R K₀ − Σ_j u_j (R U_j).

Indeed the derivative kernels after interchanging integrations
are (1−s)² for H and 1−s for A. Their integrals are 1/3 and
1/2. The normalized block averages may be taken independently,
but each scalar u_j is shared across all blocks. The replay
multiplies R into U_j before taking the interval for u_j.
The same enclosure works for every initial subchord.

Let E bound the entrywise absolute value of the residual matrix.
On both regions the replay checks

    ‖E¹⁸‖ < .5,       Σ_{i=0}^{17} ‖Eⁱ‖ < 100.

The inverse of RK has norm below 200 by the geometric series.
For right side f start with radius 200‖Rf‖ and iterate the
fixed point equation 64 times. For inverse row bounds instead
iterate with |R| and E. This gives

    ‖K⁻¹‖<30,    first 20 inverse row norms <5,
    P_ii<.17 except 66,    P_66,66<.31 coarse and <.33 local.

Continuity along subchords gives positivity of Ĥ on ker Ā,
since the bordered system never becomes singular. Locally one
can interpolate directly to the base within the interval matrix.

## Pricing the slacks

Let σ be the nonnegative first eight slacks at the allowed
budget, padded by two zeros. Write S=p·σ with reference prices.
Let w_i be twice the retained radius times the enclosing absolute
row sum of A_i plus 6000h². Then σ_i≤w_i for the eight tests.
Indeed the omission change contributes at most 80·64h² and the
budget change at most h². The replay verifies for those indices

    Σ_{j<8}|T_ij|w_j < .8 p_i,      |W_ki| < 8 p_i.

Here indices start at zero. Locally it also verifies S<.002.
This accounts for differences between prices of individual
constraints when estimating their cost in the quadratic form.

Write g=Āu=−σ+δ, where δ compensates for budget and omission
changes after moving along the retained chord. Put z=u−Wg.
Block multiplication and constrained Cauchy–Schwarz give

    Āz=0,     uᵀĤu/2 = zᵀĤz/2 − gᵀTg/2,
    z_i² ≤ P_ii zᵀĤz,       ‖u−z‖ ≤ 8S+5‖δ‖.

In all applications ‖δ‖≤6000h². Since Σσ_i≤125S,

    |gᵀTg|/2 ≤ .4S + 3750‖δ‖S + 150‖δ‖²
              ≤ .401S + 150‖δ‖².

## Localization before constructing candidates

Compare at the base, with G evaluated at M and slacks at M+a.
First change x, then add the omissions. Thus ‖δ‖≤a+80m.
The omission cost in F is at least .34m. Indeed the two raw
pivot derivatives at 00 and 44 change by at most 900·20h=.054.
Freezing the normalization prices therefore costs at most .054
on the pair derivative and .108 on a singleton. Use the coarse
minimum .4 and singleton bound .8 and integrate radially.

The reference gradient is zero. Since F at M is at most
1.3a−S on the competitor, Taylor's formula now gives

    zᵀĤz/2 + .599 S + .34m ≤ 1.3a + 150(a+80m)² ≤ 1.31a.

For the last step use m≤16a and a≤9·10⁻¹². Consequently
S<2.23a and m<3.86a. For a diagonal bound p₀ the displacement
is at most

    √(2.62 p₀ a) + 8·2.23a + 5(1+80·3.86)a.

Substituting .31 and .17 proves the claimed entry bounds.
Omitted entries obey the bound directly. Every competitor is
therefore inside the local region.

## Continuation of the candidates

We detail the changes to the analytic argument in #8295.
First omit all new cells, put e at 66 and solve

    G=0,    circle=B,    F_x=λe

from the base for |λ|≤4h. Use d for the displacement of 66.
With primes in λ, set v=(x',p'), s=d', β=B', f=(F_xB,G_B).
Differentiation gives

    β=λs/D,      K v=(e,0)−β f.

The ordered series gives ‖f‖<4. The scalar feedback has modulus
≤4h·30·4/1.2<1, so the system is regular. The native checks
give ‖v‖<1.3, ‖x'‖<.27, .21<s<.24 and |β|<2h.
These keep the path strictly in the local region since
4·.27<1.1, 4·1.3<8 and 4·2<16. Both ends attain excess
at least .21(4h)²/(2·1.3)>h². The budget increases strictly
away from zero on both halves.

Here is how the derivative certificate avoids a circular
assumption. Bootstrap the first 28 velocities within .01 of
the corresponding components of v₀=R(e,0), and |β|≤2h.
Bound travel from the base by multiplying the velocity intervals
by [−4h,4h]. The initial correction solves for v−v₀ using the
local matrix bound. The residual uses the center base point and
the mean value theorem for two displacements, first in the base
scale parameter τ and then in λ. At λ=0 the latter term vanishes.
The corrected velocities satisfy the bootstrap strictly, with
|λs/D|<2h. Continuity therefore closes the check on the whole
path. Only the first 28 velocities and β affect the path matrix.

Next bound the preconditioned residual and iteration matrix by
multiplying each derivative term by R **before** multiplying by
its scalar displacement. This preserves the common scale and
force changes. The initial bound 200 for the inverse of RK still
comes from the local region. Two whole-path refinements precede
four equal force intervals. On each interval J take β in
J·s/D and bound travel by J times the whole-path velocities,
so the integral from zero is covered even when zero is outside J.

In the ordered calculation, take the local displacement increment
at 66 to be sr and use a straight path with velocities x',β.
The coefficient of r² in F divided by D is

    q=(s+β(f·v+β F_BB))/(2D)

by differentiated stationarity. This is the quadratic budget
coefficient because the x correction has zero 66 component.
Reevaluate with budget increment βr+qr². With brackets denoting
series coefficients, the replay checks

    1.6 < B_dd/2 = q/s² < 1.9,
    −2 < B_ddd/6 = (F[3]+p'·G[2])/(D s³) < −.5.

Indeed the second x correction y has Ay=−G[2] and the missing
cubic contribution is (e−Aᵀp')·y=p'·G[2]. All prices are frozen
in these Taylor evaluations. The bounds imply
.72√a<|d|<.8√a. Expanding at zero gives
a=C⁻²d²−θd³ with .5<θ<2. Factoring the difference of squares
gives the two stated shift bounds as in #8295.

### Leakage continuation

Allow only the pair in addition to the retained cells. For each
b in [.54,.59] set λ=0 and use r as parameter up to 4h².
The equations are regular by the K and D bounds. With k evaluated
at the current stationary point,

    B_r=k(b)/D,     B_b=r k'(b)/D.

The local estimates give 1/3<B_r<.43 and |B_b|<.5r.
The equations for x,p derivatives have matrix K, with right
sides of norm ≤300+5·.43 in r and ≤r(600+5·.5) in b.
The inverse bound 30 gives velocities below 10000 and 20000r,
respectively. In particular 10000·4h²<1.1h, giving continuation
on the full rectangle.

For φ=k'(b) along this family, normalization prices cancel
since the two cells have equal normalization columns. Using six
as an upper bound on the sum of absolute coefficient weights
gives |φ_r|≤7800·10000 and φ_b≥10−7800·20000r>9.
The endpoint signs are opposite. Thus there is a unique analytic
zero b(r) with |b'|<9·10⁶. The budget derivative along it is
still k(b)/D. It attains each required budget once with r<3a.

All input velocities on this curve are below 10100. Since k
is stationary in its explicit argument, the rate of change of
its minimum is at most (2·1300+900)·10100, including the common
normalization price. With the bound on D this gives |B''|<4·10⁷.
Using B'(0)=1/L and L<3 proves the stated mass and share errors.
Analytic dependence in the entry problem follows by taking a
signed square root of the budget increment at the quadratic
minimum. The leakage inverse is regular already at zero.

## Local comparison proves global uniqueness

Use one candidate as reference, freeze its prices and budget and
let X₀=‖u‖. The competitor is localized already. Bound the change
of the independent o,t coordinates by m₀. For entries use m₀=m.
For leakage write r,b for the competitor's pair mass and share,
r*,b* for the candidate's and l for the competitor's singleton
mass. Take b arbitrary if r=0, and put

    U=|r−r*|+l,    j=|b−b*|,    m₀=U+2rj ≤64h².

Thus ‖δ‖≤80m₀. The retained chord costs λu₆₆+uᵀĤu/2.
The priced slack estimate and P_ii<.33 give

    uᵀĤu/2 ≥ .1 X₀² − .45 S − 2·10⁶ m₀².

Indeed X₀²≤3‖z‖²+192S²+75‖δ‖², S<.002 and
zᵀĤz/2≥‖z‖²/.66. The reference F is zero and the competitor's
F is at most −S.

With normalization prices frozen at the reference, the pivot
derivatives vary by at most 900·2.2h<.006. For an entry candidate
the omission cost is therefore at least .43m. It follows that
λu₆₆ must be negative unless the tables coincide. This proves
both signed claims. The localization for the other cells and
the positive signed corrections now select the upper 66 branch.

For leakage suppose r+l≥r*. At the competitor's retained point
change to mass r at b* and add the singletons. The pair derivative
at b* is between .43 and .51, and singleton derivatives exceed
.78. The increase is at least .1U, even if r decreases.
Next change the share. The first share derivative at b* has
modulus ≤7800r(X₀+U) by comparison with the stationary candidate.
The second is at least r(10−7800·2r)>9r. Hence the additional
change is at least

    3rj² − 3.1·10⁷ r(X₀²+U²).

Together with m₀²≤2U²+8r²j², r≤16h² and U≤32h² this forces
X₀=U=S=rj²=0. For example the loss on X₀² is below .005
and the combined loss on U is below .002 after using its upper
bound. Thus no other table ties or exceeds the candidate.

## Reproduction and limits

Run `sh replay.sh` in this directory on x86-64 Linux with GCC
and OpenMP. The signed-overflow build checks check.txt. The
standalone replay includes the optimizer continuation of #8295 on
7,000 slabs in τ=ε/(1+ε sum Y), anchored to the #8280 bins.
Each worker checks upward SSE rounding, underflow modes and
floating exceptions. Approximate inverses are point proposals
whose defects are enclosed.

The unordered chart computation differentiates cost logarithms
and the reciprocal circle factors. As an independent check on
every slab, direct reconstructs the ordered costs. Along a mixed
retained direction d it checks the contractions of the derivative
of K against 6F[3] and 2G[2] from the ordered series. The signed
branch uses the ordered cubic and separately checks the quadratic
coefficient from stationarity. These overlap checks supplement
the interval inequalities.

The first-slab diagnostic repeats the correlated power estimate
at h=10⁻⁵. Its reported value is the upper endpoint of the
computed norm enclosure. Remaining overestimation includes
allowing every retained derivative to range over the entire
20h box and treating the resulting matrix entries independently
in the power iteration. Neither the failure of that bound nor
this proof locates a transition at larger excess.
