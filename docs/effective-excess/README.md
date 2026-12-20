# An effective positive-excess interval for the punctured cube

In the two-percent chart of [#8293](https://github.com/isogeny-labs/crypto/pull/8293)
the following hold **for every 0 ≤ ε ≤ .01 and 0 < a ≤ 10⁻¹⁴**.
Here a is excess over the minimum budget M, Q* the minimizer,
and C, L, b₀ the limiting coefficients in
[#8292](https://github.com/isogeny-labs/crypto/pull/8292).

* The unique maximum and minimum displacements d₊, d₋ at 66
  have exactly the original support. For both signs,

      .05 a < d± ∓ C√a < .5 a.

  The unique largest absolute error is the increase at 66.
  All other cells have absolute error below .68√a.
* The maximum omitted mass (unordered) is unique. Its support
  adds exactly 24 and 35. For its mass ρ and share b on 24,

      |ρ − L a| ≤ 5·10⁸ a²,       |b − b₀| ≤ 2.1·10⁷ a.

  At the top of the interval these errors are at most 5·10⁻²⁰
  and 2.1·10⁻⁷ respectively.

All three tables bind exactly the original nine distinct tests.
The branches are analytic in √a for entries and a for omissions,
with their limits at zero. The proof compares to all supports.
It uses the base optimizer and coarse localization from the previous
results. It does not assume any effective radius from #8293.

The target 10⁻⁸ remains open. The obstruction in this proof is
quantitative. An interval bound used to prove invertibility across
the entire comparison box is already greater than 100 instead of
below one on the first scale slab at excess 10⁻¹². This test
concerns an upper bound, and does not demonstrate any singularity.

## Chart and residuals

Use a symmetric nonnegative chart table with blocks X,Y,Yᵀ,Z
split after site 3 on the three-bit vectors 0 through 6. X sums
to one and Y,Z together sum to one. Rows of X and [Yᵀ Z] are
within two percent relatively of the boundary masses in
[#8280](https://github.com/isogeny-labs/crypto/pull/8280).
Let N=1+ε(1+sum Y), m be row sums of [X εY] and [Yᵀ Z],
and D_w the sum by directed real bit difference w of X plus εZ
horizontally, or Y upward, using reversal downward. Costs are

    z_ij=N Q_ij²/(m_i m_j D_w).

Zero costs apply to zero cells, and a zero denominator requires
a zero cell even at ε=0. Row and label sums of z must be ≤ B
as must the circle Σ_i z_ii/(1−Σ_j z_ij²/(2B²)).
Use retained variables x in the order

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

For the omitted cells introduce independent coordinates o for
masses and t for the cost numerators after canceling D_w.
The new costs are N t_i/(m_j m_k) for cell i=jk. In physical
tables t_i=o_i on 03,05,06,16,25,34. On the shared label use

    (o₂₄,o₃₅)=ρ(b,1−b),       (t₂₄,t₃₅)=ρ(b²,(1−b)²).

This removes the singularity at zero. The retained denominators
are unchanged by the new label numerators. All marginals and
normalizations use o. The formulas also define smooth functions
off the normalization planes.

Let G consist of the row residuals other than row 5, the two
positive horizontal axis residuals, then the two normalization
residuals. Residuals are left minus right. Set

    F=p·G+c(circle−B),   D=−F_B,   A=G_x,   H=F_xx,
    K=[ H Aᵀ ; A 0 ].

Freeze c at the positive circle price of #8292. The first eight
entries of p are test prices, the last two are signed multipliers.
At the base G=0, F=0, F_x=0 and H is positive definite on ker A
by #8292. At a stationary candidate below F_x is zero except
possibly at 66. Thus the last two prices are the negatives of
the raw priced derivatives at 00 and 44 before normalizations.

## Uniform numerical certificate

Put h=10⁻⁷. Use infinity norms unless specified. The comparison
box around the base has radii 21h for x, 8h for the first eight
prices, 16h² for B, and each o,t in [0,16h²]. The last two
prices are unrestricted. They affect only linear terms. This
covers competitors by [#8290](https://github.com/isogeny-labs/crypto/pull/8290),
which gives entry error ≤19√a+22000a and total omission ≤16a.
Retained entries stay positive, chart bounds stay strict and
all inactive tests have slack. The first eight prices exceed .008.

Here are the interval checks used below. In gradient bounds
"raw" omits the two normalization terms. Directional bounds
allow every input component to vary by at most one independently
with c, ε and normalization prices fixed.

* 1.2<D<1.3 and the directional derivative of D has modulus <40.
  The norm of A is <450. Varying just o,t gives derivatives
  of G below 80 and of F_x below 300 in modulus. The two
  normalization derivatives satisfy the former bound directly.
  The budget derivative of F_x has norm <5.
* Raw derivatives at 00 and 44 vary at rate <900. Each raw
  o or t derivative varies at rate <1300. At each point choose
  the last two prices to cancel the raw 00 and 44 derivatives.
  Then each singleton derivative F_o+F_t exceeds .8. Write

      k(u)=F_o24 u+F_o35(1−u)+F_t24 u²+F_t35(1−u)².

  Here the four coefficients are evaluated at that point and
  held fixed in u. The leading coefficient lies in (5,7), its
  minimizer in (.55,.58) and minimum in (.44,.49). The charge
  F_t includes the circle's dependence on new costs.
* The slab enclosure of K allows independent entries subject
  to symmetry. Every such matrix has inverse norm <25. The
  first 28 inverse row sums of absolute values are <5.
  Write the inverse in blocks [P W; Wᵀ T]. Each P_ii except
  66 is <.17. In particular A has full rank. Interpolation to
  the base within this enclosure preserves positive definiteness
  of H on ker A by nonsingularity and continuity.

The last assertion applies even when H and A are averaged with
different nonnegative weights of integral one. This is essential
to the competitor argument.

## Signed branches and their curvature

With no omissions solve G=0, circle=B and F_x=λe where e selects
66. Start at λ=0 and continue to |λ|≤5h. Write d=x₆₆−x*₆₆,
v=(x',p'), s=d', β=B' with primes in λ. Differentiation gives

    β=λs/D,     K v=(e,0)−β g,     g=(F_xB,G_B).

The implicit system is regular since the scalar feedback has
modulus at most 5h·25·4/1.2<1 (the ordered scan gives ‖g‖<4).
The derivative enclosures below give ‖v‖<1.3, .21<s<.24 and
|β|<2h. Hence the path stays strictly within the comparison box.
At the ends the budget has increased by at least
.21(5h)²/(2·1.3)>h². Each half is strictly monotone in budget
away from the base.

For details of the continuation check, let R approximate K⁻¹
at a scale slab and v₀=R(e,0). Bootstrap the first 28 components
of v within .01 of v₀ and |β|≤2h. Bound the residual of v₀
by its value at the center base point minus the scale displacement
times the enclosed base derivative of K applied to v₀, minus λ
times the enclosed path derivative of K applied to v₀. Subtract
βg. Solving for the correction gives strict inclusion, including
the stated s bounds, hence |λs/D|<2h. At zero the same correction
works without path displacement (g can also be evaluated at
the base). The bootstrap closes by continuity. The replay repeats
the enclosure using the improved velocities. Travel in x and
the eight prices is bounded componentwise by the corresponding
velocity interval times [−5h,5h]. Regularity and bounded velocities
give continuation to both closed endpoints.

Regard B as a function of d. At any anchor take a local parameter
r with displacement increment sr. Then the first x coefficient
is x', and higher x coefficients vanish at 66. Denote by [j]
the coefficient of r^j. With all prices frozen at the anchor set

    q=(s+β(g·v+β F_BB))/(2D).

This equals F[2]/D on the straight path (x+r x',B+rβ) by
the two derivative equations. It is the required second budget
coefficient since F_x=λe kills the second x correction. Now
evaluate F,G on (x+r x',B+rβ+r²q). The second x correction y
satisfies Ay=−G[2] and eᵀy=0. Thus its cubic contribution is

    (Hx'+β F_xB)·y=(e−Aᵀp')·y=p'·G[2].

This gives two interval checks using the ordered series

    1.6 < B_dd/2 = q/s² < 1.9,
    −2 < B_ddd/6 = (F[3]+p'·G[2])/(D s³) < −.5.

Since B_d(0)=0, .72√a<|d|<.8√a. The quadratic coefficient
at zero is C⁻² by #8292 or the derivative equations. Taylor's
theorem gives a=C⁻²d²−θd³ with .5<θ<2. Factoring the difference
of squares and using the same .72 and .8 bounds for C gives
the claimed positive shifts for both signs.

## Omitted branch

First fix b in [.54,.59] and continue in 0≤ρ≤4h² with just the
pair occupied. Use the same equalities with F_x=0. Regularity
follows from D>0 and K invertible. With k evaluated at the
current point as above,

    B_ρ=k(b)/D,    B_b=ρ k'(b)/D.

Indeed these are the priced differentials of the equations.
Consequently 1/3<B_ρ<.43 and |B_b|<.5ρ by the bounds on k.
The system for the x,p derivatives has matrix K. For ρ the
right side has norm ≤300+5·.43, for b at most
ρ(600+5·.5), since numerator derivatives in b are bounded
by 2ρ. Multiplying by 25 bounds the respective velocities by
8000 and 16000ρ. Thus the path stays in the box and continues
throughout the stated rectangle.

Set φ=k'(b), evaluating the coefficients along this solution.
The normalization terms cancel from φ because both cells have
the same normalization column. The sum of absolute weights on
the four derivatives is four. Bounding this by six, their
variation contributes at most 7800 times the maximum input
velocity. Thus |φ_ρ|≤7800·8000 and φ_b≥10−7800·16000ρ>9.
The endpoint signs are opposite. There is one analytic zero
b(ρ) with |b'|<7·10⁶. Along it the budget derivative is still
k(b)/D, so every required budget occurs once and ρ<3a.

For a remainder bound all input velocities along the zero are
below 8100. The derivative of the minimum k(b) ignores the
explicit b variation by stationarity. The coefficients vary
at rate at most (2·1300+900)·8100 after including the common
normalization price. With the D bounds this gives |B''|<3·10⁷.
Using B'(0)=1/L, L<3 and ρ<3a proves the two stated errors.

## Comparison against arbitrary tables

Fix one candidate, its budget and its prices. For a passing
competitor let σ≥0 be the eight test slacks extended by two
zeros, S their sum and X₀ the infinity norm of the retained
difference u. First change x only, freezing the candidate's
omissions. Let Ā be the segment average of A and Ĥ twice the
integral of (1−t)H along this segment, 0≤t≤1. Then

    g₀=Āu=−σ+δ,
    change in F = λu₆₆ + uᵀĤu/2.

Here δ compensates for the subsequent omission change. Write m₀
for a bound on the infinity distance traveled in the independent
o,t variables. We can use ‖δ‖≤80m₀. In the signed cases use the
competitor's total omitted mass m₀. For leakage let r,b denote
the competitor's pair mass and share (arbitrary at zero), l its
singleton mass, and r*,b* the candidate's. Use

    m₀=|r−r*|+l+2r|b−b*| ≤64h².

In particular ‖σ‖≤450·42h+80m₀<.002. Feasibility gives
F_competitor≤−.008S. All following comparisons use the same
candidate prices, including the two frozen normalization prices.

Use the inverse blocks P,W,T for Ĥ,Ā. Then z=u−Wg₀ belongs
to ker Ā and

    uᵀĤu/2 = zᵀĤz/2 − g₀ᵀTg₀/2,
    z_i² ≤ P_ii zᵀĤz.

These follow by block multiplication and Cauchy–Schwarz on the
kernel. The first eight rows of T have norm ≤5, all ten ≤25.
Therefore

    |g₀ᵀTg₀|/2 ≤ (2.5‖σ‖+5‖δ‖)S +125‖δ‖²
                ≤ .0051 S + 800000 m₀².

Also X₀≤‖z‖+5(‖σ‖+80m₀), and zᵀĤz/2≥‖z‖²/10.
Squaring the X₀ bound with (a+b)²≤2a²+2b² twice gives

    uᵀĤu/2 ≥ .005 X₀² − .0062 S − 10⁶ m₀².                 (1)

In applying the radial bounds with frozen normalization prices,
each raw pivot derivative differs from its candidate value by
at most 900·42h<.004. This changes singleton derivatives by
less than .008, and the pair derivative by less than .004.
For entry candidates the omission change therefore costs at
least .43m₀. Equation (1) shows λu₆₆ is negative unless the
tables coincide, proving uniqueness for each sign.

For the leakage comparison suppose r+l≥r*. At the competitor's
retained point change first to pair mass r at b* and add the
singletons. The pair derivative at b* is between .43 and .51
and singleton derivatives exceed .79. The increase is at least
.1(|r−r*|+l), including when r decreases.

Finally adjust the share. The b derivative of F is r times
the expression φ above, now at fixed x and prices. At b* its
modulus is at most 7800r(X₀+|r−r*|+l) by comparison to the
candidate. The second derivative is at least
r(10−7800·2r)>9r. Thus with U=|r−r*|+l and j=|b−b*| the
additional change is at least

    4r j² − 7800r(X₀+U)j
      ≥ 3r j² − 3.1·10⁷ r(X₀²+U²).

Together with (1), m₀²≤2U²+8r²j², r≤16h² and U≤32h²,
this forces X₀=U=S=rj²=0. For instance the loss coefficient
on X₀² is at most .000005, and that on U after using its
upper bound is below .000001. This proves the leakage claim.

### Other entries

Repeat the signed comparison with the base optimizer, λ=0
and budget M, measuring σ at M+a. Now ‖δ‖≤a+80m₀≤1281a
and F_competitor at M is at most 1.3a−.008S by the budget
derivative bound. Keep zᵀĤz/2 in the estimate and drop the
nonnegative omission cost. This gives

    zᵀĤz/2 + .0029 S ≤ 1.3a + 125(1281a)² < 1.31a.

Thus S<452a. For any retained cell except 66,

    |u_i| ≤ √(.17·2.62a) + 5(452+1281)a < .68√a.

The omitted cells satisfy this directly by #8290.

## Reproduction and interval details

Run `sh replay.sh` here on x86-64 Linux with GCC and OpenMP.
The script builds with signed overflow trapping and compares to
check.txt. The standalone replay reuses the optimizer continuation
from #8292 on 7,000 slabs in τ=ε/(1+ε sum Y). The joined affine
contractions start in the #8280 bins, with positive scale derivative
and final ε above .01. The ordered scan checks the base equations.
Interval operations use negated lower endpoints and upward-rounded
SSE arithmetic with rounding and exception checks per worker.

The chart routine computes the symmetric bordered matrix by
logarithmic differentiation of retained costs. For a new cost
write z=t exp(L) with L=log N−log m_i−log m_j. Its retained
Hessian is z(L''+L'L'ᵀ), valid even at t=0. The code differentiates
the reciprocal circle factors as in #8292. Mode 1 varies o,t
independently, mode 2 differentiates along the entry branch,
mode 3 encloses simultaneous directions and mode 4 isolates B.
In particular the derivative bounds use independent signed
intervals for the directions. The interval extension remains
valid when multiple occurrences of a variable coincide.

Let E bound |I−RK| entrywise. Starting with ones, the replay
iterates E six times. It checks ‖E⁶‖∞<.2 and the sum of norms
of powers zero through five below 24. Thus the inverse of
I−(I−RK) has norm below 30. For right side f the solution lies
within radius 30‖Rf‖∞ of zero. The code applies 24 fixed point
iterations for individual solves and the analogous row-sum
iteration with absolute values for inverse bounds. The diagnostic
repeats just the power test on a larger first-slab box and reports
the computed upper endpoint, not a lower bound on the true norm.

The independent ordered series in direct reconstructs the original
costs and circle without the log Hessian. It evaluates the budget
mixed derivatives and the second and third coefficients, checking
the straight-path quadratic against the differentiated stationarity
formula. Only the entry branch uses that series. The leakage and
all-competitor checks allow the independent omitted coordinates
throughout the full comparison box.
