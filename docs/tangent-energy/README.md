# Direct curvature from finite cost differences

For **every 0 ≤ ε ≤ .01 and 0 < a ≤ 10⁻¹⁰** in the two-percent
punctured-cube chart, the three extremizers in
[#8297](https://github.com/isogeny-labs/crypto/pull/8297) are
unique against all competing supports. This includes the excess
where that proof lost control on its first scale interval.

Here M is the minimum budget, a the allowed excess, and C, L, b₀
are the limiting coefficients of
[#8292](https://github.com/isogeny-labs/crypto/pull/8292).

* The maximum and minimum displacements d₊, d₋ at 66 each
  have exactly the original support. Both satisfy

      .01a < d± ∓ C√a < .7a.

  The unique largest absolute entry error is the increase at 66.
* Maximum omitted unordered mass r adds exactly cells 24 and 35.
  Its fraction b on 24 satisfies

      |r−La| ≤ 6·10⁸ a²,      |b−b₀| ≤ 2.7·10⁷ a.

* Every passing table satisfies |ΔQ₆₆| < .89√a and all other
  entry errors are below .71√a. Its omitted mass m and weighted
  active slack S (base prices) satisfy .17m+.7S ≤ 1.31a.

The main new result is a lower bound for the exact finite change
of the priced tests with a penalty on ten residuals. It also
gives a curvature bound on the constrained tangent space. The
penalty can be paid directly from feasible slacks and the cost
of omissions. We use this before any local inverse estimate.

The 10⁻⁸ target remains open. At 4·10⁻¹⁰ a diagnostic on the
first scale interval gives an upper endpoint above one for the
initial power bound. This identifies a limitation of the present
estimate without implying a change of extremizer.

## Definitions

Use the symmetric chart blocks X,Y,Yᵀ,Z on the three-bit sites
0–6 split after 3. Entries are nonnegative. X sums to one, as
do Y and Z together. Rows of X and [Yᵀ Z] are within two percent
relatively of the [#8280](https://github.com/isogeny-labs/crypto/pull/8280)
boundary masses. Put N=1+ε(1+sum Y), and let M_i be row sums of
[X εY] and [Yᵀ Z]. For directed real bit differences w let D_w
sum X plus εZ horizontally, or Y upward, using reversal downward.
Costs are z_ij=N Q_ij²/(M_i M_j D_w). Zero entries cost zero
and zero denominators require zero entries, including at ε=0.
All row and label sums of costs must be ≤ B, as must the circle

    Σ_i z_ii/b_i,       b_i=1−Σ_j z_ij²/(2B²).

The retained variables x have order

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

Omitted entries o and their numerators t after canceling the
label mass are independent inputs to the smooth formulas, with
cost N t_ij/(M_i M_j). Physically t=o on 03,05,06,16,25,34.
On 24 and 35 use o=r(b,1−b), t=r(b²,(1−b)²).

G consists of row residuals except 5, two positive horizontal
axis residuals and two normalization residuals, all left minus
right. Use the positive base circle price c and put

    F=p·G+c(circle−B),    D=−F_B,   A=G_x,   H=F_xx,
    K=[ H Aᵀ ; A 0 ].

The last two components of p are signed normalization multipliers.
At the base optimizer G=0, circle=M, F_x=0. The first eight
prices are positive. We use the optimizer and scale continuation
of #8297. Norms are infinity norms except where subscripted.

## Starting region

Set h=10⁻⁵. By [#8290](https://github.com/isogeny-labs/crypto/pull/8290),
m≤16a and the retained displacement u obeys

    ‖u‖ ≤ 19√a+22000a < 20h.

We first follow u alone, keeping omissions zero, prices at the
base and B=M. Relative marginal increments are at most 40h.
Indeed #8290 bounds relative changes of the heavy-normalized
masses by 35√a. The heavy chart marginals differ from these by
the factor 1+ε sum Y, whose relative change is at most
.01·12·20h. Light masses need no conversion. Removing omissions
changes a marginal by at most 16a, and all base marginals exceed
.01 by the chart bounds and #8280. These estimates give 40h
even including the product term.

## Exact finite remainder

All unprimed scalars in this section are at the base. For a
retained cell let n,x₀,s,t₀,l denote relative increments of
N, the cell, its two marginals and its label sum. These are
linear forms of u. Define

    g₀=s+t₀+l−n,    J=(1+s)(1+t₀)(1+l)/(1+n),    g=J−1,
    R=(x₀−g)²/J − [s t₀(1+l)+(s+t₀)l−n g₀]/(1+n).

Then Δz=z(2x₀−g₀+R). This follows by expanding (1+x₀)²/J
around the linear part 1+2x₀−g and subtracting g−g₀.
For the quadratic representation of R use the linear form

    g=[g₀+t₀ s+(s+t₀+s t₀)l]/(1+n),

taking t₀ and the coefficient of l in the two product terms
as scalar values. The variable names here refer to local ratios,
independent of the omitted numerators.

For a linear representation of Δz use the same identity with
one copy of x₀−g evaluated as a scalar and retain s,l,g₀ as
forms in the other products. The bound for x₀−g takes the
smaller of the direct interval radius and that for x₀−g+s+t₀
plus the two marginal radii. This is where marginal information
enters the square even for cells on very small labels.

Write e_i=Σ_j(z_ij+Δz_ij/2)Δz_ij/M², the decrease of b_i.
Keep the last factor as a form. For a loop z with denominator b,

    Δ(z/b)=Δz/b + z e/b² + (Δz+z e/b)e/[b(b−e)].

Let η_i=c z_ii/(M² b_i²), E the sum of η at distinct endpoints
and P the applicable row and axis prices counted once, plus
c/b_i on loops. The full priced remainder is

    Σ_cells [(P+E z) z R + E(Δz)²/2]
      + Σ_i c(Δz_ii+z_ii e_i/b_i)e_i/[b_i(b_i−e_i)].

The linear part vanishes by stationarity. This identity handles
the circle without taking interval third derivatives. Adding
the linear forms for Δz gives the first eight residual changes.
The normalizations are linear already.

## A positive quadratic estimate in three steps

Take positive diagonal weights W. Choose a point matrix U by
approximately whitening H+AᵀWA at the base using a Cholesky
factor. The columns need no assumed numerical accuracy. In the
forms above substitute u=Uy **before** taking outer products.
Keep physical-coordinate copies to enclose the scalar increments.
Let Q represent twice the priced remainder in y, symmetrized,
and V represent the ten changes ΔG in y. Their coefficients can
depend on u. For each admitted displacement we verify

    ‖I−Q−VᵀWV‖₂ < δ.

Indeed if E bounds this symmetric error entrywise in absolute
value then the spectral norm is bounded by ‖E¹⁸‖∞^(1/18),
using symmetry of the true error and submultiplicativity of
entrywise bounds. At zero this also proves U is nonsingular.

The replay checks the following strict spectral and squared
row-norm bounds. Input radii are in units of h.

| radius | weight scale | δ | max ‖row of U‖₂² | except 66 |
|---:|---:|---:|---:|---:|
| 20 | 1200 | .61 | .31 | .19 |
| 1.6 | 10000 | .18 | .26 | .166 |
| 1 | 10000 | .13 | .26 | .166 |

The weight proposal for active test i is scale times p_i divided
by the absolute row sum of A_i. Both normalization weights are
100. For the actual point weights the replay verifies Σ W_ii<500
and W_ii σ_i≤.4 p_i for the nonnegative active slacks σ at
M+a. It bounds σ_i by the enclosed row sum of |G_x| times the
current radius plus 1281a, using the omission derivative bound
80 and m≤16a. Pad σ with two zeros and put S=p·σ.

Thus at B=M with omissions zero we have the finite inequality

    ΔF + ΔGᵀW ΔG/2 ≥ (1−δ) ‖U⁻¹u‖₂²/2.                   (1)

At zero this gives vᵀHv≥(1−δ)‖U⁻¹v‖₂² for Av=0.

### Paying for the penalty

On the starting box D<1.3. For a unit infinity-norm direction
in x,o,t,B and the first eight prices, each omitted cell's
raw derivatives in o and t have **sum of absolute directional
changes** below 1300. Here raw means before adding the two
normalization terms. Freeze all prices at the optimizer. The
base radial derivative for an omitted singleton exceeds .8,
and the pair derivative exceeds .44 at every share by #8297.
Along any omission change the inputs differ from the base by
at most 20h. For the pair the weights on t are the squares
of the weights on o. Hence the radial derivatives decrease by
at most 1300·20h=.26. Adding omissions costs at least .18m.

Feasibility gives ΔF≤1.3a−S−.18m before adding omissions at M.
Write ΔG=−σ+e with ‖e‖≤a+80m. Since (s+t)²≤1.5s²+3t²,

    ΔGᵀW ΔG/2 ≤ .3S + 750(a+80m)² ≤ .3S + .0001a + .008m.

Use a+80m≤1281a in one factor. Combining with (1),

    (1−δ) ‖U⁻¹u‖₂²/2 + .7 S + .17m ≤ 1.31a.

Consequently for a squared row bound p₀ the entry error is at
most √(2.62 p₀ a/(1−δ)). The three rows successively give
1.6√a, √a and .89√a, strictly. The last bound away from 66
is .71√a. The omitted cells satisfy it directly by m≤16a.

## Local certification after localization

The remaining argument uses the same equations as #8297. We
specify the revised enclosures and comparisons here since the
previous small-box numerical tests alone would not suffice.

Use radii 1.1h in x, 8h in the first eight prices, 16h² in B
and [0,16h²] for o,t. Retained cells are positive and the chart
bounds and inactive tests are strict. First eight prices exceed
.008 and 1.2<D<1.3. As in #8297 temporarily choose the last
two prices to cancel the raw derivatives at 00 and 44. The
singleton derivatives exceed .8 and the pair polynomial

    k(v)=F_o24 v+F_o35(1−v)+F_t24 v²+F_t35(1−v)²

has leading coefficient in (5,7), minimum in (.44,.5) and
minimizer in (.55,.58), with derivatives held fixed in v.
The replay checks directional bounds 40 for D, 900 for the raw
pivot derivatives at 00,44 and 1300 as above. For variations
only in o,t it checks 80 for G and 300 for F_x. The budget
derivative of F_x has norm below 5.

### Local inverse including averaged chords

For a chord from a candidate to a competitor, keep non-retained
inputs at the candidate. Use Ā=∫A ds and Ĥ=2∫(1−s)H ds along
that chord on [0,1]. Now **both** endpoints can differ from
the optimizer. For an approximate inverse R, anchor the matrix
at the original x while allowing all other inputs to range
over the local box. Call this interval matrix K₀.

For coordinate j bound the derivative of K throughout the box.
Let V_j be R applied to its top left block padded by zeros
and W_j be R applied to the remaining blocks. For retained
endpoint displacements u and v from the original x, the
preconditioned averaged matrix lies in

    R K₀ + Σ_j [u_j(2V_j/3+W_j/2) + v_j(V_j/3+W_j/2)].

Indeed at parameter s the displacement is (1−s)u+sv.
Integrate the derivative from the anchor to this point and
then integrate against the two chord weights. The block
enclosures allow different weighted averages. This argument
also covers point matrices by taking equal endpoints.

For the absolute residual bound E the replay checks ‖E¹⁸‖<.5
and the sum of norms of powers zero through seventeen below
100. This gives inverse norm below 200 for the preconditioned
matrix. Applying 64 fixed point iterations as in #8297 gives
inverse norm below 30 for K and the corresponding averaged
matrix. In the averaged inverse [P W; Wᵀ T] the first 20 row
norms are below 5 and P_ii<.33. Positivity of Ĥ on ker Ā follows
by continuity to the base within the family of chords.

### Entry branches

Solve G=0, circle=B and F_x=λ e₆₆ with zero omissions, starting
at the base. Let d be displacement at 66, v=(x',p'), s=d',
β=B', with primes in λ. With f=(F_xB,G_B) the system is

    β=λs/D,    K v=(e₆₆,0)−β f.

As in #8297 the feedback modulus is below 4h·30·4/1.2<1
since ‖f‖<4. The replay bootstraps the first 28 velocities
within .01 of R(e₆₆,0) and |β|≤2h. It bounds the correction
using the local inverse, the center base residual and the
mean value theorem in scale and λ. The strict checks give
‖x'‖<.27, ‖v‖<1.3 and .21<s<.24. These close the bootstrap
at zero and along the path by continuity. Travel to |λ|=4h
stays inside the local box. Both end budgets exceed M+h² by
integration of |β|≥.21|λ|/1.3.

Two further whole-path enclosures precondition before multiplying
by scale and force increments. The final pass uses four force
panels and integrates velocities from zero using the whole-path
bounds. For displacement increment sr take velocities x',β
and freeze prices. The ordered Taylor series verifies the
quadratic coefficient of F equals Dq where

    q=(s+β(f·v+β F_BB))/(2D).

Reevaluate at budget increment βr+qr². Brackets denote Taylor
coefficients. The bounds are

    1.6 < B_dd/2 = q/s² < 1.9,
    −3 < B_ddd/6 = (F[3]+p'·G[2])/(Ds³) < −.1.

The second x correction y vanishes at 66 and satisfies Ay=−G[2],
so its missing cubic term is (e₆₆−Aᵀp')·y=p'·G[2].
This proves the formulas by the differentiated equations.
In particular .72√a<|d|<.8√a and the expansion at zero gives
a=C⁻²d²−θd³ with .1<θ<3. Factoring the difference of squares
gives the two claimed positive shifts.

### Omitted mass branch

Use the same equations at λ=0, allowing only the pair to enter.
Fix b in [.54,.59] and continue in r up to 4h². Regularity
follows from K and D. The priced equations give

    B_r=k(b)/D,    B_b=r k'(b)/D.

Thus 1/3<B_r<.43 and |B_b|<.5r. The K solves for x,p
derivatives have right sides bounded by 300+5·.43 in r and
r(600+5·.5) in b. Inverse norm 30 gives velocities below 10000
and 20000r. Since 10000·4h²<1.1h the whole rectangle is covered.

For φ=k'(b) evaluated along the family, the normalization terms
cancel. Bounding the sum of the absolute weights on the four
derivatives by six gives |φ_r|≤7800·10000 and
φ_b≥10−7800·20000r>9. There is one analytic zero b(r) by
the endpoint signs, with |b'|<9·10⁶. Along this zero the
budget derivative is still k(b)/D, so each budget is reached
once with r<3a.

All input velocities along the zero are below 10100. The rate
of change of the minimum k(b) is below (2·1300+900)·10100,
using stationarity in b and including the normalization price.
Thus |B''|<4·10⁷. Since B'(0)=1/L and L<3 this proves the
mass and share error estimates.

## Comparison with every competitor

All competitors are now local. Freeze a candidate's prices and
budget. Let u be the retained difference, X₀=‖u‖ and S the
competitor's weighted slack using those prices. Let m₀ bound
the change in the independent o,t inputs. For entries take
m₀=m. For leakage denote the candidate pair by r*,b* and the
competitor pair by r,b with singleton mass l. Use

    U₀=|r−r*|+l,   j=|b−b*|,   m₀=U₀+2rj ≤64h².

The share at r=0 may be arbitrary. As in #8297, first move
along the retained chord. Its cost in F is λu₆₆+uᵀĤu/2.
Write g=Āu=−σ+e, with ‖e‖≤80m₀. The replay bounds each slack
by w_i, twice the local radius times the corresponding absolute
row sum bound for A, plus 6000h². It checks S<.002 and

    Σ_{j<8} |T_ij|w_j < .8 p_i,      |W_ki|<8 p_i

for the eight test indices, numbered from zero. Thus

    |gᵀTg|/2 ≤ .4S + 3750‖e‖S + 150‖e‖²
             ≤ .42S + 150‖e‖²,

using ‖e‖≤5120h² and Σσ_i≤125S. The inverse block identities
for z=u−Wg give Āz=0 and

    uᵀĤu/2=zᵀĤz/2−gᵀTg/2,      ‖z‖²≤.33 zᵀĤz.

Since X₀²≤3‖z‖²+192S²+75‖e‖², we obtain

    uᵀĤu/2 ≥ .1 X₀² − .46 S − 2·10⁶ m₀².

The competitor has F≤−S and the reference has F=0.
With the normalization prices frozen the two pivot derivatives
change by at most 900·2.2h<.02. Thus for entry candidates
adding omissions costs at least .41m. It follows that λu₆₆
is negative unless the tables agree. This proves uniqueness
for both signs, and the bounds for other cells select 66.

For leakage suppose r+l≥r*. At the competitor's retained point
first move to pair mass r at b* and add the singletons. The pair
derivative is between .41 and .54 at that share and singleton
derivatives exceed .76. The cost is at least .1U₀ even when
r decreases. The remaining share change costs at least

    3rj² − 3.1·10⁷ r(X₀²+U₀²).

Indeed the derivative at b* has modulus ≤7800r(X₀+U₀) by
comparison to the candidate and the second derivative exceeds
9r for r>0 since 10−7800·2r>9. Apply the quadratic inequality
to the mixed term. Now m₀²≤2U₀²+8r²j², r≤16h² and U₀≤32h².
The loss on X₀² is at most .0496, that on U₀ below .013 and
that on rj² below .026. Positivity forces X₀=U₀=S=rj²=0.
This proves uniqueness without restrictions on competing support.

## Reproduction

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP. The
script uses signed overflow trapping and checks check.txt.
The verifier includes the 7,000-slab base continuation of
#8297, with the same boundary bins and endpoint checks. It
uses upward-rounded packed binary64 intervals and checks the
floating environment per worker.

The new routine chord computes the finite identity in transformed
and physical coordinates. The separate ordered evaluation direct
checks the zero-displacement energy against a directional Taylor
coefficient on every slab. For an additional finite check, the
first and last slabs each supply a point table and two signed
perturbations. The verifier subtracts the raw first variation
without assuming stationarity of the point proposal. All ten
residual differences and the priced remainder agree within
10⁻¹⁰, with intervals containing zero for the discrepancies.
The energy power diagnostic uses twice the initial radius and
twice the marginal bound at excess 4·10⁻¹⁰. The upper endpoint
alone does not bound the true error from below.
