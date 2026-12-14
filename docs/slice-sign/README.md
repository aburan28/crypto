# Exactly one change of winning sign on every family of slices

Fix **0 ≤ ε ≤ .01 and 0 < a ≤ 10⁻⁸** in the two-percent
punctured-cube chart. Let M be the minimum budget, d the
displacement at 66 from the minimizing table, and m the mass
off its support, counting each unordered cell once.
Use the attainable intervals [d₋(m),d₊(m)] at M+a from
[#8304](https://github.com/isogeny-labs/crypto/pull/8304).

There is exactly one mass μ at which **two distinct tables**
maximize |d| on their slice. It satisfies

    .004a < μ < .57a.

* For 0≤m<μ the unique winner is the increase d₊(m).
* At μ the endpoints are opposite and nonzero.
* For μ<m≤m* the unique winner is the decrease d₋(m).
  At the maximum omitted mass m* the two descriptions give
  the same negative displacement and the same table.

Each winning support is the original twenty cells at zero mass and
adds exactly 24 and 35 at every positive mass. At a=0 only
the base table is possible. These are claims about cell 66
on fixed-mass slices. We do not compare other cells to 66
on each slice.

## Budget coordinates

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

    F=p·G+c(circle−B),   D=−F_B,
    K=[ F_xx G_xᵀ ; G_x 0 ].

The last two prices are signed normalization multipliers.
At the optimizer G=0, circle=M, F_x=0. We use infinity norms
unless indicated. Put h=10⁻⁴.

Take the family proved in #8304, with only the pair 24,35
among the omissions and r=m. The active equations are

    G=0,   circle=B,   F_x=λ e₆₆,   φ=k′(b)=0,
    k(v)=v F_o24+(1−v) F_o35+v² F_t24+(1−v)² F_t35.

The polynomial derivative holds its coefficients fixed.
The share b is interior. At m=0 this condition selects the
limiting share. Write P(d,m) for the budget in displacement
coordinates. This is analytic since, at fixed m, the force
derivative s=d_λ is in (.13,.34). The differential identity
of #8304 gives

    P_d=λ/D,      q=P_m=k(b)/D,      .32<q<.434.

Throughout, derivatives of P hold the other argument fixed.
The force rectangle is |λ|≤3.55h, 0≤m≤4h², with h=10⁻⁴.
Both outer forces have budgets above M+h². This gives a useful
domain fact. From any feasible displacement on a slice, we
may lower m to zero at fixed d. Indeed the budget decreases,
so the continuation cannot meet either outer force. Also
d=0 belongs to the coordinate domain for every m in the
rectangle. The unforced displacement moves by at most 9m
and either force direction covers at least .13·3.55h.

Two estimates, verified below, will suffice.

    4.5 < P_dm < 13                                         (1)
    −5 < P_ddd(d,0)/6 < 2                                   (2)

The second is only needed on the zero-mass branch. We also
use [#8303](https://github.com/isogeny-labs/crypto/pull/8303)
there, with A=P_dd(0,0)/2 and C=A^(−1/2),

    3.2<P_dd(d,0)<3.8,
    P(d,0)=M+A d²−θ(d)d³,      .1<θ(d)<5 for d≠0.

The integral bound on θ is stronger on one side than the
pointwise bound (2).

## Existence and a numerical interval for every tie

At zero mass the increase wins by #8303. By (1), P_d(0,m)>0
for positive m, so the unforced displacement d₀(m) is negative
by the sign of P_d and strict increase of d in λ. In particular
the midpoint is negative at the meeting point m*. Continuity
gives an interior zero. For this crossing argument only, use x for a scalar magnitude.
At any interior zero the endpoints
are ±x with x>0. The rectangle [−x,x] times [0,m] lies in
the budget coordinates by the domain fact and the slice theorem.

Comparing budgets by moving up from zero mass gives

    [θ(x)+θ(−x)] x³ = ∫₀ᵐ [q(x,t)−q(−x,t)] dt.

The integrand lies between 9x and 26x by (1). Hence

    (.1/13)x² < m < (5/4.5)x²,
    1.6x²+.32m < a < 1.9x²+.434m.

The latter bounds follow by integrating P_dd at zero mass
and then P_m. Together these give the stated interval for μ.

## Every crossing has the same direction

At this tie put u=P_d(x,m)>0 and v=−P_d(−x,m)>0.
Since x<.8h, (1) gives v>3.2x−13m>3.19x.
Taylor expansion of P_d at zero mass, using only the upper
bound in (2), gives

    P_d(x,0)+P_d(−x,0) ≤ 12x².

Indeed the linear terms cancel and both second remainders
use nonnegative kernels with integral x²/2. Raising the mass
and using (1) gives u−v≤12x²+26m<41x². Differentiating the
two endpoint equations at fixed budget now yields

    uv (d₊′+d₋′) = q(−x,m)(u−v) − [q(x,m)−q(−x,m)]v
                  < (.434·41−9·3.19)x² < 0.

Thus every zero of the midpoint crosses strictly downwards.
There is exactly one, and it is simple. Since the difference
of the squared endpoints is their separation times their sum,
the sign classification follows, with uniqueness and supports
from #8304. This argument never divides by the separation at
the meeting point.

## Uniform expansion and the switch curve

Define B₀(m)=P(d₀(m),m), A(m)=P_dd(d₀(m),m)/2,
H(m)=P_ddd(d₀(m),m)/6 and g=M+a−B₀(m).
Here A(0)=A and A(m)=1/(2Ds)>0 at λ=0.
Expand P at d₀ with z=d−d₀. Then

    g=A(m)z²+H(m)z³+O(z⁴).

Invert in the analytic coordinate z times the positive square
root of the divided difference (P−B₀)/z². Averaging the two
inverse branches at ±√g cancels every odd term. It gives

    (d₊+d₋)/2 = d₀(m) − H(m)g/(2A(m)²) + O(g²).

This includes g=0. Analyticity near the double root, regularity
off it and compactness give uniform remainders in the stated
parameter range. In particular put

    α=−P_dm(0,0)/(2A),    κ=q(0,0),    γ=−H(0)/(2A²).

Implicit differentiation of P_d(d₀(m),m)=0 gives d₀′(0)=α.
We have α<0 and γ>0 by (1) and the zero-mass cubic bound
on the integrated coefficient, taking the limit at zero.
Since m≤4a, the uniform expansions are

    (d₊+d₋)/2 = γa + (α−κγ)m + O(a²),
    μ = γa/(κγ−α) + O(a²).

The simple crossing gives an analytic switch curve for positive
a. The analytic even part above and α−κγ<0 give an analytic
extension to zero. The midpoint expansion with the exact gap
retains its accuracy near coalescence.

## Certifying the mixed derivative

We give details since treating the normalization multipliers
as constants when differentiating the radial price would
omit a term in (1). Return to the retained vector x and write y=(x,p), E=(e₆₆,0), f=F_yB,
J=F_ym and L=F_yb, using physical pair inputs at fixed b
for m derivatives. Here F_y=(F_x,G) and F_yy=K.
Use a dot for λ differentiation with m fixed on the
optimal-share family. Then

    β=Ḃ=λs/D,    w=K⁻¹E,    ẏ=w−K⁻¹(fβ+Lḃ).

For the λ derivative of k and D, write a subscript c for
the part with y fixed, moving the budget by β and the pair
inputs by their share velocities. In k_c keep the polynomial
weights fixed, since their contribution is φḃ=0.
The normalization prices enter k through a constant coefficient
one for the light normalization, so k_c uses the raw gradient
without a moving pivot. Since D_y=−f, the chain rule gives

    P_dm = [k_c−qD_c + (J+qf)ᵀẏ]/(D s).                     (3)

In particular the dot product uses all thirty entries.

### Inverse and share velocity

Use the slab inverse proposal R and the residual bounds from
#8303 and #8304. Write w₀=RE. To enclose w−w₀ first form
R(E−Kw₀) with x,p anchored at the base but with independent
budget and omissions. For the remaining x,p displacement Δ,
the Hessian symmetry K′[Δ]w₀=K′[w₀]Δ holds at each point
on the segment. The code applies R to the derivative matrix
before multiplying by each displacement interval. The last
two price directions vanish in K′. The same 64 interval
iterations as for the other solves enclose the correction,
using the verified preconditioned inverse norm below 200.
This step avoids multiplying the full interval K by w₀
without retaining the common displacements.

Start with |ḃ|<180 from #8304. The first twenty components
of L are bounded by 600m, the next eight by 160m and the
last two vanish. Indeed the o,t velocities per unit b are
at most 2m, and the respective omission bounds are 300 and
80. After the solve, mode 8 differentiates the coefficients
of φ in y,B,o,t. The two normalization prices cancel in φ.
Divide the absolute derivative bound by the polynomial
second derivative lower bound 10 to get |ḃ|<3. This division
keeps the previously bounded share velocity inside the
coefficient changes. Repeat the solve with the refined bound.
Mode 8 with y fixed then gives k_c,D_c for (3).

### Independent checks

The native verifier computes J+qf twice. The unordered
calculation uses modes 7 and 4 for the radial and budget
directions separately. The ordered calculation propagates
the mixed retained gradient and the test derivatives with
radial increment one and budget increment q together. Both
include the normalization derivatives. The intervals must
overlap componentwise, and each route separately proves (1)
using the shared inverse and velocity bounds.

For (2) the verifier repeats the zero-mass ordered series and
segmented force calculation of #8303 with a pointwise upper
test on all 48 panels per slab. It also repeats the integrated
upper test and the base, energy and inverse checks. The
existence and global comparison for nonzero masses are used
from #8304.

Run `sh replay.sh` here with GCC and OpenMP on x86-64 Linux
for 7,000 joined scale slabs with directed rounding and
signed-overflow checks. Run `python3 bounds.py` for the
rational scalar margins in the crossing argument.
