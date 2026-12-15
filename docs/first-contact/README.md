# First contact of the punctured-cube optimizer with a marginal bound

The first change after the budget-two crossing is at **site 5**.
Its light marginal reaches 101% of its boundary value, then stays
there through ε=.01. The row cost at site 5 stays strictly slack.
No cell enters or leaves the support.

For the one-percent region of [#8287](https://github.com/isogeny-labs/crypto/pull/8287)
the contact scale ε_c and least budget M satisfy

    .00653989044 < ε_c < .00653989048,
    2.0003599980 < M(ε_c) < 2.0003599982.

The optimizer is unique among all supports on 0≤ε≤.01. The budget
is strictly increasing, strictly concave and C¹. It is analytic on
either side but **not C² at contact**. Both one-sided slopes equal
a number between .347652 and .347653. The second derivative jumps
upward by between .075 and .077 and stays negative.

| Quantity | Before contact | After contact |
|---|---:|---:|
| M' throughout | (.34,.36) | (.34,.36) |
| M'' throughout | (−1.6,−1.2) | (−1.6,−1.2) |
| Limit of M'' at contact | (−1.411,−1.409) | (−1.335,−1.333) |

The optimizer itself has a corner. The site 5 mass has positive
left derivative and zero right derivative. The change is caused by
the imposed chart bound. The theorem makes no assertion about the
unrestricted minimum outside the region.

## Problem

Use symmetric probability tables on the bit vectors 0 to 6. The cost
of a cell is its square divided by its two marginals and the total
probability on its directed real difference. Zero cells have zero
cost. Require the row and label sums of costs z, and the circle

    Σ z_ii / b_i,      b_i=1−Σ_j z_ij²/(2M²),

to be at most M. Before normalization write the four blocks as
X, εY, εYᵀ, εZ on the square 0–3 and triangle 4–6. X sums to one,
and Y,Z together sum to one. The chart masses are the row sums of X
and [Yᵀ Z]. Each is within 1% relatively of the corresponding mass
m⁰ of the reduced optimizer in [#8280](https://github.com/isogeny-labs/crypto/pull/8280).
At zero use its reduced convention.

For the equations use y=ΣY, τ=ε/(1+ε y), U=(1−τ y)X. Let q have
blocks U,Y,Yᵀ,Z and let m be the row sums of [U τY] and [Yᵀ Z].
Each layer sums to one. Horizontal D_w sums U plus τ times Z by
label, and upward D_w sums Y. Then

    z_ij=(1+τ) q_ij²/(m_i m_j D_w),      ε=τ/(1−τ y).

In particular m₅ is already a chart mass. Its upper limit
c=1.01 m⁰₅ is independent of τ.

## Three systems and one join

Use the 32 equations in #8287, including the premium λ=τ² S and
the matching and normalization equations. The positive unordered
cells are

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

The tight cost tests are rows 0,1,2,3,4,6, both positive horizontal
axes and the circle, with reverse labels following by symmetry.
For uniform array sizes the verifier uses one extra coordinate.

* Free sets that coordinate to zero and keeps the equations unchanged.
* Contact uses it for τ and adds the equation m₅=c.
* Face uses it for μ, adds m₅=c and replaces the matched potential
  π₅ by π₅−μ. This is the sign obtained by adding μ(m₅−c) to the
  constrained residual. All other matching rules are unchanged.

The contraction for Contact uses a radius 10⁻¹¹, preconditioned
center defect below a quarter radius and derivative norm below 1/2.
The exact c is enclosed using the coordinate bins of #8280. At
the isolated contact set the extra coordinate to zero. The point
then satisfies both branch systems, since μ=0.

The verifier partitions the τ intervals from zero to contact and
from contact to .01 into 4,500 and 2,400 pieces respectively. It
uses the contact enclosure in forming the interval endpoints.
On each piece the affine predictor, radius 10⁻⁸, and preconditioned
derivative checks of #8287 give an analytic solution within half
the radius. Adjacent predictors differ by less than half a radius
at the shared endpoint. The first predictor contains the boundary
root and both branches contain the same isolated contact at their
respective ends. Two additional solves over the contact enclosure
with radius 10⁻¹⁰ verify the one-sided derivative bounds there.

The checks give .99 < dε/dτ < 1.01 and the final ε exceeds .01.
Throughout the free branch dm₅/dτ > .23. Throughout the face branch
dμ/dτ > .36. Since the free branch starts at m⁰₅ and reaches c at
the join, it stays strictly inside that bound until contact.
The face multiplier is strictly positive thereafter. All other
chart bounds, positivity of the 20 cells and eight free prices,
and strict slack of the other cost tests are checked throughout.

## Why the branch is optimal over arbitrary supports

Apply the proof of #8287 with the following changes. Let t be the
competitor's light-to-heavy ratio, d=t−τ and s the maximum relative
displacement of its heavy-normalized masses from the branch point.
The coverage calculation uses ε<.01004 and M<2.01. Cauchy gives
each upward row total at most .52√y for the competitor's y. As in
#8287 the verifier converts the original chart bounds to s≤.025.

The matching argument still applies. At the center all squares are
tight and priced tests bind. On the face, the first mass variation
of the dual lower bound changes from zero to

    −μ (m₅^competitor − c) ≥ 0.

Indeed the price adjustment subtracts μ from exactly that marginal
coefficient. The row price remains zero. In the loss expansion the
linear coefficient is therefore μ c x₅ for relative direction x.
All second and higher terms are computed with the new center and
the same linear response construction. Retaining this favorable
linear term needs no restriction of the direction polytope.

The verifier repeats the directional fourth-order majorization and
polarized matrix checks of [#8286](https://github.com/isogeny-labs/crypto/pull/8286)
on every piece. The fixed-scale reserve after the scalar remainder
exceeds .0007 s². To handle the larger scale range it uses premium
λ−κd with κ=.95. The identity d=τ t(y*−y), with y* the branch
cross total, gives |d|≤.000102. The tests

    S > κ y*/(1−τ y*),     .01004² S + κ .01004 τ < .000150

ensure a positive premium at τ>0 within the checked omitted-label
range. The affine bound for the mixed loss is 4.8 s|d|, and the
second-order penalty is bounded above by 350 d². The remaining
scale coefficient exceeds .95/.01004²−350 > 9000. Consequently
the priced residual of a passing competitor is at least

    μ(c−m₅^competitor) + .0007 s² − 4.8 s|d| + 9000 d²,

using μ=0 on the free branch. At zero only the fixed-scale bound
is needed. The quadratic form is positive definite. A passing
competitor must therefore have s=d=0. The strict omitted-cell
tests and equality in the cost and perspective squares give the
same table as in #8286. Strict slack at a positively priced row
would rule out any smaller budget.

## Regularity of the value

In the ordered scalar residual of #8287 include μ(m₅−c), with
all multipliers fixed at the point of differentiation. Its table
gradient vanishes. Its partial derivatives in τ and M are S and
−D, respectively, with D>1. The added term has no explicit τ
or M dependence because m₅ is a light mass. Along either solution
branch the residual equals −λ y with the fixed multipliers. Thus

    D dM/dτ = S + λ dy/dτ,
    dε/dτ = (1+τ² dy/dτ)/(1−τ y)²,
    dM/dε = S(1−τ y)²/D.

The last expression uses λ=τ² S. It agrees exactly at contact
because both systems share the point and μ=0, even though their
table velocities differ. The one-sided second derivatives are
computed by the implicit second derivative solves of #8287.
The ordered routine independently differentiates the scalar
residual along the straight tangent and checks both derivative
bounds using the same table derivative enclosures. The difference
of the two contact enclosures gives the stated jump.

## Replay

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP.
The verifier uses the packed binary64 interval arithmetic of #8287
with upward rounding in every worker, signed-overflow checks and
outward enclosures of the reference masses. The contraction and
dual tests are interval proofs on closed pieces. Ordinary floating
point proposes predictors, preconditioners and response coefficients.
The first-contact calculation and both full branches run locally
without fetching earlier PR files.
