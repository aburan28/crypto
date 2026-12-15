# The free optimum and the budget cost of a one-percent cap

For 0≤ε≤.01, the **two-percent** punctured-cube region has a unique
optimizer over every support. The free 20-cell branch continues
analytically throughout. Its budget is strictly increasing and
strictly concave. In this larger region the first contact of
[#8288](https://github.com/isogeny-labs/crypto/pull/8288) causes no
change in the optimizer's equations.

Let F and C denote the least budgets in the two-percent and
one-percent regions respectively. Let ε_c be the first contact
of site 5 with the one-percent upper bound, where

    .00653989044 < ε_c < .00653989048.

Until contact C=F. For ε_c<ε≤.01 we obtain

    .036 (ε−ε_c)² < C(ε)−F(ε) < .0385 (ε−ε_c)².

At ε=.01 the interval replay gives

| Quantity | Strict lower bound | Strict upper bound |
|---|---:|---:|
| F | 2.001554514391 | 2.001554514392 |
| C | 2.001554963708 | 2.001554963711 |
| C−F | .000000449317 | .000000449319 |

The last row uses the unrounded enclosures. In particular the
budget-two crossing E of [#8286](https://github.com/isogeny-labs/crypto/pull/8286)
is unchanged under doubling the chart radius. Indeed E precedes
contact, and F increases strictly. The feasible positive scales
through .01 in the two-percent region are exactly (0,E], with

    .005506546922140701922655 < E < .005506546922140701922656.

These statements are local in the chart masses. They do not
establish the global optimum without marginal restrictions.

## Definitions and branches

Use the real differences of the bit vectors 0 through 6 as directed
labels. In a symmetric probability table a cell cost is its square
divided by the product of its two marginals and the total probability
of its label. A zero cell costs zero. For budget M require each row
and label sum of costs z and the following expression to be ≤M

    Σ z_ii / (1−Σ_j z_ij²/(2M²)).

Before overall normalization the blocks on the heavy square 0–3
and light triangle 4–6 are X, εY, εYᵀ, εZ. X sums to one and Y,Z
together sum to one. The row sums of X and [Yᵀ Z] are chart masses.
Each may vary by the stated percentage relatively to its boundary
root value in [#8280](https://github.com/isogeny-labs/crypto/pull/8280).
Use its reduced convention at zero.

The verifier works in the normalization τ=ε/(1+ε y), where y=ΣY.
Write U=(1−τ y)X and use masses m from [U τY] and [Yᵀ Z].
The chart coordinate of a light site is unchanged. We solve the
systems in [#8287](https://github.com/isogeny-labs/crypto/pull/8287)
and #8288 with the 20 positive unordered entries

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

The free system leaves the marginal of site 5 variable. The capped
system holds it at 101% of its boundary value and subtracts the
nonnegative multiplier μ from its matched potential. Row 5 remains
slack in both systems.

## Continuation and coverage

The contact system imposes the cap with μ=0 and treats τ as unknown.
The replay checks a contraction on a box of radius 10⁻¹¹. From zero
to contact it verifies 4,500 free parameter intervals. After contact
it checks 2,400 intervals on each branch ending at τ=.01, beyond
ε=.01. The affine predictors, 10⁻⁸ tube radius, center residuals,
preconditioned Jacobians and join checks are those of #8287.
The same contact point belongs to the joining boxes. With τ as
parameter the checks give

    .99 < dε/dτ < 1.01,
    dm₅/dτ > .23 on the free branch,
    dμ/dτ > .36 on the capped branch.

Thus μ is positive after contact, the free optimizer is in the
one-percent region up to contact and its site 5 marginal
exceeds that region's bound thereafter. All other site masses
stay within one percent and the free site 5 stays within two
percent. Both branches pass the ordered-cost and support checks.

To cover competitors use ε<.01004 and M<2.01. Heavy masses in
the new normalization are below .271 and light masses below .481.
Cauchy on a heavy row gives a cross total at most .52√y since
2.01·.271·.481 < .52². A heavy chart interval [lo,hi] therefore
maps inside

    [lo(1−.01004), hi+.01004(.52−hi)].

Here .52√y−hi y is increasing for 0≤y≤1 because hi<.26.
The verifier checks inclusion in a relative box about the moving
root with radius ρ=.036 for the two-percent comparison and .025
for the one-percent comparison.

## Keeping the last remainder directional

The proof uses the matched dual and polarized matrix test of
#8286–#8288. The following refinement is needed because a uniform
scalar tail bound consumes too much of the quadratic gain at .036.

Write m_i=m_i*(1+s x_i), max |x_i|=1, s≤ρ. In one retained cell let
W=T−P and let A be the positive coefficient called C in the
completed square of #8286. Subscripts denote power coefficients
in s. Put

    R=W₀/(2A₀),    l=(W₁−2R A₁)/(2A₀),     D=max |l|,
    B₂=W₂−2R A₂−2l A₁,
    W−2(R+s l)A=s²(B₂+s L).

Thus the last square in the expansion of W²/(4A) contributes
s⁴(B₂+s L)²/(4A). The code uses the same estimate
(B₂+s L)²≤1.5 B₂²+3ρ² L². We keep the directional dependence
of L² in the matrix.

Let b₃, c₃ and c₂ be the uniform absolute tail bounds on T from
degree three and A from degrees three and two, respectively, after
division by the corresponding powers of s. The code computes these
as in #8286. Write B(x), G(x) for the quadratic majorants of the
first two tails. Explicitly, let h,j be relative slopes of the
direct and denominator coefficients, q=max|j| and β=max|2h−j|.
For endpoints i,k the majorants are

    B(x)=T₀ [β(x_i²+x_k²)/2
          +(2+q+ρ(1+q)²/(1−ρq))(h−j)²],
    G(x)=Σ_distinct endpoints a_i [
          ((1+b_i)b_i+ρ b_i²)x_i²+(1+b_i)v_i²/b_i ].

Here v_i is the loop response, b_i=max|v_i|, and a_i is the
endpoint contribution to A₀. These follow from the exact tails
and weighted product inequality in #8286. In particular B(x)≤b₃
and G(x)≤c₃, as seen by inserting the vertex maxima. Hence

    |L| ≤ B(x)+2R G(x)+2c₂ |l|,
    L² ≤ (b₃+2R c₃+2D c₂) [B(x)+2R G(x)+2c₂ l²/D].

The second inequality is weighted Cauchy, using B(x)²≤b₃ B(x)
and likewise for G(x). D is checked positive by interval division.
In the routine curvature this adds

    z [B(x)+2R G(x)+2c₂ l²/D],
    z=3ρ²(b₃+2R c₃+2D c₂)/(4 A_min)

to the fourth-order charge. Equivalently replace the multiplier D
on B(x)+2R G(x) by D+z and multiply the c₂ l² term by 1+2z/D.
There is no residual scalar charge. The positive-pivot tests at
all direction vertices now keep a reserve of .0015 s².

For the scale change d=t−τ, where t is the competitor's ratio, use
the decreasing premium of #8288 with coefficient .95. The same
omitted-label tests and affine comparison give a lower bound
on the priced residual of

    .0015 s² − 7.2 s |d| + 9000 d².

On the capped branch there is also the nonnegative term μ times
the unused portion of the cap. The form is positive definite.
The zero-scale case uses the mass term alone. Equality requires
matching masses and scale. The two square equalities and strict
omitted-cell tests recover the unique table as in #8286. A smaller
budget would leave strict slack in positively priced tests.

## Comparing the same ε

The two branches have different τ for a given ε. Each parameter
piece carries an interval for its entire ε image. We check every
pair of pieces whose images might overlap. This gives

    .072 < C''(ε)−F''(ε) < .077

after contact, with right limits at contact. #8288 gives equal
values and first derivatives at the join. Integrating twice gives
the two-sided quadratic bound. Both budgets have derivative in
(.34,.36) and second derivative in (−1.6,−1.2) on smooth pieces.

For precision the implicit solve first bounds acceleration over
each piece. A separate velocity solve at its center uses a root
radius bounded by the center correction divided by one minus the
contraction factor. Transport this velocity by the acceleration
bound and solve again for acceleration. Intersect the resulting
second derivative interval with the independent ordered scalar
second variation from #8287. The two methods share table derivative
bounds and use different formulas for budget derivatives.

Finally terminal proposes a parameter near ε=.01 separately on
each branch. It verifies a point contraction, checks that the box
belongs to the continuation tube and uses the slope enclosure to
transport the value to exactly .01. No comparison of budgets at
identical τ is used to estimate the excess.

## Native replay

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP. This
rebuilds all three continuation segments with outward-rounded
packed binary64 intervals, signed-overflow checks and explicit
rounding-mode checks per worker. It uses the coarsened reference
bins from #8280 and the earlier theorem for the quoted high-precision
crossing. No earlier source files are required to run it.
