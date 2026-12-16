# The concentrated end of the triangular prism

Under the two local bounds and the circle inequality of
[#8252](https://github.com/isogeny-labs/crypto/pull/8252),
**at least one of the three endpoint ratios is less than 100**.
This rules out the entire limit in which all three pairs
concentrate on one bit, even when pair totals vanish at unrelated
rates. The result also covers opposed majorities.

There is a stronger bound in two opposed cases. Sort the ratios
in increasing order. If the pair whose majority differs from the
other two is first or second, the smallest ratio is **less than
16**. Ties may be ordered favorably for this test.

Combined with [#8253](https://github.com/isogeny-labs/crypto/pull/8253),
any surviving law has ratios A≤B≤C with A<100, B>5/3 and C>7.
This is a computer-assisted partial exclusion. The intermediate
range remains open. No geometric realization is asserted.

## Exact costs

The prism has three affinely independent bases and a common
independent bit direction. A symmetric probability table q on
its six points has positive masses m_x. For w=y−x let s_w
be the total probability of that difference. Define

    z_xy=q_xy²/(m_x m_y s_w),   d_x=√z_xx,
    R_x=Σ_y z_xy,               E_x=Σ_y z_xy².

Use zero costs for absent labels. We impose

    R_x ≤ 2,   Σ_{xy of difference w} z_xy ≤ 2,
    Σ_x d_x²/(1−E_x/8) ≤ 2.                                    (1)

For motivation, #8252 explains why a complex ratio maximizer
at or above 1/√2 with these values modulo torsion obeys (1).

Here is the loss when one replaces separate endpoint costs by
the rectangle bound in #8253. Write p_i for the mass of pair i
and f_i for its bit-zero share. Between distinct pairs i,j the
two same-bit cells have combined probability S and bit-zero
fraction r. Their contribution to Σ_{x in i,y in j} m_x z_xy/p_i is

    S/(p_i p_j) [1+(r−f_j)²/(f_j(1−f_j))].

This follows by expanding r²/f_j+(1−r)²/(1−f_j). Reverse the
roles to get the same expression with f_i. Each opposite-bit
cell contributes its probability divided by p_i p_j and by its
destination share, since its difference is unique. Zero cells
need no fractions. In particular, with S>0 the sum of the two
relative excesses on the same-bit cells is at least
2(f_i−f_j)², by f(1−f)≤1/4 and minimizing over r. When the
orientations agree, that lower bound can vanish. The verifier
keeps the full endpoint equations before taking any averages.

## Rescaling the light equations

Index pairs by i=0,1,2. Call their heavier and lighter points
H_i and L_i. Write

    m_{H_i}=h_i,    m_{L_i}=t r_i² h_i,    1=r₀≥r₁≥r₂>0,

where t is the largest light-to-heavy fraction. Here r_i is
a scale, independent of the rectangle notation above. The bit
orientation is encoded by a three-bit mask of the heavy points.
A common bit reflection lets us fix the last bit to zero.
Mask 0 is aligned. Masks 1,2,3 have exceptional pair 0,1,2
respectively.

For i≠j put B_ij=√(z_{H_i L_i} z_{H_j L_j}). Put G_ij equal
to the square root of the product of the two same-bit costs
between i and j. They are heavy-heavy and light-light when
the majorities agree, heavy-light and light-heavy otherwise.
Define

    T_x=Σ_y m_y d_x d_y + Σ_{y≠x} m_y z_xy.

Then the six separate equations are

    1   = T_{H_i}     + Σ_{j≠i} t r_i r_j h_j (B_ij+G_ij),
    r_i = r_i T_{L_i} + Σ_{j≠i}     r_j h_j (B_ij+G_ij).       (2)

Indeed √s_w=Σ_{xy of difference w} √(m_x m_y z_xy).
Multiply this by the summand for a cell, divide by m_x,
and sum over y. Stays and the direct squares give T_x.
The remaining products from flips and same-bit edges have
common coefficient √(m_{H_i}m_{L_i}m_{H_j}m_{L_j})/m_x.
Multiplying the light equation by r_i gives (2). In particular
the light mixed terms do not disappear at t=0.

## Linear inequalities used in the proof

Keep d_x d_y, off-diagonal z_xy, B_ij and G_ij as separate
nonnegative variables. Every one is ≤2 by (1). For products
√(UV) use the necessary inequalities 2√(UV)≤aU+V/a with
positive a. The checker uses the binary64 values of 1.55 raised
to powers −5,−3,−2,−1,0,1,2,3,5 as test parameters.

Besides the row and difference bounds in (1), for any subset J
we have the linear inequality

    Σ_x d_x² + Σ_{x in J} [0.09 d_x² − 0.085(2−R_x)] ≤ 2.       (3)

To prove it, E_x≥R_x²/6 by Cauchy. The tangent to
1/(1−R²/48) at 2 gives a lower bound 1.09−0.1(2−R)
on [0,2]. Multiply by d_x² when d_x²≤0.85. Otherwise
E_x≥d_x⁴>0.85², so the reciprocal in (1) already exceeds
1.09. The checker uses the six prefixes of the heavy-then-light
ordering for J. The remaining terms use just the bound by one
from below on the reciprocal.

## Coverage and verification

Run `sh replay.sh` here with GNU C++17. Each mask has a separate
search. The four box coordinates are the first two normalized
heavy masses h_i/Σh and r₁,r₂. The third normalized mass follows
by subtraction. Use the normalized masses as upper bounds on
the h_i, and use t≤1/100 for masks 0,3 and t≤1/16 for masks
1,2. In (2) use lower endpoints on the left and upper endpoints
on the right since all terms are nonnegative. Replace equality
by ≤, with a common target multiplying the left sides.
Feasibility requires target one.

Boxes without interior in the mass simplex or ordered scale
triangle can be skipped. Both children of every split are
otherwise required. The finitely many accepted closed boxes
cover the interior, hence also its closure. The depth guard
fails the run if a certificate is missing. This covers vanishing
masses and tied scales by limits without dividing by zero.

As in [#8249](https://github.com/isogeny-labs/crypto/pull/8249),
the simplex search only proposes multipliers, including separate
weights on heavy rows, light rows and difference constraints.
The verifier checks a nonnegative combination against the original
box inequalities using integer arithmetic. It rounds multipliers
to nonnegative integers on a 10^9 scale, rounds left coefficients
down and right sides up at the same scale, and sums products in
signed 128-bit integers. Any negative auxiliary coefficient is
paid for on the right at twice its magnitude. Acceptance requires
the resulting right side to be strictly less than the target
coefficient.

Endpoints are dyadic through depth 46. For IEEE binary64 with
round-to-nearest and contraction disabled the two-unit outward
padding after nearest-integer rounding suffices. Endpoint
differences are exact, positive terms stay normal, and forming
any coefficient takes fewer than 40 rounded operations on
nonnegative magnitudes including one reciprocal for the
separate product tests. With magnitudes below 100 the error
after scaling is below 0.01, using factors (1±2^−53) or their
reciprocals. Zeros are structural. No assumption about simplex
optimality is needed.

A separate numerical check forms all directed differences for
64 positive tables per mask and substitutes the resulting costs
into the six unrelaxed equations. These 256 samples do not
enter the certificate proof.
