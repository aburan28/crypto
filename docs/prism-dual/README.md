# Unequal masses on a triangular prism

For the local and circle tests in [#8252](https://github.com/isogeny-labs/crypto/pull/8252)
a surviving prism must have **one endpoint ratio above 7 to 1
and a second above 5 to 3**. Ratios compare the larger mass
to the smaller in each of the three parallel pairs. Pair totals
are unrestricted and the transition probabilities need not be
invariant under reflection.

Equivalently we exclude two closed ranges of relative imbalance.

* All three pairs have imbalance at most 3/4.
* Two pairs have imbalance at most 1/4 and the third is arbitrary.

The previous bound required all three imbalances at most 1/2100.
This computer-assisted result does not settle the remaining range.
It neither constructs a surviving table nor rules out the other
six-value patterns from [#8250](https://github.com/isogeny-labs/crypto/pull/8250).

## Tests and notation

Take three affinely independent bases and add an independent bit
direction. The six endpoints are x=(i,bit). A symmetric probability
table q on endpoints has positive marginal masses m_x. For a
directed difference w=y−x put s_w=Σ_{y−x=w} q_xy and

    z_xy = q_xy²/(m_x m_y s_w),     d_x = √z_xx,
    r_x = Σ_y z_xy,                  E_x = Σ_y z_xy².

Use zero costs for absent labels. The necessary tests at budget
two are

    r_x ≤ 2,    Σ_{y−x=w} z_xy ≤ 2,    Σ_x d_x²/(1−E_x/8) ≤ 2.    (1)

See #8252 for their derivation from the complex ratio problem at
norm at least 1/√2. These tests also follow from any smaller
budget. The last test implies d_x²≤2.

## Reduction without averaging tables

Let p_i be the total mass in pair i. Within each pair call the
heavier endpoint + and the lighter −, regardless of the bit.
Write m_{i±}=p_i f_{i±} with f_{i±}=(1±δ_i)/2, 0≤δ_i<1.
Use the three-vectors

    a_i = Σ_{x in i} f_x d_x,
    b_i = √(1−δ_i²) √z_{i+,i−},

and c_ij=Σ_{x in i,y in j} q_xy/(p_i p_j) for i≠j. Then

    1 = a_i(p·a) + b_i(p·b)/2 + Σ_{j≠i} p_j c_ij.               (2)

Indeed √s_0=p·a by summing the diagonal entries divided by
√s_0. For either fixed bit-flip direction the corresponding
square root is Σ_i √(m_{i+}m_{i−} z_{i+,i−})=p·b/2 by
symmetry of q. Summing the probabilities out of i proves (2),
also when one of the labels is absent.

The main point is the following cost comparison for i≠j.

    c_ij ≤ Σ_{x in i,y in j} f_x z_xy.                           (3)

Apply Cauchy to Σ √(m_x z_xy) √(m_y s_{y−x}) on this rectangle.
The sum of m_y s_{y−x} is at most p_j times the total rectangle
probability. For a given difference each destination occurs at
most once, and the projected difference of the two bases
identifies the ordered pair of bases. Divide by the rectangle
probability if positive. This proof works for larger fibers
whenever the projected difference identifies the ordered pair.

Put h_i=(d_{i+}+d_{i−})/2 and e_i=(d_{i+}−d_{i−})/2,
so a_i=h_i+δ_i e_i. Define R_i=Σ_{x in i} f_x (2−r_x).
Using (3) in the weighted endpoint rows gives

    Σ_{j≠i} c_ij ≤ 2−R_i−a_i²−(1−δ_i²)e_i²−b_i²/(1−δ_i²).      (4)

Here the term in e_i² is the exact within-pair variance of d.
The flip difference bound is Σ_i b_i²/(1−δ_i²)≤2.

## Sufficient certificate for exclusion

Choose positive multipliers l_i satisfying
l_i p_j+l_j p_i ≤ p_i+p_j for i≠j. Put H=(l pᵀ+p lᵀ)/2.
Multiplying (2) by l_i, summing and applying (4) gives

    Σ l_i ≤ 2 + aᵀH a + bᵀH b/2
             − Σ p_i [R_i+a_i²+(1−δ_i²)e_i²+b_i²/(1−δ_i²)].    (5)

Choose u,v>0. For the heavy endpoint take
U_{i+}=u+min(0.09u,0.45p_i). For the light endpoint take
U_{i−}=u+min(0.09u,0.11p_i) if δ_i≤3/4, and otherwise u.
Decreasing either bonus is allowed. We claim

    Σ_x U_x d_x²/2 ≤ u+Σ_i p_i R_i.                              (6)

In fact E_x≥r_x²/6. The tangent of F(r)=1/(1−r²/48) at 2
gives F(r)−1≥0.09−0.1(2−r) for 0≤r≤2. If g=U_x−u,
then g≤0.09u and g≤0.9 p_i f_x, since the light endpoint
has share at least 1/8 whenever its bonus is positive. Thus

    g d_x²/2 ≤ u(F(r_x)−1)d_x²/2 + p_i f_x(2−r_x),

using d_x²≤2. Sum and apply (1).

It now suffices to verify, as quadratic forms for all real h,e,b,

    aᵀH a ≤ Σ_i [p_i a_i²+p_i(1−δ_i²)e_i²
                  + U_{i+}(h_i+e_i)²/2 + U_{i−}(h_i−e_i)²/2],
    bᵀH b ≤ Σ_i (2p_i+v)b_i²/(1−δ_i²),
    Σ l_i > 2+u+v.                                               (7)

Substitution into (5), followed by (6) and the flip bound,
gives a contradiction.

## Covering the mass triangle

For max p_i≤0.6 use l=(1,1,1). This polygon is the convex hull
of the permutations of (0.6,0.4,0). For p₁≥0.6 after relabeling,
use l=(1+t p₁,1−t p₂,1−t p₃), with t=0.5 for the first range
and t=0.2 for the second. Both choices meet the multiplier
condition. Triangulate the p₂,p₃ triangle of side 0.4 at spacing
0.05 along the three barycentric directions. Each coordinate
varies by at most 0.05 on a small triangle.

For fixed imbalances, interpolate the certified u,v at the
vertices by convex combination. The right sides of (7) are
concave in p,u,v since the bonuses are minima of affine functions.
The scalar inequality is affine. H is affine for constant l.
Otherwise the difference between H at the interpolated p and
the interpolated H has operator norm at most

    t Σ_i Var(p_i) ≤ 0.5 · 3 · 0.05²/4 < 0.001.

Indeed the discrepancy is the symmetrized cross covariance
of l,p up to sign, and centering l gives t times a sign change
of centered p. The checker reserves 0.001 times the identity
in each matrix comparison on this part of the triangle.
Vertex certificates may use different imbalance subdivisions.

## Integer verification at each vertex

Bisect the three δ intervals. For a coordinate in [L,D], the
flip diagonal is bounded below using L. In the first form
replace p_i(1−δ_i²) by P=p_i(1−D²) and use bonuses safe
throughout the box. Minimizing the last three terms of that
coordinate at fixed a_i=h_i+δ_i e_i gives coefficient

    [2U₊U₋+P(U₊+U₋)] /
    [(U₊+U₋)(1+δ_i²)+2P−2(U₊−U₋)δ_i].

This follows by completing the square in e_i. The denominator
is convex, so its maximum on [0,D] is at an endpoint. Add p_i
to the lower coefficient and check the resulting diagonal
minus H, and separately the flip diagonal minus H.

Run `sh replay.sh` here. The C++17 checker uses units of
1/100000, rounds bonuses, P and final diagonals down, and caps
the flip diagonal at 200 from above by taking the smaller value.
Both matrices after the interpolation reserve are scaled by
4·100000² and checked by positive leading principal minors in
signed 128-bit arithmetic. Binary search only proposes u. Both
forms and the strict scalar inequality must pass, or both halves
of a subdivision must be covered. A light share may tend to zero
because the flip denominator uses L<1 even in the last box.
The two ranges required 6,116 and 5,239 certified boxes.
A separate numerical check reconstructs all oriented differences
on 256 asymmetric tables and tests (2) and (3). That sample
does not enter the integer proof.
