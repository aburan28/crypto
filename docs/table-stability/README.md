# Quantitative stability of the whole punctured-cube table

Fix any 0≤ε≤.01 in the two-percent chart region of
[#8289](https://github.com/isogeny-labs/crypto/pull/8289).
Write M for its minimum budget and Q* for the unique optimizing
chart table at that scale. If a law Q passes at M+a, 0≤a≤.005, then

    max_ij |Q_ij−Q*_ij| ≤ min(40√a, 19√a + 22000 a),
    Σ_{i≤j outside the support of Q*} Q_ij ≤ 16 a.

Both exponents are sharp at every scale, including the reduced
limit. The constants are upper bounds. For example at excess
10⁻⁸ each entry differs by at most .00212 and the total omitted
mass, counting each symmetric pair once, is at most .00000016.
Counting both orientations doubles the second bound.

## Setting

Use symmetric nonnegative probability tables on the bits of 0–6.
Labels are directed real differences. The cost of a cell is its
square divided by its two probability marginals and the probability
on its label. Zero entries cost zero. At budget B all row and label
cost sums must be ≤B, as must the circle

    Σ z_ii / b_i(B),     b_i(B)=1−Σ_j z_ij²/(2B²).

The **chart table** Q has blocks X,Y,Yᵀ,Z on sites 0–3 and 4–6.
X sums to one and Y,Z together sum to one. The probability table
has blocks X, εY, εYᵀ, εZ divided by their grand total. Row sums
of X and [Yᵀ Z] are within two percent relatively of the boundary
root masses in [#8280](https://github.com/isogeny-labs/crypto/pull/8280).
The bounds concern the unscaled entries of Q, even on the light
layer. The optimizer's unordered support is

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

As in #8289 let y sum Y, t=ε/(1+ε y), U=X/(1+ε y), and let q
have blocks U,Y,Yᵀ,Z. Use row sums m of [U tY] and [Yᵀ Z].
For i≤j let D sum U plus t times Z by horizontal difference or
Y by upward difference. Then z=(1+t)q_ij²/(m_i m_j D). At
zero use the reduced convention that zero denominators require
zero entries. Write τ for the optimizer's t, d=t−τ and
s=max |m_i/m_i*−1| in these coordinates.

## A common budget for the discarded squares

Use the moving dual of #8289 at the optimizer budget M. Write
Ψ for the sum of priced row and axial residuals plus the circle
residual multiplied by g(1+t)D₀. The direct verifier rebuilds
the free branch of #8289 and checks 1.9<M<2.005. Since M+a≤2.01
its comparison region still gives s≤ρ=.036. Specifically, row
Cauchy bounds each cross row by .52√y using .271 and .481 as
upper marginal bounds. The chart-to-mass inclusions are repeated
by cover.

With r=a/M the row tests give b_i(M+a)≥1/2, hence
b_i(M)≥(1−2r−r²)b_i(M+a)>0. The circle residual at M is at most
a(3+r)/(1−2r−r²). The verifier checks price sum below one and
g<.67. Since 1+t and D₀ are at most 1.01, Ψ≤3.1a.

For each retained cell use the direct and denominator coefficients
H,J in the matching equation of #8289, with P its incident price
and C the positive coefficient of z². Put

    w=m_i m_j/[4(1+t)J],    T=w H²,    R=(T−P)/(2C),
    W=Tz−Hq_ij+JD,          L=Σ_retained [W+C(z−R)²].

These are the two nonnegative square remainders in the dual.
Let O sum omitted entries of q once per unordered cell. We have

    3.1a ≥ Ψ ≥ G(s,|d|)+L+.2 O,
    G(s,v)=.004 s²−7.2 s v+9000 v².                         (1)

Here are the changes to the #8289 proof. The verifier repeats
the polarized tests with fixed-scale reserve .004 instead of
.0015. It retains the mixed and scale estimates and both square
remainders. On the singleton 03 the row price per unit exceeds
its target by at least .5. On each omitted upward label let V
bound the positive targets and A bound Σ m_i m_j/(p_i+p_j).
The code checks A(V+.2)<1. Thus weighted Cauchy pays for its
targets plus .2 times the label total, also when that total is zero.
The ignored quadratic terms on omitted cells are nonnegative.
This proves (1). In particular O≤15.5a and the chart omission
sum is ≤1.01 O≤16a.

## Recovering entries without a positive lower bound on label mass

Let α=2wH. The identity

    (q_ij−αz)² = 4 w z W

follows by expansion, including the zero case. It needs no division
by H or by a missing label. Cauchy therefore gives

    |q_ij−αR| ≤ √[(4wz+α²/C)(W+C(z−R)²)].

At the optimizer α*R*=q*_ij. We compare the moving product αR
with this value for off-diagonal retained cells only. Loops will
be recovered from row sums. The uniform estimate for every entry is

    |q_ij−q*_ij| ≤ .44 s + 17 s² + 17 |d| + √(22 L) + O.    (2)

The following details specify the interval calculations proving (2).

### Mass change at fixed τ

Write relative mass displacement as s x. As in #8289 let h,j be
the relative linear slopes of H,J on a cell with endpoints i,k.
Define A=x_i+x_k+h−j. At fixed τ the ratio α/α* is exactly

    (1+s x_i)(1+s x_k)(1+s h)/(1+s j).

After 1+s A its remainder is bounded by s² B with

    B=1+max|h−j| (2+max|j|+ρ)/(1−ρ max|j|).

The moving ratio R is R*+s l with error at most s² R₂, where
R₂ is rb/ρ² from the #8289 polarized square estimate. Thus the
product has linear coefficient q*_ik A+α* l and absolute quadratic
remainder coefficient at most

    α* [R₂ + R* B + (max|A|+ρ B)(max|l|+ρ R₂)].

The routine vertex evaluates absolute linear maxima at all feasible
direction vertices. The linear part of direct stores the product
coefficient scaled by ρ. The quadratic bound is qtail.

### Scale change at fixed masses

Use subscript 0 for evaluation at τ after the mass change.
Write H(t)=H₀+d h'+d² c by matching as in #8289, and b=1/(1+τ).
Here h' includes the premium slope −.95 on upward cells and c=gM
on light loops, zero elsewhere. Since w=w₀/(1+d b),

    (α−α₀)/d = 2w(h'−b H₀+d c),
    (T−T₀)/d = w₀ H₀(2h'−b H₀)
                 + d w [2H₀ c+(h'−b H₀+d c)²].

Use the continuous expressions at d=0. P and C are fixed, so
the product difference divided by d is R₀ times the first
expression plus α/(2C) times the second. The absolute bound
is shift. The local square coefficient uses z≤2.01 and the
certified lower bound den on C.

### Reconstructing loops

For a light row subtract its off-diagonal entries from m_i. For
a heavy row subtract the other U entries and t times the Y row.
In a cross difference use tY−τY*=τ(Y−Y*)+dY. The extra absolute
coefficient of d is at most one per heavy row. The verifier combines
the signed linear forms before maximizing. It adds absolute quadratic
and scale coefficients with row weights 1 or τ, and adds the local
square coefficients with squared weights by Cauchy. Omitted cells
contribute at most O. This avoids amplifying errors on the small
55 loop. The four coefficient bounds .44, 17, 17 and 22 are checked
for every reconstructed loop and every retained off-diagonal cell.
For omitted entries (2) follows immediately from O.

## Converting to chart bounds

The matrix of G has determinant 23.04. Inverting it and applying
Cauchy with (1) gives s≤35√a and, for b≥0,

    b s+17 |d|+√(22 L)
      ≤ √{3.1a [22+(9000 b²+7.2·17 b+.004·17²)/23.04]}.

With b=.44 the right side is below 18√a for positive a. With
b=.44+17ρ it is below 38√a. Hence (2) bounds the maximum q error
by both 18√a+(17·35²+16)a and 38√a+16a.

Finally X=(1+ε y)U, each U* entry is below .1, and |y−y*| is
at most 12 times the maximum q error. Thus changing back to Q
costs a factor at most 1.022. Using √a≤.071 gives the two stated
bounds. At a=0 equality of the tables follows directly.

## Sharpness at each scale

Use 20 symmetric coordinates on the retained support of q. Take
a nonzero direction preserving the seven chart row sums and y
and annihilating the first derivatives of the nine tight tests
at fixed M. There are at most 17 homogeneous linear conditions.
For the mass conditions hold t=τ fixed, which is consistent because
y stays fixed. Normalize the maximum coordinate to one. Along a
straight step h in this direction the chart error is at least h.

For 0<h≤10⁻⁷ the independent ordered calculation paths encloses
all such directions by coordinate intervals [−1,1]. It checks
positivity, strict inactive tests and absolute second derivatives
divided by two below 300000. The tight tests therefore pass with
budget M+300000 h². Increasing the budget only lowers the circle
expression. No entry exponent greater than 1/2 can hold.

For the omission bound add h to U₀₃ and U₃₀ and subtract h from
each of U₀₀ and U₃₃. This preserves all chart masses and y. The
new label is a singleton with cost (1+τ)h/(m₀ m₃), extended by
zero at h=0. On the same step interval paths verifies absolute
first derivatives below 16, so M+16h suffices. The omitted chart
mass is at least h. No exponent greater than one can hold.

## Native replay

Run `sh replay.sh` on x86-64 Linux with GCC and OpenMP. The verifier
uses outward-rounded packed binary64 intervals with explicit rounding
checks, signed-overflow checks and the reference bins of #8280.
It continues the free law on 6,900 closed parameter pieces, splitting
at the earlier contact only to reuse the certified partition.
The ordered-cost derivative checks and the perturbation tests
use the original constraints independently of the dual reconstruction.
