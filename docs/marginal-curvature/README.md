# Positive dual curvature and separated local minima

Let M = 1.998055961980 and m be the seven marginal masses of
the rational example from [#8267](https://github.com/isogeny-labs/crypto/pull/8267).
For any reduced law with positive masses m' use the relative radius

    s = max_i |m'_i/m_i − 1|.

We prove three results for the reduced punctured-cube problem.

* **Every passing budget exceeds 1.9901 for s≤.058.** This
  extends the 1.99 exclusion radius of .031 in
  [#8278](https://github.com/isogeny-labs/crypto/pull/8278).
* **No law passes at M for .00004≤s≤.00030.** The reference
  itself passes strictly. Swapping the two low bits gives a
  second, separated region. The set of laws passing at M has
  at least two connected components in labelled coordinates.
* There is a local minimum in each region, with budget strictly
  between 1.998055961963 and M. These minima are related by a
  coordinate symmetry. We do not establish inequivalent minima
  modulo symmetry, uniqueness in a region, or global optimality.

The quadratic loss in the earlier lower certificate can be
removed in all five normalized directions. We exhibit a dual
lower bound with **positive definite quadratic term** at the
reference. This is a statement about the certificate. We do
not assume differentiability of the conditional minimum or
identify its Hessian. Outside the covered regions the global
1.99 question remains open.

## The reduced problem

Take vertices 0 to 6 in three-bit coordinates and differences
w_ij=v_j−v_i over the reals. Let H={0,1,2,3}, J={4,5,6}.
Use a symmetric nonnegative table q in blocks X,Y,Yᵀ,Z.
The masses m' on H are row sums of X. Those on J are row
sums of [Yᵀ Z]. Both groups sum separately to one. For the
reference a, divide the heavy block of W in check.cpp by its
total, and all other entries by the sum of the last three rows.

For each unordered cell e=ij with i≤j let D_e(q) sum entries
on its directed difference in X for internal cells and Y for
cross cells. Put z_ij=q_ij²/(m'_i m'_j D_e), mirroring the
costs on reverse cells. At zero denominator require zero entry
and use zero cost. At budget B each row and each directed
difference sum of costs must be ≤B. The circle constraint is

    Σ_i z_ii / (1−Σ_j z_ij²/(2B²)) ≤ B.

At M multiply by tr X as in
[#8276](https://github.com/isogeny-labs/crypto/pull/8276)
to get the residual

    Φ = Σ_i (q_ii/m'_i)² / (1−Σ_j z_ij²/(2M²)) − M tr X.

When tr X vanishes all loops vanish. Every law passing at B≤M
has Φ≤0, with denominators at least 1/2.

## A family of lower bounds

Use nonnegative prices p' for the seven rows and the two
positive unit axial labels in the low bits, and g>0 for Φ.
Let Ψ be the sum of priced residuals at M. For a law passing
at B≤M,

    Ψ ≤ −(M−B) Σ_l p'_l.                                         (1)

The verifier checks Σ p'_l>.95. Write m'_i=m_i(1+s x_i)
where |x_i|≤1 and Σ_H m_i x_i=Σ_J m_i x_i=0. For s>0 at
least one |x_i| is one. Choose linear functions y,b,v,j of
the normalized direction x. Use

    p'=p+s y,     π'=π+s v,     t'_i=t_i(1+s x_i)(1+s b_i),
    J'_e=J_e(1+s j_e).

Here π are marginal potentials and J_e>0 are coefficients on
the label denominators of the 20 positive unordered reference
cells. Site indices and cell subscripts distinguish the symbols.
For each circle summand use the lower tangent
2t'_i q_ii/m'_i − (t'_i)²(1−Σ_k z_ik²/(2M²)). Its coefficient
on q_ii is affine because the mass factor cancels.

Let A_e mark the incident rows, with a loop counted once, and
the charged axis if present. On a positive reference cell let

    P'=A_e·p',   C'=Σ_{incident i} g(t'_i)²/(2M²),
    T'=m'_i m'_j (H'_e)²/J'_e.

For any H'_e the two squares below give

    P'z + C'z² ≥ T'z − (T'−P')²/(4C'),
    T'z ≥ 2H'_e q_ij − J'_e D_e(q).

The second inequality holds also at zero D_e. Set 2H'_e so
the total linear coefficient on this cell equals its marginal
price, namely π'_i on loops, π'_i+π'_j on internal edges and
π'_j on cross cells. Starting from this price,

1. If i is heavy, add the sum of J' on all retained cells with
   the same directed difference. This undoes the denominator
   charges on X and Y. Parallel edges in increasing index order
   have the same orientation.
2. On a loop subtract 2g t_i(1+s b_i)/m_i and, for a heavy
   loop, add g M.

This determines 2H'_e affinely. Write H'_e=H_e(1+s h_e),
where H_e>0 at the reference. H and J can vary independently,
so the corresponding cost tangent ratio J'/H' can change.

The eight omitted cells consist of 03 and seven cross cells
on wholly absent labels. On 03 require
p'₀+p'₃ ≥ (1+ρ)² m₀ m₃ (π'₀+π'₃) for radius cap ρ. Its
denominator is X₀₃ itself. For each omitted upward label require

    V Σ_{ij on label} (1+ρ)² m_i m_j/(p'_i+p'_j) ≤ 1,

where V bounds all light potentials above. By Cauchy the row
charges cover V times the label mass. Thus the test allows any
candidate support. The replay checks these inequalities, price
signs and the positivity of all needed denominators.

Combining the contributions gives Ψ≥F(s,x), where

    F = Σ_i m'_i π'_i − M Σ_l p'_l − g Σ_i (t'_i)²
        − Σ_e (T'−P')²/(4C').                                     (2)

Only the 20 retained cells enter the last sum.

## Keeping the signed quadratic term

Unprimed quantities denote s=0. We bound the loss F(0)−F(s,x)
above by s L(x)+s² Q(x)+s³ E(x). L and Q are the exact first
and second coefficients, with Q including its sign.

For a site write

    U_i(s)=(1+s x_i)²(1+s b_i)²,
    U_i1=2(x_i+b_i),     U_i2=(x_i+b_i)²+2x_i b_i.

Thus C'=Σ c_i U_i(s) with c_i=g t_i²/(2M²) over the distinct
endpoints. On cell ik, suppress the cell subscript on h,j.
The first two coefficients of T'−P' are

    B₁=T(x_i+x_k+2h−j)−A_e·y,
    B₂=T[x_i x_k+(2h−j)(x_i+x_k)+(h−j)²].

Indeed (1+s h)²/(1+s j)=1+s(2h−j)+s²(h−j)²/(1+s j).
Write C₁,C₂ for the coefficients of C'. With R=(T−P)/(2C)
use the exact identity

    (T'−P')²/(4C') = R(T'−P') − R²C' + (T'−P'−2RC')²/(4C').

The contributions to L,Q are therefore

    R B₁ − R² C₁,      R B₂ − R² C₂ + (B₁−2R C₁)²/(4C).

For the other terms of (2) take the first two coefficients of
M Σ p' + g Σ t_i² U_i(s) − Σ m'_i π'_i directly. Keeping
the mixed term −Σ m_i x_i v_i matters for the sign.

## A uniform third-order bound

For any linear function write |·|_* for its maximum absolute
value on the normalized box. Set a_i=|b_i|_* and

    W_i=2(1+a_i)a_i+ρ a_i²,        N_i=1+4a_i+a_i².

The remainder after order two in U_i is bounded by s³ W_i,
and |U_i2|≤N_i. Likewise the remainder of T' is bounded by
s³ W_T with

    β=|2h−j|_*,   d=|h−j|_*,   n=|j|_*,
    W_T=T[β + d²(2+ρ+n)/(1−ρ n)].

This follows by multiplying the displayed ratio identity by the
two mass factors. In particular the product of mass factors
minus (1+s j) has absolute value at most s(2+ρ+n).
Let W_C=Σ c_i W_i and define

    A = T(1+2β+d²)+ρ W_T + 2|R|(Σ c_i N_i+ρ W_C),
    D = B₁−2R C₁,      a = Σ c_i a_i/C,
    C_low = C(1−ρ)²(1−ρ a)².

Then |T'−P'−2RC'|≤s(|D|+s A). By the weighted square
inequality C'≥C(1−s)²(1−s a)². The function
(|D|+s A)²/[4C(1−s)²(1−s a)²] is convex on [0,ρ], as seen
from its nonnegative power series. Its chord bounds it above.
Hence an admissible E is g Σ t_i² W_i plus, for every cell,

    |R| W_T + R² W_C + [(|D|+ρ A)²/(4 C_low) − D²/(4C)]/ρ.

This is convex in x since C_low≤C and D is linear. The chord
step keeps the error cubic even at radii much smaller than ρ.

## Exact checks and implications

Enumerate vertices by setting all but one coordinate per layer
to ±1 and solving for the last coordinate. Two strictly interior
coordinates in a layer would permit a two-sided perturbation.
This gives 72 product cases. Price and omitted-label tests hold
on the continuum by affinity or convexity, using the caps on
masses and potentials in the reciprocal sums. For s<ρ the
direction can simply be scaled by s/ρ. All linear maxima and
the maximum of E are also bounded by these vertex checks.

Use x₀,x₁,x₂,x₅,x₆ as free coordinates, with x₃,x₄ determined
by normalization. The verifier forms the symmetric matrix of
−Q−κ Σ_i x_i² by polarization on this basis and checks five
strictly positive pivots by rational square completion. This
step controls the quadratic form on the entire subspace,
including directions between vertices.

The common constant F(0) exceeds −1.5·10⁻¹¹. The three linear
responses give these exact bounds.

| Cap ρ | κ | Upper bound on L | Upper bound on E | Search penalty |
|---:|---:|---:|---:|---:|
| .00007 | .0155 | 1.1·10⁻⁸ | 123 | 0 |
| .00030 | .007 | 1.6·10⁻⁸ | 21 | .01 |
| .058 | 0 | 1.1·10⁻⁸ | 38.6 | .035 |

Thus with the two upper bounds denoted by l,e, (2) exceeds

    G(s)=−1.5·10⁻¹¹ − l s + κ s² − e s³.

Here Σ x_i²≥1 for nonzero actual radius. In the first two
rows G is positive on [.00004,.00007] and [.00006,.00030]
respectively. It suffices to test the endpoints since G(s)/s²
is concave for s>0. This contradicts (1) throughout their union.
For the third row G decreases. From (1) and Σ p'_l>.95 a
passing budget must exceed M+G(.058)/.95 > 1.9901. The last
estimate only treats B≤M, with larger budgets automatic.

### Separated regions

The replay checks the strict reference inequalities and
(1+.0003)m₅ < (1−.0003)m₆. Swapping the low bits preserves
the tests but sends the reference outside its closed .0003
neighborhood. The radius is continuous on the space of laws.
No connected subset of the M sublevel can meet both sides of
the excluded interval, proving the component claim. Permuting
the coordinates also permutes the exclusion result.

Minimize the budget over s≤.00030 and B≤M. This region is
nonempty and compact in the law and budget variables after
restricting B≥1.99 by the third row. Indeed all masses stay
positive, and one can keep bounded cost majorants z with
q_ij² ≤ z_ij m'_i m'_j D_e(q). The row, label and circle tests
on these majorants are closed and imply the tests on the true
costs by monotonicity, including at zero labels. The minimum
is strictly below M and occurs at s<.00004. It is therefore a
local minimum without the neighborhood restriction. In this
inner region the first row gives
F > −1.5·10⁻¹¹ − .00004·1.1·10⁻⁸ since κ−e s>0.
Applying (1) yields the stated lower endpoint 1.998055961963.
The swapped neighborhood gives a distinct labelled copy.

### Reproduction and search

Run `sh replay.sh` with GNU C++17, GMP and 64-bit long.
The common dual center uses the #8278 prices and rounded
reference tangents, recomputing H_e by exact coefficient
matching. To propose the response the program builds the
quadratic loss in seven mass changes and the price, loop,
potential and denominator changes. It fixes the slack row 5
price to zero, adds the indicated penalty times the sum of
squares of b,v,j, and eliminates the response variables by
floating Gaussian elimination. The penalty limits sensitivity
of the rational denominators. It is absent from the proof.

After rounding the response to units of 10⁻⁸, all acceptance
checks use GMP rationals. In particular the verifier separately
evaluates the unexpanded (2) at all 72 vertices for each cap,
reconstructs its cell coefficients by scanning directed bit
differences and compares it to the Taylor bound. These checks
supplement the continuum proof. Neither optimality of the
search nor exactness of the initial numerical fit is needed.
