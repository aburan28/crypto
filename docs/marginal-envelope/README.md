# Moving the marginal certificate on the punctured cube

In the reduced boundary problem, let m be the seven marginal
masses of the rational reference from
[#8267](https://github.com/isogeny-labs/crypto/pull/8267).
Measure the distance of candidate masses m' by

    r = max_i |m'_i/m_i − 1|.

Two conclusions hold for **all** reduced laws at those masses,
with no prescribed table or support.

* If r≤.013 and the budget is at most 1.9981, the oriented
  light mass **Z₅₆ > .000048**. Consequently the heavy diagonal
  12 must also occur. At this budget the previous radius in
  [#8276](https://github.com/isogeny-labs/crypto/pull/8276)
  was .0001, with the stronger mass threshold .0001.
* For r≤.031 every passing budget exceeds

      1.998055961980 − (1.5·10⁻¹¹ + 5.1·10⁻⁸ r + 7.711 r²)/.95.       (1)

  In particular the lower bound exceeds 1.99724 throughout
  the 1% neighborhood and 1.99025 throughout the 3.1% neighborhood.

Thus a law passing at 1.99 must lie outside the latter region.
The same is true of its images under symmetries preserving the
problem, for example exchanging the two low bits. No global
1.99 bound follows. The known global boundary interval remains
1.97 < M∂ < 1.998055961974. Even extrapolating the expression
in (1) to .032 gives less than 1.99, and the proof only covers
r≤.031. This is a limit of the displayed estimate.

## Test and normalization

Use three-bit vertices 0 to 6 and differences w_ij=v_j−v_i
in real coordinates. The heavy square H is 0 to 3 and the
light triangle J is 4 to 6. A symmetric nonnegative table q
has blocks X,Y,Yᵀ,Z. The row sums of X give the heavy masses,
and row sums of [Yᵀ Z] give the light masses. Each group sums
to one. For the reference a, divide the heavy block of W in
check.cpp by its block total. Divide all other entries by the
total of the last three rows. Write m for these reference
masses and m' for the positive masses of q.

For an unordered cell e=ij with i≤j, let L_e(q) be the sum
on its directed difference within X for internal cells and
within Y for upward cells. The cost is

    z_e=q_ij²/(m'_i m'_j L_e(q)).

Zero denominators force zero entries with zero cost. Mirror
the costs for reverse cells. At budget M require all row and
directed difference sums of costs ≤M, and

    Σ_i z_ii/b_i ≤ M,       b_i=1−Σ_k z_ik²/(2M²) ≥ 1/2.

As in #8276 multiply by D₀=tr X. The circle becomes

    Φ_M=Σ_i (q_ii/m'_i)²/b_i − M D₀ ≤ 0.                            (2)

At D₀=0 all loops vanish and both tests hold.

## A lower certificate for the priced constraints

Use a test budget M of 1.998055961980 for (1) or 1.9981 for
the diagonal statement. Give the seven rows and two positive
axial labels nonnegative prices p' in that order. Write A_e
for the nine incidence indicators of cell e. A loop counts
once and an internal axis edge contributes to the corresponding
positive label. Price (2) by g>0. Write Ψ for the weighted sum
of left sides minus right sides. Any law passing at B≤M has

    Ψ ≤ −(M−B) Σ_k p'_k,                                         (3)

since the circle still passes at M. We certify Σ p'_k>.95.

Write m'_i=m_i d_i with d_i=1+s u_i, |u_i|≤1 and

    Σ_H m_i u_i = Σ_J m_i u_i = 0.

Use s=r for (1), with u=0 allowed at r=0. For the diagonal
test always use s=.013, even in the interior. At a reference
price vector p choose p'=p+s y. The change y will be selected
jointly with u. Set t_i=(a_ii/m_i)/b_i(a) at M. Use the
circle tangent

    (q_ii/m'_i)²/b_i ≥ 2 d_i t_i q_ii/m'_i − d_i² t_i² b_i.

The first term cancels the change of mass exactly. Besides
the constant −M Σ p'_k − g Σ d_i² t_i² and linear loop terms
2g t_i q_ii/m_i − g M X_ii (subtract only on H), this leaves
per cell

    P'_e z_e + C'_e z_e²,
    P'_e=A_e·p',    C'_e=c d_i² + f d_j²,
    c=g t_i²/(2M²),    f=g t_j²/(2M²) for i<j and zero for i=j.

### Cells retained in the expansion

Retain all positive reference cells, except 12 and 56 in the
diagonal test. For each retained cell the replay proposes a
positive target R_e as in #8276. In formulas for one cell put
C=c+f, P=A_e·p, T=P+2CR and T'=d_i d_j T. Completing a square,

    P' z + C' z² ≥ T' z − (T'−P')²/(4C').

The implied tangent target may be signed. Since T'>0, for
U=a_ij/L_e(a) the quadratic perspective gives

    T' z ≥ T (2U q_ij − U² L_e(q))/(m_i m_j).

All these linear coefficients are independent of u and y.
The inequality remains true when L_e(q)=0. The verifier
reconstructs the linear form directly from directed bit
differences, including the negative contributions to every
entry of each denominator. Together with the loop terms the
coefficient on each retained cell equals the marginal price
from the seven potentials π in check.cpp. This price is π_i
on loops, π_i+π_j on internal edges and π_j on upward cells.

### Other cells

* On 03, and on 12 for the diagonal test, the label in X is
  a singleton. The cost is q_ij/(m'_i m'_j). Check
  p'_i+p'_j > (1+ρ)² m_i m_j (π_i+π_j) at radius cap ρ.
  This suffices, also when the right side is negative.
* Every missing reference cross cell belongs to a wholly
  absent upward label. On each such label check

      Σ 1.1 (1+ρ)² m_i m_j/(p'_i+p'_j) < 1.

  By Cauchy the priced costs cover 1.1 times the candidate
  label mass, enough since π_j<1.1. The replay checks positive
  denominators.
* In the diagonal test discard the nonnegative cost terms
  on 56. Its marginal price is below 2.01, so allow a loss
  of 2.01 Z₅₆. No zero assumption is needed.

These checks give Ψ≥F, or Ψ≥F−2.01 Z₅₆ in the diagonal test,
where the sum over e below runs only over retained cells.

    F = Σ π_i m_i d_i − M Σ p'_k − g Σ d_i² t_i²
        − Σ_e (T'−P')²/(4C').                                     (4)

## A convex bound on the loss

At s=0 let F₀ be (4), so the last sum subtracts Σ C R².
For s≤ρ define

    H_e = T(u_i+u_j) − A_e·y − 4R(c u_i+f u_j),
    σ_k = M − Σ_e A_ek R_e,
    G·u = Σ_i (π_i m_i − 2g t_i²) u_i
          + Σ_e [2R²(c u_i+f u_j) − T R(u_i+u_j)].

Then F≥F₀−s L−s² Q, with

    L = σ·y − G·u,
    Q = g Σ_i t_i² u_i²
        + Σ_e [T R (u_i+u_j)²/4
               + (|H_e|+ρ(T+2RC))²/(4C(1−ρ)²)].

To prove this expand each penalty exactly as

    (T'−P')²/(4C') = R(T'−P') − C' R²
                    + (T'−P'−2C'R)²/(4C').

In the first two terms the quadratic coefficient is
T R u_i u_j − R²(c u_i²+f u_j²), at most T R (u_i+u_j)²/4.
In the final square the numerator before squaring is

    s H_e + s² [T u_i u_j − 2R(c u_i²+f u_j²)].

Use C'≥C(1−ρ)². This proves the claimed bound including loops.
In particular L is linear and Q convex jointly in u,y. The
signed first-order terms are combined before estimating them.
Any multiple of the marginal mass vector on either layer can
be removed from G without changing its pairing with u.

### Why 72 tests suffice

Each layer has a cube cut by one mass equation. At a vertex
at most one coordinate can be strictly between −1 and 1.
Otherwise two free coordinates could move in both directions
while preserving the equation. Enumerate the free index and
all signs on the others, solving exactly for that index. The
product gives 72 cases for this reference.

At each vertex the replay proposes y using a weighted least
squares fit to H_e, holding price 5 at zero. In the diagonal
test it includes a linear penalty for σ·y. For a convex
combination of vertices choose the same combination of their
proposals. The row and label prices remain nonnegative and
their sum stays above .95. The singleton checks are affine
and the absent upward checks convex in the prices. These tests
are made at p and p+ρy, covering all intermediate s.
Convexity therefore extends the vertex bounds to the entire
region. No claim that the proposals are optimal is required.

For the diagonal test ρ=.013. The exact check gives

    F₀−ρ L−ρ² Q > .000097

at every vertex. Thus 2.01 Z₅₆ > .000097 by (3) and (4).
For (1), ρ=.031 and the separate certified inequalities are

    F₀ > −1.5·10⁻¹¹,     L < 5.1·10⁻⁸,     Q < 7.711.

Equations (3) and (4) give (1) for B≤M. Larger budgets already
exceed (1). No combination of independently chosen endpoint
errors is needed in the first-order term.

## Reproduction

Run `sh replay.sh` with GNU C++17, 64-bit long and GMP. The
initial note gives the original fixed-price idea. The replay
uses the reference W and starting prices of #8276, including
its off-diagonal rebalancing step. Only proposing vertex price
changes uses floating point. They are rounded to multiples of
10⁻⁷ and all acceptance checks use exact rational arithmetic.
In particular the verifier checks the induced linear form,
normalization, inactive labels, price signs, price sum and loss
bounds independently of the least-squares solve. It runs with
assertions and signed-overflow checks. The analytic inequalities
and continuum argument above require mathematical review.
