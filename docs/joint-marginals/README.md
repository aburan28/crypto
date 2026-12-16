# Fixed marginals determine the entire minimizing law

For the reduced punctured-cube problem of
[#8274](https://github.com/isogeny-labs/crypto/pull/8274),
**two global minimizers with the same heavy and light marginals
coincide**. In particular a symmetry preserving the two marginal
vectors and the problem must preserve the minimizing table.
The proof allows absent labels and zero heavy loops.

At fixed positive marginals, feasibility of all three tables
together is a convex problem. Multiplying the circle constraint
by the heavy zero-label mass is the key step. We give a midpoint
estimate and exact dual certificates that allow the entire heavy
table to change.

For the marginal vectors of the rational example in
[#8267](https://github.com/isogeny-labs/crypto/pull/8267), the
conditional minimum lies strictly between **1.998055961968 and
1.998055961975**. The following neighborhoods exclude a missing
light diagonal even for laws that need not minimize anything.
The radius bounds the relative change in each of the seven masses.

| Relative radius | Budget at most | Required oriented light mass |
|---:|---:|---:|
| .00001 | 1.999 | Z₅₆ > .00003 |
| .0001 | 1.9981 | Z₅₆ > .0001 |

The global boundary interval remains 1.97 < M∂ < 1.998055961974.
The lower certificate here is local in the marginals. The global
location of the minimizer and the status of the diagonal outside
these neighborhoods remain open.

## Law and convex formulation

Use vertices 0 through 6 as three-bit vectors and differences
w_ij=v_j−v_i over the reals. H={0,1,2,3} and J={4,5,6}.
Write q as a symmetric nonnegative table with blocks X,Y,Yᵀ,Z.
Fix positive masses m=(h,l) normalized separately on H and J.
The row sums of X equal h, and the row sums of [Yᵀ Z] equal l.
Write D_w for the sum of X on a directed difference and F_w
for the corresponding sum of Y. For each unordered cell i≤j
let L_ij=D_{w_ij} within either layer and F_{w_ij} across layers.
Write

    z_ij = q_ij²/(m_i m_j L_ij),       z_ji=z_ij.

At L=0 require q=0 and assign cost zero. Require all cost row
sums and directed difference sums ≤M. Set

    E_i=Σ_k z_ik²,     b_i=1−E_i/(2M²),     p_i=q_ii/m_i.

The original circle constraint is Σ z_ii/b_i ≤ M, with b_i≥1/2
by the row bounds. Use instead

    Φ(q) = Σ_i p_i²/b_i − M D_0 ≤ 0.                            (1)

When D_0>0 this multiplies the original constraint by D_0.
When D_0=0 all loops are forbidden and both tests hold automatically.
Each cost is a closed quadratic perspective, hence convex. On the
row domain b_i is positive concave, so each term in (1) is convex.
For a conic formulation introduce majorants z with
m_i m_j L_ij z_ij ≥ q_ij², positive lower bounds b_i≥1/2 with
b_i+Σ_k z_ik²/(2M²)≤1, and variables u_i with u_i b_i≥p_i²
and Σ u_i≤M D_0. These are second-order cone constraints with
the nonnegative signs understood. Decreasing any inflated cost
to the true value preserves feasibility. Thus the formulation
also treats absent labels without division. Compactness at bounded
positive budgets follows from the linear marginals and the bounded
auxiliary variables. A feasible conditional infimum near two is
attained by passing to a converging subsequence.

## A midpoint inequality

Take two passing laws q⁺,q⁻ at the same m,M. Evaluate all barred
quantities on their midpoint, including the costs. Put
t_i=bar p_i / bar b_i and write ⟨·⟩ for the average of endpoint
values. The following estimate keeps three distinct losses.

    −Φ(bar q) ≥ Σ_i [
        ⟨(p_i−t_i b_i)²/b_i⟩
        + t_i²/(2M²) Σ_k (
            (z⁺_ik−z⁻_ik)²/4 + ⟨z_ik⟩²−bar z_ik²
        ) ].                                                       (2)

Indeed p²/b = 2tp−t²b+(p−tb)²/b. Average and subtract the
midpoint, where the last term vanishes. The linear terms cancel.
Split ⟨z²⟩−bar z² into the variance and the difference of squares.
Convexity of costs gives ⟨z⟩≥bar z, including when an endpoint
denominator vanishes. Finally ⟨Φ⟩≤0. This is an estimate in terms
of midpoint slack, with no uniform lower bound assumed on the t_i.

## Recovering the entire table at a minimum

At M=M∂ the midpoint also minimizes. By #8274 its circle binds,
both light axial edges occur, and all light loops are positive.
We also use the support rule in
[#8271](https://github.com/isogeny-labs/crypto/pull/8271)
for the endpoints and midpoint. A light edge occurs exactly when
its matching heavy label is present.

Equation (2) has left side zero. On each light row t_i>0, so
endpoint costs coincide with each other and the midpoint costs.
The same holds on any heavy row with t_i>0. On these rows b_i
is common, hence p_i is common by the first square. On all other
rows p_i is zero at both endpoints by nonnegativity. This fixes
all loops and D_0.

* On an upward label, √F_w=Σ √(h_a l_j z_aj) over its cells,
  also at zero. This determines Y.
* For each positive light edge the perspective is exact at the
  midpoint and both denominators are positive. Equality in
  Cauchy gives q⁺/L⁺=q⁻/L⁻. Equal positive costs then give
  L⁺=L⁻ and q⁺=q⁻. On an absent light edge the support rule
  forces both denominators to be zero. Thus Z, the two axial
  heavy totals X₀₁+X₂₃ and X₀₂+X₁₃, and X₁₂ are fixed.
* The remaining diagonal edge X₀₃ follows from total mass one.
  Differences on the four axial heavy edges have zero row
  sums. They alternate around the square, with equal changes
  on opposite edges. The fixed axial totals force zero change.

This proves conditional uniqueness for global minimizers. A
minimum obtained only after prescribing arbitrary marginals need
not satisfy the hypotheses used from #8274.

## A dual test on a whole marginal box

Normalize the integer table W in check.cpp by dividing X by
the heavy block total and Y,Z by the sum of the three light rows.
Call this reference a and its masses m. In this section a candidate
has masses m' with |m'_i/m_i−1|≤ρ. Its label denominators L and
costs z use the candidate law. Put A=(1+ρ)².

Take a nonnegative combination of row residuals with prices μ,
the two positive axial label residuals with prices ν, and (1)
with price g. Its value must be ≤0. Use the lower bound
2t_i p_i−t_i² b_i at each site, now with t_i≥0 fixed from
the reference. This leaves a constant

    −M(Σ μ_i + Σ ν_k) − g Σ t_i²,

linear terms 2g t_i q_ii/((1+ρ)m_i) − g M X_ii on heavy loops
and just the positive term on light loops, and for each unordered
cell a cost contribution

    P z + c z²,     c = g Σ_{incident i} t_i²/(2M²),

where P sums incident row prices and any charged axial price.
Count a loop once. At a nonnegative target r write this exactly as

    −c r² + B z + c(z−r)²,      B=P+2cr.

For positive reference denominator use u=a_ij/L_ij(a). The
candidate satisfies

    B z ≥ B (2u q_ij − A u² L_ij)/(m_i m_j).

This is the square inequality with m'_i m'_j≤A m_i m_j.
The loss on L is distributed to every cell in that directed
label of X or Y. It remains valid at L=0.

For absent reference labels there are two cases. The singleton
heavy diagonal 03 has cost X₀₃/(m'₀ m'₃), including at zero.
Use A m₀ m₃ in the denominator. On each absent upward label
the verifier checks Σ 1.1 A m_i m_j/B_ij < 1. Cauchy thus
gives Σ B z ≥ 1.1 F on the whole label, even for a candidate
that fills it.

Let K denote the accumulated constant and R the resulting linear
coefficients. Choose potentials v_i whose marginal coefficients
do not exceed R. A loop needs v_i, an internal edge v_i+v_j
and a cross cell only v_j for its light endpoint. Consequently

    0 ≥ K + Σ m_i(v_i−ρ|v_i|) + Σ c(z−r)².                       (3)

One can also retain each linear surplus times its cell mass.

For the two positive radii discard the entire nonnegative cost
contribution of cell 56 before tangent expansion. Its linear
coefficient is zero. Allow v₅+v₆<3 there and subtract 3 Z₅₆
from the right side of (3), omitting that square. The constant
and marginal terms exceed three times the stated mass threshold
in each box. This proves both strict mass bounds.

## Exact verification and limits

Run `sh replay.sh` on 64-bit Linux with C++17 and GMP. The
replay uses rational arithmetic throughout. It starts with the
row and label prices from #8271 and divides its circle price
by the reference D_0 to account for (1). It sets t_i=p_i/b_i
at the reference for the tested budget. The first pass proposes
potentials from the loop coefficients and adjusts the energy
targets to balance the off-diagonal coefficients.

Here is the adjustment rule for the reference support. Start
with r equal to the reference costs and let d be the desired
coefficient minus the current coefficient. Increasing B by
d a/(2z(a)) on a positive light edge corrects its direct
coefficient but also increases the loss charged to its heavy
label. On each positive nonzero label let s be the sum of
d a/L(a) over its unordered cells including any light edge.
For the heavy or upward cells increase B by
(d+s) a/(2z(a)). Indeed the extra denominator loss is s
because the heavy or upward entries alone sum to L(a). This
uses the orientation of increasing vertex number, which agrees
on all parallel edges here. Convert each change in B to a
change in r by dividing by 2c.

The second pass reconstructs (3) independently of the balancing
rule by enumerating directed bit differences. It lowers potentials
as needed, then checks all 28 coefficients against their final
prices. No accuracy assumption on the initial prices or the
balancing step enters acceptance.

At the exact reference masses the constant plus marginal terms
exceed 3·10⁻¹³ at 1.998055961968. At 1.998055961975 the reference
passes strictly by direct evaluation. At this upper test budget
the same constant plus marginal terms exceed −9·10⁻¹². Retaining
the square for 56 forces |z₅₆−r₅₆|<.000049, and the target
differs from .440813 by less than .000001. In addition c>.0001
on every cell, and linear surpluses exceed .09 on every zero of
the reference. Thus every passing law with those masses at this
budget satisfies

    Σ_{i≤j} (z_ij−r_ij)² < 9·10⁻⁸,
    Σ_{i≤j with a_ij=0} q_ij < 10⁻¹⁰.

The local estimates are independent of the cited global support
theorems. The uniqueness proof uses those theorems and the
analytic equality argument above. Neither the numerical replay
nor conditional uniqueness decides which marginals minimize
globally. See initial.md for the starting argument.
