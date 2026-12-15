# A determinant test and quantitative rigidity on the light triangle

For the punctured-cube boundary problem of
[#8269](https://github.com/isogeny-labs/crypto/pull/8269),
one can eliminate all three light masses. At budgets M≤2,
the three light equations reduce to **one determinant inequality**
in the heavy masses and the cost variables. This is an existence
criterion, with a possible decrease in costs during reconstruction.

The main quantitative input is a uniform bound on each two-site
principal submatrix. It gives the following restrictions for
**every** passing reduced law at M≤2, including every minimizer.

* The right-angle vertex 4 has light share above 3/53. Vertices
  5 and 6 each have share above 1/126.
* Each light vertex sends more than .004 of the total light mass
  to other light vertices. The positive off-diagonal light edges
  connect all three vertices.
* The normalized light matrix has simple top eigenvalue one.
  Its other eigenvalues are in [−1/√2, .94).

The boundary interval remains **1.97 < M∂ < 1.998055962** by
[#8269](https://github.com/isogeny-labs/crypto/pull/8269)
and [#8267](https://github.com/isogeny-labs/crypto/pull/8267).
These are structural restrictions. We do not prove 1.99 or a new
bound on interior laws.

## Variables and criterion

Use the bits of 0 through 6 as real vectors. Write H={0,1,2,3}
and J={4,5,6}. Fix heavy probabilities h_a>0 summing to one
and symmetric nonnegative costs z on all seven sites. Write
w_ij=v_j−v_i, d_i=√z_ii, R_i=Σ_j z_ij and E_i=Σ_j z_ij².
At 0<M≤2 require the row and directed difference sums of z to
be at most M, and require

    Σ_i d_i²/(1−E_i/(2M²)) ≤ M.                                   (1)

Define the nonnegative heavy label roots and the heavy equations by

    s_w = Σ_{a,b in H, w_ab=w} √(h_a h_b z_ab),
    Σ_{b in H} s_{w_ab} √(h_a h_b z_ab) = h_a.                     (2)

For j,k in J form three matrices

    Q_jk = s_{w_jk} √z_jk,
    U_wj = Σ_{a in H, w_aj=w} √(h_a z_aj),
    K = Q + UᵀU,                 C = tr(UᵀU) = Σ_{a,j} h_a z_aj.

There is at most one summand in U_wj. K is the matrix L/S of
#8269. In particular the off-diagonal entries of the Gram term
retain exactly the cross-label coincidences.

**Criterion.** A reduced law passes at M if and only if some
h,z as above satisfy

    det(I−K) ≤ 0.                                                 (3)

A negative determinant can be handled by rescaling the light
and cross costs. To keep all positive-label costs fixed, use
equality in (3). In that case the light shares are the diagonal
of adj(I−K) divided by its trace.

## Uniform deletion certificate

For each j let P=J without j and put

    δ_4=.060,     δ_5=δ_6=.008.

We prove for all candidate h,z satisfying the cost constraints
and (2), even before (3),

    C + λ_max(Q_PP) < 1−δ_j.                                     (4)

Here PP means the principal submatrix on P. The proof at M=2
below suffices by monotonicity. Since UᵀU is positive semidefinite
with trace C, (4) also bounds λ_max(K_PP) by 1−δ_j. Interlacing
gives λ₂(K)<.94. Thus (3) is equivalent to ρ(K)≥1 by symmetry
and nonnegativity. Moreover a reducible K has spectral radius
strictly below one, since each component then fits inside a pair.
Every matrix meeting (3) therefore has a simple Perron root and
a strictly positive unit Perron vector x.

For the lower spectral endpoint, summing label inequalities
weighted by s_w² gives

    Σ_{a,b in H} s_{w_ab}² z_ab + ‖Q‖²_HS ≤ M,

since Σ s_w²=1 by (2). The heavy matrix with entries
s_{w_ab}√z_ab has unit eigenvector √h with
eigenvalue one by (2). Hence ‖Q‖²_HS≤1. If Q has a negative
eigenvalue, its Perron root is at least the magnitude of that
eigenvalue. Thus λ_min(Q)≥−1/√2, which persists on adding UᵀU.

## Reconstruction and rigidity

In an actual reduced law, X is a symmetric heavy probability
table with row sums h. Write Y for the heavy-to-light block and
Z for the symmetric light block, with column sums of Y plus
row sums of Z giving the positive light probabilities l.
The costs on X,Y,Z are the squared entries divided by the two
endpoint masses and the label mass. The label mass comes from
X for X and Z, and from Y for Y. Zero cells cost zero, including
on missing labels. Expanding the row sums as in #8269 gives (2)
and K√l=√l. This proves necessity.

Conversely put α=1/ρ(K) if (3) holds. Multiply costs on J×J by
α² and costs between H and J by α, leaving heavy costs fixed.
These changes preserve (1),(2) and all local bounds, and replace
K by αK. Use the scaled variables from here on. Put l_j=x_j²,
f=Ux and form

    X_ab = s_{w_ab} √(h_a h_b z_ab),
    Y_aj = f_{w_aj} x_j √(h_a z_aj),
    Z_jk = x_j x_k Q_jk.

X has the required row sums. The light mass equation follows
by multiplying Kx=x entrywise by x. X and Y have label sums
s_w² and f_w² respectively. On positive labels the resulting
costs agree with the scaled costs. A zero root forces its cells
to vanish, so any unused costs can be dropped. This includes Z
when X lacks a difference. For ρ(K)=1 the adjugate formula
follows by diagonalizing I−K, since its other two eigenvalues
are positive.

For a passing law take x=√l. Restrict x to P and use (4).

    l_j(1−K_jj) = x_Pᵀ(I−K_PP)x_P > δ_j(1−l_j).

This yields the claimed share floors. For the internal flows
write b=xᵀQx and o_j=Σ_{k≠j} Z_jk. Then b≥1−C, so
λ_max(Q_PP)<b−δ_j. In particular Q_jj<b−η_j, where
η_j=max_{k≠j} δ_k. Expanding x_PᵀQ_PP x_P gives

    b−2o_j−Z_jj < (b−δ_j)(1−l_j),
    2o_j > δ_j(1−l_j)+η_j l_j.

Both coefficients are at least .008. No vertex is isolated,
which implies connectivity on three sites.

## How to verify (4)

The native checker adapts the two-site relaxation of
[#8266](https://github.com/isogeny-labs/crypto/pull/8266).
Keep all heavy costs and each heavy row's cross sum C_i, so
C=Σ h_i C_i. Keep just the two selected light loops and their
connecting edge. Index these light sites locally by 4,5.
A nonnegative top vector of Q_PP is proportional to (1,r)
after ordering, 0≤r≤1. This covers ties and zero coordinates.

If the pair is axial, call that direction vertical. Index the
heavy square with vertical pairs 01 and 23. Choose their order
and orientation as in #8266 so the raw masses n are

    (p, p t², 1−p, (1−p)t²w²)

or the same with the last two swapped. Normalize by S=Σ n_i.
Indeed p is the share of the first anchor among the two heavier
endpoints and t,tw are the square roots of smaller-to-larger
ratios in decreasing order. Denote the smaller site of the second
pair by k. Set y_k=w, other y_i=1. Let m_i=p or 1−p according
to pair and β_i indicate the smaller site of each pair. Then
n_i=m_i y_i² t^(2β_i). Equation (2) gives the four heavy rows

    y_i S = y_i Σ_a n_a d_i d_a + y_i Σ_{a≠i} n_a z_ia
          + (1−m_i)t^(2−2β_i)(Π_{a≠i} y_a)(√(z_01 z_23)+√(z_02 z_13)).

This follows by expanding the label roots and multiplying by
y_i S/h_i. The two repeated nonzero differences involve all four
indices. The negation of (4) gives a fifth row with τ=1−δ_j,

    τ(1+r²)S ≤ (1+r²)Σ_i n_i C_i + Σ_i n_i(d_i d_4+r²d_i d_5) + 2r B.

For an axial pair B=pt√(z_01 z_45)+(1−p)tw√(z_23 z_45).
For a diagonal pair B=√(n_a n_b z_ab z_45) for either ab=03
or 12. Bound √(n_a n_b) above by √(p(1−p)) times t in the
first orientation and times one in the second. Use
(pv+(1−p)/v)/2 for the square root with positive v fixed per box.
The diagonal mixed product √(z_ab z_45) is at most one by its
joint label bound. Its AM bounds use z_03+z_12 in place of z_ab.

Use exactly the static constraints of #8266 for axial pairs.
For diagonals remove z_45 from the vertical label bound and
replace the mixed products as above. Specifically, impose row
bounds on the heavy rows and truncated light rows, both heavy
axis label bounds and the indicated shared-label constraints.
Use 2√(ab)≤u a+b/u at the positive parameters in `setup`.
With six retained loop variables, weighted Cauchy in (1) gives

    (Σ a_i d_i)² + Σ a_i² E_i/4 ≤ 2 Σ a_i².

Use the tangents 2qz−q² to lower-bound each squared cost at the
targets in `setup`, including three cross terms per heavy row.
For each heavy subset A also impose

    Σ d_i² + Σ_{i in A} [.075 d_i²−.07(2−R_i)] ≤ 2.

Indeed E_i≥R_i²/7. The tangent of 1/(1−R²/56) at two suffices
when d_i²≤.8, since .8 times its slope is below .07. Otherwise
E_i≥d_i⁴>.64 gives the bonus. Dropping the third loop is safe
in both families.

### Cover and arithmetic

Subdivide the unit box in p,t,w,r. Draw its endpoints independently
with means at the given point. Right sides increase weakly in
expectation by affinity in p and separate convexity otherwise.
For upper endpoints T,U of t,w and quarter squared widths e_t,e_w,e_r
put G=e_t[p+(1−p)U²]+e_w(1−p)t². Subtract G from S in the heavy
left sides except at k where we subtract U[G+2e_w(1−p)t²] from wS.
Use τ[(1+r²)(S−G)−e_r(1+T²)] in the fifth row. The corrections
bound the growth in expectation by independence, the variance
bounds and E[w³]−E[w]³≤3U Var(w). Thus one nonnegative combination
of left-minus-right residuals positive at all 16 corrected corners
excludes the whole box.

Search only proposes multipliers. For each corner with negative
combination c₀+c·X and static inequalities AX≤b, the independent
acceptance test uses nonnegative prices u and checks

    −c₀ > u·b + 2 Σ_j max(0,c_j−(uᵀA)_j).

All slots lie in [0,2]. Prices are quantized in units of 10⁻⁹.
Round c,b upward and A downward with two units of padding after
nearest rounding. Accumulation uses signed 128-bit integers with
at most 520 constraints and prices at most 100. Skipped static
zeros are structural. Use IEEE binary64, nearest rounding and
no contraction or fast math. Treat clamped multipliers and
positive AM parameters as exact binary values. Endpoints are
dyadic through depth 48. Expanding the coefficient formulas
including the weighted sum gives fewer than 200 terms per
coefficient with magnitude at most 100 and fewer than 200
rounding steps per path. AM factors and reciprocals are below
17. The scaled absolute error bound
10⁹·200·100·201·2⁻⁵³ < .45 fits the padding. Both children must
pass at each subdivision. The depth guard fails closed.

Run `sh docs/light-perron/replay.sh` with GNU C++17, 64-bit long
and GMP. The signed-overflow replay covers four cases (6,235 boxes in our run) and checks
2,048 asymmetric laws by direct label sums. An exact fractional
audit uses the #8267 witness. Conjugating K by the diagonal of x
gives a rational row-stochastic matrix whose ij entry is

    (Z_ij + Σ_{a,b with w_ai=w_bj} Y_ai Y_bj/F_{w_ai}) / l_i,

where F is the upward label mass and zero terms are omitted.
The audit checks the two-site bounds, shares and determinant
signs at scale one and on both sides at 1±.0001. The perturbed
scales test the sign calculation only. Samples are separate
from the continuous proof.
