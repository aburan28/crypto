# The last feasible scale at budget two

In the one-percent region of [#8283](https://github.com/isogeny-labs/crypto/pull/8283),
restrict ε to (0,.01]. Let E be the largest scale at which any
law passes budget 2. Then

    .00550653 < E < .0055145.

The lower endpoint comes from a rational law. The upper bound
excludes **all supports throughout [.0055145,.01]**. The width is
less than eight millionths. No monotonicity assumption is needed.
We have not shown that every smaller scale passes or determined
the global optimum outside the region.

## Two normalizations

Take symmetric nonnegative probability tables on the three-bit
vectors 0 through 6. A cell costs its square divided by its two
marginals and the sum of probabilities with its directed real
difference. Zero cells cost zero. With z the costs, require every
row and directed label cost sum ≤ 2 and

    Σ_i z_ii / b_i(2) ≤ 2,      b_i(B)=1−Σ_j z_ij²/(2B²).

Let ε be the light mass (sites 4–6) divided by the heavy-heavy
block mass. The original chart masses are the heavy-heavy row
sums divided by that block mass and the light marginals divided
by total light mass. Each must be within 1% relatively of its
boundary root value from [#8280](https://github.com/isogeny-labs/crypto/pull/8280).
At scales bounded away from zero all marginals are bounded below.
Costs are continuous even at zero labels since each cell is at most
its label sum. The row tests give b_i(2)≥1/2. Thus compactness
above the witness scale gives existence of E.

Use t equal to the ratio of light to heavy mass and write the table

    [ X   tY  ] / (1+t),      y_i=Σ_j Y_ij,    y=Σ_i y_i,
    [ tYᵀ tZ  ]               t=ε/(1+ε y).

Now the row sums m of [X tY] and [Yᵀ Z] each total one. Put
q=[X Y;Yᵀ Z]. For i≤j let D_w sum X+tZ by horizontal label
(adding the two block sums), or Y by upward label. Then

    z_ij=(1+t) q_ij²/(m_i m_j D_w).

### Witness

Use the 20 integer weights in check.txt, in order

    00 01 02 04 11 12 13 14 15 22 23 26 33 36 44 45 46 55 56 66.

Reflect across the diagonal, set other cells to zero, multiply
every entry touching the light layer by .00549728 and normalize
by the grand total. The verifier checks all 49 positions directly
in probability coordinates. The resulting ε lies strictly between
.00550653 and .00550655. The multiplier here precedes normalization
of the rounded blocks. The proof uses their actual totals.

### Coverage for exclusion

Set τ=.005505. Center the new masses at the certified stationary
law for t=τ described below. Two relative radii around this center
suffice for the whole original region when testing a passing law.

| t interval | radius ρ |
|---|---|
| [.0054,.006] | .0184 |
| [.006,.01] | .023 |

Indeed t≥ε/(1+ε)>.0054 in the exclusion range. For a heavy row
with original chart mass h_i we have m_i=(1−t y)h_i+t y_i.
The verifier bounds h_i<.26, m_i<.27 and light masses below .48.
By Cauchy on that row's upward cells, whose labels are distinct,

    y_i² ≤ (Σ_j z_ij) m_i max_light m_j · y/(1+t) ≤ .51² y.

For h_i in [lo,hi] and t≤end this gives

    lo(1−end) ≤ m_i ≤ hi + end(.52−hi),

since .52√y−hi y increases on [0,1]. The light masses are unchanged.
The routine cover checks both inclusions with root intervals.

## A dual at fixed heavy and light totals

Use budget M of the stationary law at τ. It exceeds 2. The row and
two positive axial prices p, loop tangents u, potentials π and
denominator prices J are as in #8283, with the changes below. The
circle residual at M is multiplied by g(1+t)D₀. Every law passing
at 2 therefore has priced residual at most −(M−2)Σ p, since
b_i(M)≥b_i(2). Write P for the sum of incident prices (each
endpoint once and the corresponding axial price if present).
On the 20 retained unordered cells let L_w sum J by label and set

    C=g Σ_endpoints u_i²/(2M²),    T=H² m_i m_j/[4(1+t)J].

Choose H so that the following expression is the coefficient of
q_ij in Σ m_i π_i + λ y. Here λ is an optional upward premium.

    H − a L_w + 1_{i=j} g(1+t)(2u_i/m_i − a M),
    a=t on Z and 1 otherwise.

In particular a cross cell targets tπ_i+π_j+λ. The loop tangent
inequality on ((1+t)q_ii/m_i)²/b_i(M), followed by

    P z+C z² ≥ T z−(T−P)²/(4C),       T z ≥ H q_ij−J D_w,

bounds the residual below by

    F=Σ m_i π_i+λ y−M Σ p−g Σ u_i²−Σ (T−P)²/(4C).

These inequalities include zero labels. The 03 singleton is paid
by its row prices. For each wholly omitted upward label the verifier
bounds the maximum positive target times Σ m_i m_j/(p_i+p_j)
by less than one, sufficient by weighted Cauchy. It uses upper
mass bounds, convexity of reciprocal prices on the direction
polytope and λ≤.000025. These checks allow arbitrary supports.

### Fixed-scale input and remainder

At t=τ, λ=0 the verifier isolates the 31-variable system of #8280
in the new coordinates. The variables are 20 cells, eight free
prices (row 5 has price zero), M and two layer multipliers.
The nine tight tests and two normalizations are supplemented by
the 20 coefficient equations above. At the root take

    u_i=(1+τ)q_ii/(m_i b_i(M)),      A_e=(P+2C z_e)z_e,
    J=A_e/D_w,                       H=2A_e/q_e,
    π_i=layer multiplier + [2g u_i(1+τ)q_ii/m_i + Σ_incident A_e]/m_i,

counting loops twice in the last sum. The inverse-Jacobian map
x ↦ x−B R(x) on the radius 10⁻³⁰ box has center correction below
a quarter radius and derivative infinity norm below 1/2. The same
procedure at t=0 reconstructs the reference masses.

At fixed τ the bound F is zero at the root and its first mass
variation vanishes. Indeed with the root table fixed, vary the
denominator masses independently. Both completed squares and the
circle tangent are tight at the root, so their slack has zero
derivative. Priced constraint variations from varying prices vanish.
The denominator derivatives are precisely the negative bracket in
the π formula times relative mass changes. Restoring the linear
target for the new masses leaves only the layer multipliers times
the changes in layer totals, both zero.

Use the cubic and squared-remainder proof of #8283 with relative
displacement s x, ‖x‖∞=1. Prices, π and J vary linearly, and each
tangent is multiplied by (1+s x_i)(1+s v_i) for linear response v.
The matching equation makes H affine. Thus the T expansion in
#8283 is unchanged since 1+τ is fixed. The verifier repeats its
72 polarized matrix tests per radius with gain .006, bounding

    F(τ,0) ≥ .006 s² − rest4 s⁴.

The argument uses the full direction polytope, independently of
whether those masses occur at τ. Adding (M−2)Σ p gives the lower
bound base computed by taking the worse endpoint in s². It is
above .00000013 in the near region and above −.000006 in the far
region. The same remainder calculation encloses R=(T−P)/(2C)
in affine arithmetic, as in #8283.

## Comparing scales without assuming monotonicity

Hold the masses fixed. Write d=t−τ and Δ for the divided difference
from τ. Keep p, π and J fixed. Keep heavy tangents fixed and light
loop H fixed. For a light loop the matching equation gives

    Δu_i = m_i [L₀+gM(1+2τ+d)−2g u_i/m_i]/[2g(1+t)].

Here unmarked right-hand quantities are at τ. With λ=0 the other
changes ΔH are π_i on Y, L_w on off-diagonal Z, gM−2g u_i/m_i
on heavy loops and zero otherwise. Put r=ΔH/H, a=1/(1+τ).
The exact identities used by the verifier are

    ΔT=T[2r−a+d(r−a)²/(1+d a)],
    Δ[(T−P)²/(4C)] = R(ΔT−R ΔC)+d(ΔT−2R ΔC)²/[4(C+d ΔC)].

The verifier retains affine mass dependence in the first terms
and bounds the last square using a positive lower denominator.
Together with the changes in g Σ u_i² this gives a secant slope
of F strictly between 0 and .5 in the near region and above .14
in the far region. Thus F+(M−2)Σ p is positive for t≥τ, since
.14(.006−τ)>.000006.

For t<τ take λ=.000016. Each upward T increases by λ U with

    U=T [2(H+d ΔH)+λ]/[H²(1+d a)].

The additional penalty divided by λ, summed over retained upward
cells, is bounded above by .32 by evaluating

    Σ U [R + (2d(ΔT−2R ΔC)+λ U)/(4(C+d ΔC))].

For ε≥c=.0055145 one has y=1/t−1/ε ≥ 1/t−1/c. The full margin
is therefore at least

    base + .5(t−τ) + λ(1/t−1/c−.32).

This decreases up to τ because λ/τ²>.5. The verifier checks
positivity there using its enclosed penalty and base. This last
step rules out a large cross total concealing a smaller t.

## Replay and scope

Run `sh replay.sh` with C++17 and GMP. The 256-fractional-bit
interval checks use outward rounding. Floating point proposes
rational response slopes only. The verifier also rebuilds the
linear targets and unexpanded penalties independently at 360
vertex and endpoint combinations. These checks supplement the
continuum proof. initial.md records the earlier plan before
changing the heavy normalization.
