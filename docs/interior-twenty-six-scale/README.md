# Positive-scale comparison at twenty-six parts per thousand

Consider the binary cube punctured at 111. For a symmetric probability
table q on the seven remaining sites, assume all marginals m are
positive. Let s_w be the mass on real directed difference w=j−i.
The costs z_ij=q_ij²/(m_i m_j s_w) vanish on absent entries. At
budget M bound each row and directed label sum of z by M and require

    Σ_i z_ii/(1−Σ_j z_ij²/(2M²)) ≤ M.

Write M* for the boundary minimum of
[#8449](https://github.com/isogeny-labs/crypto/pull/8449).
An intact coordinate face has four sites. Let U be its complement
mass. We cover the closed band [.018,.026] starting with all
ratios and light shares. Use #8493 below it.

**Every positive-marginal law passing at M* leaves strictly more
than .026 mass outside each intact coordinate face.** This extends
the exclusion of [#8493](https://github.com/isogeny-labs/crypto/pull/8493)
by about 44.4%. The unrestricted interior comparison remains open.

**Stronger band result.** On .018≤U≤.026, even passage at
M=1.998055962 is impossible. All four shards of the exceptional
orientation closed without a local exit. This part uses neither
the local theorem nor the exclusion at smaller positive scales.
By [#8280](https://github.com/isogeny-labs/crypto/pull/8280),
M*<1.9980559619682794498962229. Thus the band has a uniform
budget gap greater than 3.17·10⁻¹¹ above the boundary minimum.
Together with the closed band in #8493 the same gap holds on
[.012,.026]. The Lean theorem `closed_band_gap` composes the
two comparisons given the passage implications.

## From concentration to usable lower bounds

Permute bits to make A={0,1,2,3} the face, J={4,5,6} the light layer.
Write h_i=m_i/(1−U) and l_j=m_j/U on those respective layers. Set
x proportional to √l with unit sum, swapping low bits throughout so
x₅≥x₆. In the two pairs 01 and 23 call the larger members anchors.
Use the pair with the larger small-to-large ratio first, indexing its
anchor by 0. In list order, face site i means original site i XOR σ,
where σ is the first anchor. Then h=n/S with S=Σ n_i and

    n=(p,pt²,1−p,(1−p)t²w²)

up to exchanging the last two entries. The four shifts and two
exchange flags cover ties. Set j to the index carrying w². All
of p,t,w lie in [0,1] and 1≤S≤2.

Assume passage at H=1.998056, hence at two. In millionths write
V=10⁶U, X=10⁶m for either anchor's original mass, Y=10⁶t².
By [#8494](https://github.com/isogeny-labs/crypto/pull/8494)
the mass outside every pair exceeds 28900 millionths. The same
holds outside any singleton by containment. Both smaller members
together weigh at most t². Excluding the opposite pair, both
anchors and the opposite anchor gives

    2X > 28900−V,   Y > 28900−V,   X+Y > 28900−V.

For V≤26000 we have X>1450 and Y>2900. The smaller partner
weighs at most XY/10⁶ in millionths, hence X+XY/10⁶>2900.
If XY≤8383900 this forces X>2891, whence XY>2891·2900=8383900.
The checker uses the product floor 8.3839·10⁻⁶ in probability
units. We need no positive lower bound on w.

We can also reject entire boxes before solving for prices. Let P,Q
bound p,1−p from above, and T,Z bound t²,w² from above. Since
(1−U)/S≤1, the two smaller members together weigh at most
R=PT+TZ. Thus 10⁶R>2900 and 10⁶(min(P,Q)+R)>2900. The checker
rejects below 2899 in both tests, leaving a full millionth
for errors in at most ten operations on numbers bounded by four.

The pair test also gives 10⁶P(1+T)>2900S and
10⁶Q(1+TZ)>2900S by clearing the face denominator. Use 2899
times a lower bound on S on the right, with the same error margin.
The splitter gives p more weight near either endpoint. Only the
coverage of both halves matters to the proof.

## First cover and the singular row

On horizontal labels let p_w be the mass from A×A. Retain each
horizontal cell with factor p_w/s_w at present labels, and cross
cells only in light rows. Write e_i for the row loss and F_i for
the retained mass divided by (1−U)² on A and U(1−U) on J. By the
row and label estimates of [#8468](https://github.com/isogeny-labs/crypto/pull/8468),

    e_i² ≤ 6m_i U² on A,    e_i ≤ 2U m_i on J.

For d_i=1−F_i/h_i on A we have (1−U)m_i d_i=e_i−U m_i, so
m_i d_i≤e_i. If d_i≥0, then m_i d_i²≤4056000000·10⁻¹².

Let P be the lower bound for p or 1−p, and T,t₊ the lower and
upper t endpoints. The normalizer is at most
N=1+t₊²(p₊+(1−p₊)w₊²) since w≤1. Thus the anchor base

    B=max(2900·10⁻⁶/(1+t₊²),.974 P/N)

bounds the mass below by the partner estimate and U≤.026.
For its partner replace B by max(8.3839·10⁻⁶,B max(2900·10⁻⁶,T²)).
Thus B≤m_i for ordinary rows and B w²≤m_j for the last small
row. The first bound L₀=63700·10⁻⁶/√B on d_i or w d_j can
exceed one.

### One orientation per pair and a quadratic correction

Write m=m_i and e=e_i. Name the light masses a,b,c in an order
such that ab is a largest pair product. Put P=ab+bc+ca and
R=2P=U²−a²−b²−c². Factor √m and the square root of the cost
out of each loss term as in #8468. For the sums H₀,C₀ of the
squares of the remaining horizontal and upward factors we have

    e² ≤ 2m(H₀+C₀),   H₀ ≤ 2mU²+2ab,   C₀ ≤ Ue+P.

The horizontal factor squared at k is m_k times the squared
light label mass divided by the whole label mass, zero at absence.
The loop quotient is at most 2U² by label Cauchy. Each nonzero
light difference has at most one light pair, so its quotient is at
most 2ab. Sum with weights totaling at most one.

The upward factor squared at light site k is m_k times the
total on its label k−i. The same-edge terms sum to at most
U Σ_k q_ik ≤ Ue, since all upward mass is lost in this heavy row.
For a different light head l the required tail is j=i+(l−k).
The reverse pairing would need i−(l−k) as a tail. They cannot
both be binary sites. Thus each unordered pair contributes at
most one term m_k q_jl ≤ m_k m_l. Lean checks the orientation
property on the cube, and GMP checks the two energy inequalities
using the measured row and label budgets in the fixtures.

Completing the square gives

    (e−mU)² ≤ m(5mU²+F),   F=2(3ab+bc+ca) ≤ min(1.5U²,3R).

Indeed 3U²−4(3ab+bc+ca)=3(a−b)²+2c(a+b)+3c².
For a light triangle let xₖ⁻ be the minimum kth coordinate at its
vertices and rₖ the largest sum of the other two squared coordinates
there. By convexity of the sum of squares,

    lₖ ≥ gₖ=(xₖ⁻)²/((xₖ⁻)²+rₖ),
    R ≤ U² D,   D=max(.0001,1.000001−Σ gₖ²).

The denominator is at least 1/3 by looking at a vertex attaining
the minimum.

### Keep the opposite heavy endpoint

The largest gain near p=0 or 1 comes from retaining the label
geometry. Fix i. Include an unordered light pair {k,l} only if
some heavy j has j−i=l−k in one of its two orientations. Here
differences use the actual sites after undoing the list shift.
The same condition is equivalent to k−i=l−j. The tail j is
unique, and the two orientations cannot both occur. Call the
resulting list of triples (j,k,l) the links at i.

In the horizontal sum retain the actual weight m_j on each
nonzero quotient. In the upward sum omit the impossible pairs.
Writing a_k=m_k for a light mass, this yields

    H₀ ≤ 2mU² + 2 Σ_links m_j a_k a_l,
    C₀ ≤ Ue + Σ_links a_k q_jl.

The crucial improvement is to retain q_jl here. The upward
label l−j has mass at most U since each cell ends on the light
layer. The single entry costs at most two. Thus

    q_jl² ≤ 2 m_j a_l U,     q_jl ≤ a_l.

This reduces the upward contribution when the opposite tail
is small. In particular the bound tends to zero with m_j
even for two large light shares. The order matters. In the
stored link (a,b,k,l) use l as the head for i=a and k for i=b.

Let M_j be the upper numerator of heavy site j divided by
1+t₋²(p₋+(1−p₊)w₋²), a lower bound for S. Let b_k be the
upper share from the largest x_k² and the two other lower
squares. Then q_jl ≤ U min(b_l,√(2M_j b_l)).

### Using the whole upward label

For a fixed upward label of mass s, single out the entry q=q_jl
with endpoint product A=m_j a_l and cost z. Write B′ for the
sum of all other endpoint products on the label, including
those whose entries vanish. Cauchy on the remaining entries gives

    q²=zAs,      (s−q)² ≤ (2−z)B′ s.

Multiplying by B′ and A respectively and adding yields

    A(s−q−B′)²+B′[(q−A)²−A(A+B′)] ≤ 0.

Hence (q−A)²≤A(A+B′) when B′>0. At B′=0 the label has
q=s and q≤2A, so the same conclusion holds. This proof
also covers s=0. For label k−i the list of other entries is
exactly the links with first light index k. Compute

    P_ik = M_i b_k + Σ_{links from k} M_j b_l,
    X_jl = M_j b_l,
    Q_jl = min(b_l,√(2X_jl),X_jl+√(X_jl P_ik)).

Then A+B′≤U P_ik and q_jl≤U Q_jl. In particular, whenever
0<X_jl≤P_ik<1/2 the last expression is strictly less than
√(2X_jl), since its square is at most 4X_jl P_ik.

### A shared allowance at each light head

For fixed i and l, the links arriving at l have distinct tails
j. Indeed k is determined by i,j,l. By symmetry the sum of their
q_jl is at most the marginal a_l. In particular multiple contacts
cannot each use the entire allowance. Grouping by l gives

    R_l = Σ_{links to l} b_k Q_jl,
    P_l = max_{links to l} b_k,
    Σ_{links to l} a_k q_jl ≤ U² min(R_l,P_l b_l).

The maximum for an empty group is zero. For example at i=3
in physical coordinates, the links (j,k,l)=(2,5,4) and (1,6,4)
both use head 4. If the two separate caps equal b₄, the new
bound replaces their coefficient b₅+b₆ by max(b₅,b₆).
The horizontal charges still use each link individually. Set

    E_i = 10⁻⁶ + 4 Σ_links b_k M_j b_l + 2 Σ_l min(R_l,P_l b_l),
    J_i = min(1.5,3D,E_i).

### Charging the largest light share

Let α=min(1,10⁻⁶+max b_k). The loop quotient is at most
2Σ a_k²≤2αU². The same-edge upward contribution is at
most αUe. These refinements apply to both the global and
the link estimates, giving

    e² ≤ m(4αmU²+2αUe+U² J_i).

For d_i≥0 we have e≥mU. Subtract 2mUe and add m²U².
The remaining linear term −2(1−α)mUe is at most
−2(1−α)m²U². Consequently

    (e−mU)² ≤ m((6α−1)mU²+U² J_i).

For an ordinary row set v=1 and for the last row set v=w.
By (1−U)m d_i=e−mU, Bv²≤m and v≤1, the positive deficit
satisfies ((1−U)v d_i)²≤U²(6α−1+J_i/B). Thus in all cases

    v d_i ≤ L=min(L₀,.02669405√(6α−1+J_i/B)).

Indeed 6α−1≥1, .02669405>.026/.974 and a nonpositive
deficit needs no correction. This reduces the constant 5 to 1
in the limit of equal shares and tight boxes, up to the padding.

In the unpriced version multiply ordinary left sides by max(0,1−L), valid since d_i≤1.
When T and the lower endpoint
W of w are both at least 1/4, divide the last small equation by w
and use max(0,1−L/W). The raw factor can now be negative.
Indeed w d_j≤L implies d_j≤L/W, and F_j≥0 gives d_j≤1.
The clipped factor therefore lies between zero and 1−d_j.
Otherwise keep the equation undivided and subtract L times the
uncorrected S at each sampled corner.
The following estimates strengthen these basic row inequalities.

Here is the interpolation calculation for the undivided form.
Sample endpoints independently at means p,t,w. Let R be the second
moment of the sampled t and Y the third moment of the sampled w.
Let E,D be one quarter the squared t,w widths, respectively,
and b the upper w endpoint. For a variable with endpoints a,b and
mean m the variance is (m−a)(b−m) and the third moment minus m³
is (m−a)(b−m)(a+b+m). Hence

    t²≤R≤t²+E,    Y≤b³,    Y≤w³+3bD.

The excess of the expected last left side w+pRw+(1−p)RY
over wS is at most

    b [E(p+(1−p)b²)+3D(1−p)t²].

This is precisely the correction in anchor.cpp before subtracting
L times the sampled S. Its mean normalizer is

    1+pR+(1−p)R E[w_sample²] ≥ S

by independence and the two second-moment inequalities. Hence the
corrected expectation is at most wS−LS≤wS(1−d_j). The saving
over a flat subtraction of 2L is L times the gap between two and
the mean normalizer, nonnegative on every box.
For the ordinary sum the correction is E(p+(1−p)b²)+D(1−p)t².
The first cover uses these moments near zero. In the divided case
sample at means p,t²,w² and use the upper chord of 1/w in w².
As in #8325, the square-root tangents increase the right sides in
expectation. The Lean proofs include both moment identities and
their composition with the additive loss at the singular row.

## Two refinements of the loss estimate

The first cover uses both refinements of #8491 as in #8493. It minimizes over
head prices before computing the loss and takes the minimum of L₀
and the linear-term bound below for L.

### Intermediate prices for a shared head

Fix l. For every nonnegative price p, write a_k=pU+(a_k−pU).
Charge the first term to the common marginal and positive remainders
to the individual contact caps. Then

    Σ_{links to l} a_k q_jl ≤ U² (p b_l + Σ (b_k−p)₊ Q_jl).

The choices p=0 and p=P_l recover the two prior bounds. This
piecewise linear right side takes its minimum at zero or a listed
weight b_k. With two incoming weights x>y>0, individual caps X,Y
and shared allowance M, taking p=y gives yM+(x−y)X. This is
strictly below both xM and xX+yY when X<M<X+Y. The GMP audit
enumerates all three light prices at each head, checking the actual
weighted incoming mass against the minimum and comparing it with
the prior joint bound.

### Retaining the linear term

Set z=(1−U)d_i, A=1−α, K=6α−1 and j=J_i/B. Substitute
e=m(U+z) directly into the energy estimate. After cancelling m,

    m(z²+2AUz) ≤ mKU²+J_i U².

Multiplying by v²/m and using Bv²≤m yields

    (vz)²+2AvU(vz) ≤ (Kv²+j)U².

For 0≤v≤1, take

    T=max(√j, √(K+j+A²)−A).

At v=0 and v=1 we have Kv²+j≤T²+2AvT. Convexity gives the
same inequality throughout the interval. If vz>UT, subtracting
the two quadratic expressions gives a contradiction because
(vz−UT)(vz+UT+2AvU)>0. Thus v d_i≤.02669405 T. When α<1
both candidates are strictly smaller than √(K+j), as K≥1.
The case v=0 is included even though the physical point is positive.

In Lean, `head_price` and `head_strict` handle the intermediate
price. The proof of `linear_loss` uses `retain_linear`,
`transport_linear`, `endpoint_envelope` and `compare_linear`.
`strictly_smaller` verifies the strict comparison with the older
root. The GMP test checks both endpoint conditions and the
interpolated inequality at 65 weights for each of 833 parameter pairs.

## Spending part of the complementary row in the first cover

Write r=(h,l) and G for the complementary output defined in the
signed comparison below, at the original costs. Put a=U/(1−U),
b=.018 and θ=1−b/a. Throughout this band 0≤θ≤.326. From
(1−U)F+UG=r we obtain the exact identity

    F+bG=(1+b)r−θ(r−F).

On the light layer the loss estimate e≤2Um gives r−F≤ar.
Since θa=a−b, we have F+bG≥(1+2b−a)r≥1.00930r. Thus even
a light coordinate tending to zero needs no division in the code.

For an ordinary heavy row use F+bG≥r max(0,1.018−.326L).
In the divided last row with W the lower w endpoint use L/W in
place of L. In the undivided last row use

    w(F+bG) ≥ r(1.018w−.326L).

Multiply the corrected wS constant by 1.018 and subtract .326L
times the sampled S. The moment estimates above apply separately
to these two terms. All inequalities include negative deficits.

For the complementary terms write D for the geometric mean of
two loop costs, C for a cross-edge cost and Z for a horizontal
edge cost. Let v=w on the undivided last row and v=1 otherwise.
Set B′=BW² in the divided last row and B′=B elsewhere. Then
B′v²≤m_i≤n_i/S. Use the blend on a heavy row when the computed
B′ is at least .0001, retaining the unpriced inequality otherwise.
This avoids any large coefficient from a tiny denominator.

In S v G_i/h_i the loop and same-edge terms have the form
S v l_k (D(i,k)+C(i,k)). In S x_k G_k/l_k on the light layer
they are S x_k l_l (D(k,l)+Z(k,l)), omitting Z for k=l.
Replace each l by its upper bound and use the sampled S v or
S x_k. This increases the coefficients in expectation. Indeed
the light sample is independent, the squared chart is exact for
S, and in the undivided chart E[w_sample S_sample]≥wS follows
from the lower second and third moments.

For a link (i,j,k,l) incident to heavy i in either order the two
geometric means in slots 44+r and 61+r for link number r have
the same coefficient in S v G_i/h_i. Bound it by

    S v √(n_j l_k l_l/n_i) ≤ √(N n_j⁺ b_k b_l/B′),

where n_j⁺ bounds n_j and b_k,b_l bound the shares. Square,
use B′v²S≤n_i and then S≤N. This bounds the whole link without
sampling a reciprocal. The first cover subtracts b times all these
upper contributions from its left-minus-right residual.

The Lean lemmas from `blend_fraction` through `blend_threshold`
prove the row algebra, clipping, link bound, moment comparisons
and coefficient range. `linear_endpoints` and `price_local` supply
the square-root and positive-part steps of the two refinements.
The theorems `blend_band_heavy` and `blend_band_light` derive the
priced inequalities from row balance and loss bounds. Given
interpolation for each row, `blend_exclusion` transposes the
finite sums to contradict strict negativity at every corner.

## Sharp price bound for a single row

Here is a separate consequence of the complementary row identity.
The executable cover above uses the fixed price .018 where enabled.
The following result describes all nonnegative prices for the
relaxation of one row. No feasibility of the endpoint examples as
whole tables is asserted.

Let 0<l≤a≤A be the odds interval, with l=9/491 and A=13/487
on the new band. Write r for the target and suppose

    F+aG=(1+a)r,    F,G,r≥0,    r−F≤Dr,    0≤D≤1.

Clip D at one if necessary. For any p≥0 the exact minimum over
these constraints, allowing a to vary, is

    F+pG ≥ r min(1+l, 1−D+p(1+D/A)).

For r=1 the two values are attained at (a,F,G) equal to
(l,1+l,0) and (A,1−D,1+D/A), respectively. Scaling gives
witnesses for any r, including zero.

The price at which the two bounds meet is b=A(l+D)/(A+D).
It lies in [l,A] and is increasing in D. First prove
F+bG≥(1+l)r. If a≤b this follows from G≥0. If b≤a then
(a−b)D≤a(b−l), by equality at A and affinity in a (also
valid at b). Hence

    a(F+bG−(1+l)r)=a(b−l)r−(a−b)(r−F)≥0.

For p≥b this proves the assertion immediately. For p≤b put
g=1+D/A. If G≥gr use F≥(1−D)r. Otherwise subtract
(b−p)G≤(b−p)gr from the bound at b and use bg=l+D.
This proves the formula and also gives the least price supporting
the full factor 1+l. The proof never divides by a light coordinate.

For light rows D=A suffices and b=(l+A)/2. With rounded constants
one obtains F+.022512G≥1.018329r. Indeed 0≤G≤2r and
.018329≤a≤.026695. At low odds discard the excess price and at
high odds subtract at most twice the price shortfall times r.

In Lean, `full_price`, `price_minimal`, `row_support` and
`row_support_witnesses` prove the statements for the relaxation.
`band_midpoint` gives the rounded light inequality. The GMP test
checks 70,785 exact rows and 353,925 price inequalities, sampling
both sides of the intersection and the intersection itself.

## Nested covers

The table gives the stopping window for each successive program.
The columns for t,w,x₆ are lower bounds and the column for x₅
is an upper bound.

| Program | p | t | w | x₄ | x₅ | x₆ |
|---|---|---|---|---|---|---|
| anchor.cpp | [1/4,3/4] | 5/8 | 1/2 | [13/64,5/8] | 21/32 | 0 |
| center.cpp | [7/16,9/16] | 7/8 | 13/16 | [5/16,1/2] | 29/64 | 1/8 |
| sharp.cpp | [15/32,17/32] | 15/16 | 7/8 | [23/64,29/64] | 27/64 | 11/64 |
| window.cpp | [31/64,33/64] | 31/32 | 15/16 | [3/8,7/16] | 13/32 | 3/16 |

The first starts with the full ratio cube times the ordered light
triangle. Each later cover starts at a superset of the preceding
window. Every vertex must exceed the same inherited cap for a
triangle to be discarded on that basis. Window exits require
containment. Otherwise prove strict exclusion or check both children.

With common nonnegative equation prices λ the row weights are
Sλ_i/h_i on A and S x_j λ_j/l_j on J in the divided charts. Set
P=Σ_A λ_i, a=U/(1−U).

## Signed comparison from the second stage

Use the signed estimate in center.cpp, sharp.cpp, window.cpp
and check.cpp. No program permits a local theorem exit.
The first stage used only passage at H.

Assume passage at M=1.998055962. Scale costs by
c=H/M. By homogeneity they pass at H and the outputs scale by c.
Use δ=1.9·10⁻⁸<c−1.

By #8493 it suffices to treat U>.018. We include the left endpoint
for the stronger band result. Set r=(h,l). In the
horizontal square-root expansion replace each label's heavy sum
by the corresponding light sum, and credit cross products to
heavy rows instead of light rows. Denote this output by G. The
row identity and signed upper bound from
[#8466](https://github.com/isogeny-labs/crypto/pull/8466) are

    (1−U)F+UG = r,
    r−cF = a(cG−r)−(1+a)(c−1)r ≤ a cG−(a+δ)r.

Bound weighted cG above by B using the same five directed links and
positive cost coefficients as #8466. Use upper component bounds
in numerators and lower ones in denominators of root ratios. For
l_i use the largest x_i² divided by that square plus the other two
lower squares. For weighted r use the lower bound

    L = (Σ n_i⁻)(P + Σ_J x_j⁻ λ_j).

For the corrected negative weighted residual f, check strict
negativity of f+aB−(a+δ)L at both endpoints of
[.018329938900,.026694045175] for every corner. These endpoints enclose
a. The same equation prices apply to all corners and both endpoints.
The expression is affine in a. Its expectation would be nonnegative
at a passing point by the interpolation and row identity above.

All five programs check negative objectives k+f·X on necessary
cost inequalities DX≤g. With nonnegative prices v they require

    −k > v·g + 2 Σ_i max(0,f_i−(vᵀD)_i).

This charges the worst deficit on each slot in [0,2]. The row and
label tests, circle tangents, loop squares and geometric mean
bounds are unchanged. Prices and directions can be proposed
numerically. The acceptance check is integer arithmetic. More precisely, let u
denote the positive grid unit (10⁹ or 10¹⁰), p the rounded
nonnegative prices, A≤uD and b≥ug the padded matrix and right
side, t and v upper bounds on u² times the objective constant
and vector f.
The check rejects feasibility when

    t + p·b + 2 Σ_j max(0,v_j−(pᵀA)_j) < 0.

The zero column of D vanishes. The constant in slot zero of
the objective therefore enters with the opposite sign on the
left in the C++ comparison. The Lean theorem `matrix_certificate`
derives strict negativity for any feasible X, including the
transposition of the two finite sums.

For the dynamic circle cut put r_i=√z_ii, d_i=1−Σ_j z_ij²/(2H²)
and h'_i=r_i²/d_i. At a passing law d_i≥1/2 and Σ h'_i≤H.
For any direction x, Cauchy gives (Σ x_i r_i)²≤H Σ x_i² d_i.
Replace each square z_ij² in the right side's subtraction with
2t_ij z_ij−t_ij² at any tangent point t. After multiplying by
2H this is `dynamic_circle`. The loop matrix is rrᵀ, so every
direction gives a nonnegative quadratic form. Positive reciprocal
pairs yield the geometric mean cuts. These facts allow numerical
choices of directions and tangent points.

In check.cpp for case 7 the first 16
branch decisions from depth 26 encode a path P. Take the top two
bits of 2654435761 P modulo 2³² to assign a worker at depth 42.
Geometric splits depend only on the region. For every point fix a
consistent path. Its assigned worker must certify an ancestor or
the assigned subtree independently of the other workers.

## Arithmetic and review

Use binary64 nearest arithmetic without contraction as in
[#8464](https://github.com/isogeny-labs/crypto/pull/8464).
Each bisection increases the dyadic denominator exponent by at
most one. Starting exponents at most 1,7,5,6,5 plus at most
52,46,46,42,44 splits respectively stay within 53. The signed
integer check pads outward by five units on the 10⁹ grid, or
10¹⁰ in case 7 of check.cpp.

In the first cover L₀<23 and W≥.25 when dividing. The lower
share calculation has denominator at least 1/3. Upper shares use
nonnegative terms and a positive numerator since the triangles
are nondegenerate. For the clipped contact, the square root acts on nonnegative products. It halves the relative error up to rounding at positive inputs and is exact at zero. All nonzero coordinate squares are at least
2⁻¹⁰⁶. The sums for E_i and the collision term have fewer than
400 roundoffs each, with exact dyadic differences from one,
positive denominators and nonnegative products and sums. Before
the final subtraction or padding the sums are at most 30 and 3
respectively. The label product sums have at most three terms. The new normalizer uses only nonnegative terms with exact dyadic subtraction from one. In 6α−1 the subtracted expression stays at least one. The error in each padded sum is below 10⁻¹¹, absorbed by the 10⁻⁶
addition. For the remaining base, root and division paths the
positive factors use fewer than 40 roundoffs. Min, max and
clipping preserve absolute error bounds. With S≤2 and L/W≤92
the additional error per row constant is below 10⁻¹¹. This costs
at most .01 grid unit before rounding.
For the intermediate prices, subtracting shares costs less than
10⁻¹⁴ in absolute error even near equality. Each head has at most
three terms bounded by one, well within the stated padding.
For the new root K≥1 and 0≤A≤2/3 give √(K+j+A²)−A≥1/3.
Thus the subtraction amplifies relative error by at most five.
In the blended branch B′≥.000099 even allowing for rounding,
so the link root is below 143. Its positive product and division
use fewer than 100 roundoffs including the inputs. After the .018
factor the error per extra slot is below 10⁻¹¹, including the
addition. This costs at most .01 unit on the first cover grid.

In all signed charts n_i≥25/1024, n_i≤3/4, S⁺≤3 and x₄≥13/64.
In particular every share denominator is at least (13/64)².
The divisors in the analytic weights are positive at the original
point. After cancellation no corner operation divides by x₆.
A zero numerator yields an exact zero share.
Each root ratio is below six, each upper share at most one,
each link has its own slots and prices are in [0,1]. Thus
before scaling, the added terms per slot have absolute sum below
100. The bound with 500 roundoffs in #8466 gives less than
10⁻¹¹ before multiplication by a. Including endpoint rounding
and final additions the total extra error stays below 10⁻¹².
Even on the finer grid the inherited 4.47 units, .5 for nearest
rounding and .01 extra fit inside five.

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP,
and GNU xargs. The separate GMP audit checks the anchor floors,
54,145 centered quadratic tests, 128 loss fixtures and 57,344 exact row identities
and 163,840 squared link comparisons
on positive-scale tables including sparse supports and both
off-face endpoints across four signed domains. It also sums all eight corners in 100,096
rational boxes, including 46,308 divided tests with zero factor.
Each kernel checks 2,048 label and
interpolation examples. The final kernel additionally checks
14,336 complementary rows by grouping the table directly.

Run `lean TwentySixScale.lean` under Lean 4.35.0. The module proves
the product bound, reflected link rule, orientation uniqueness,
directional and global energy estimates, loss conversion, corner
filters, clipping and third-moment corrections. In particular
`chart_exclusion` composes the weighted row balance, the budget
margin and the endpoint tests for any finite lists of rows and
corners, given the interpolation and coefficient bounds. The
lemmas `head_tail_unique`, `head_budget`, `head_min` and
`shared_charge` handle the shared marginal. `center_cancel`,
`joint_root` and `joint_loss` prove the square-root estimate.
The lemmas `label_split`, `projection_square`, `lone_contact`
and `projection_box` derive the entry cap. `norm_ceiling` and
`norm_base` justify the local mass bound. `shared_energy`,
`reduced_center` and `share_loss` handle the largest light share.
GMP reconstructs links by ternary differences, checks total
arrivals at each head and uses integer square roots rounded up
on a 10⁻¹⁶ grid with the measured label budget K. It verifies
(2q−KA)²≤K² A(A+B′) by enumerating all entries on the label.
The scaled barycentric formula `chart_triangle` and the kernel
check `exact_starts` describe the five starting triangles.
The lemmas `signed_denominator`, `normalized_range`, `signed_share`
and `zero_share` justify the share bounds down to x₆=0.
The module also proves
interval and triangle subdivision coverage, the worker range,
the matrix certificate given outward padding and the dynamic
supporting inequalities above. The repository axiom audit passed
200 declarations, including 194 named theorems, with no failures or trusted native proofs.
The table-to-chart construction, the concrete traversal of boxes,
floating-point error analysis and cited results remain external.

All eight orientations passed each of the four preliminary covers.
They recorded 281,505, 77,066, 31,567 and 17,330 strict exclusions.
The eleven final jobs recorded 6,671 terminal visits including
3,168 in case 7. Terminal counts include inherited cap exits and
repeated upper branches. We ran the components separately, checked
all eleven zero local counts and compared the combined output in
replay order. All 58 lines matched check.txt.
Counts can vary with numerical search.
