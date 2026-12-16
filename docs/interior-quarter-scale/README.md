# Positive-scale comparison at one part in 4,000

Consider the binary cube punctured at 111. For a symmetric probability
table q on the seven remaining sites, assume all marginals m are
positive. Let s_w be the mass on real directed difference w=j−i.
The costs z_ij=q_ij²/(m_i m_j s_w) vanish on absent entries. At
budget M bound each row and directed label sum of z by M and require

    Σ_i z_ii/(1−Σ_j z_ij²/(2M²)) ≤ M.

Write M* for the boundary minimum of
[#8449](https://github.com/isogeny-labs/crypto/pull/8449).
An intact coordinate face has four sites. Let U be its complement
mass. We treat 0<U≤.00025, starting with the full parameter domain.

**Every positive-marginal law passing at M* leaves strictly more
than .00025 mass outside each intact coordinate face.** This extends
the exclusion of [#8473](https://github.com/isogeny-labs/crypto/pull/8473)
by a factor of 2.5. The unrestricted interior comparison remains open.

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
By [#8474](https://github.com/isogeny-labs/crypto/pull/8474) and [#8469](https://github.com/isogeny-labs/crypto/pull/8469)
the mass outside any pair exceeds 360 millionths, and the mass
outside any singleton exceeds 1300 millionths. Both smaller members
together have mass at most t². Excluding the opposite pair, both
anchors, and the opposite anchor, respectively, gives

    2X > 360−V,   Y > 360−V,   X+Y > 1300−V.

For V≤250 these imply X>55, Y>110 and X+Y>1050. The smaller
partner weighs at most X Y/10⁶ in millionths. Thus

    X+XY/10⁶ > 110.

If XY≤103000 then X>109.897. Expanding (X−109.897)(Y−109.897)>0
gives XY>109.897·940.103>103000, a contradiction. Lean proves
the general bound with a trial radius and a target product.
The checker uses the product floor 1.03·10⁻⁷ in probability
units. We need no positive lower bound on w.

We can also reject entire boxes before solving for prices. Let P,Q
bound p,1−p from above, and T,Z bound t²,w² from above. Since
(1−U)/S≤1, the two smaller members together weigh at most
R=PT+TZ. Thus 10⁶R>110 and 10⁶(min(P,Q)+R)>1050. The checker
rejects below 109 and 1049 respectively, leaving a full millionth
for errors in at most ten operations on numbers bounded by four.

## First cover and the singular row

On horizontal labels let p_w be the mass from A×A. Retain each
horizontal cell with factor p_w/s_w at present labels, and cross
cells only in light rows. Write e_i for the row loss and F_i for
the retained mass divided by (1−U)² on A and U(1−U) on J. By the
row and label estimates of [#8468](https://github.com/isogeny-labs/crypto/pull/8468),

    e_i² ≤ 6m_i U² on A,    e_i ≤ 2U m_i on J.

For d_i=1−F_i/h_i on A we have (1−U)m_i d_i=e_i−U m_i, so
m_i d_i≤e_i. If d_i≥0, then m_i d_i²≤375000·10⁻¹².

Let P be the lower bound for p or 1−p, and T,t₊ the lower and
upper t endpoints. The anchor base B=max(110·10⁻⁶/(1+t₊²),.499 P)
bounds the mass below by the partner estimate and S≤2.
For its partner replace B by max(1.03·10⁻⁷,B max(55·10⁻⁶,T²)).
Thus B≤m_i for ordinary rows and B w²≤m_j for the last small
row. The first bound L₀=613·10⁻⁶/√B on d_i or w d_j can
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
the minimum. Since m(d_i−U)≤e−mU and √5 U≤.00056, use

    L=min(L₀,.00081+.00025√(min(1.5,3D)/B)).

For ordinary rows d_i≤L. For the last row multiply the centered
bound by w, using w≤1 on the offset and B w²≤m on the root.
Thus w d_j≤L without a lower bound on w. The offset .00081
replaces .0224 from applying the earlier collision estimate at
this scale.

Multiply ordinary left sides by max(0,1−L), valid since d_i≤1.
When T and the lower endpoint
W of w are both at least 1/4, divide the last small equation by w
and use max(0,1−L/W). The raw factor can now be negative.
Indeed w d_j≤L implies d_j≤L/W, and F_j≥0 gives d_j≤1.
The clipped factor therefore lies between zero and 1−d_j.
Otherwise keep the equation undivided and subtract L times the
uncorrected S at each sampled corner.
The light row factor .999749 is at most 1−U/(1−U).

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

## Nested covers

The table gives the stopping window for each successive program.
The columns for t,w,x₆ are lower bounds and the column for x₅
is an upper bound.

| Program | p | t | w | x₄ | x₅ | x₆ |
|---|---|---|---|---|---|---|
| anchor.cpp | [1/4,3/4] | 5/8 | 1/2 | [13/64,5/8] | 21/32 | 5/64 |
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
P=Σ_A λ_i, Q=Σ_J x_j λ_j, a=U/(1−U) and α=.000250062516≥a.
Use the centered charge in center.cpp and sharp.cpp at H,

    max_i S α [(1+α) Sλ_i/n_i − P + Q].

Indeed the heavy deficits h_i−F_i sum to at most a² by label
cancellation and individually are at least −a h_i. Concentrate
the nonnegative allowance a+a² at the largest λ_i/h_i, which
dominates P. The light deficits are at most a l_j.

Maximize this charge over the 24 corners and zero by separate
convexity of S²/n_i in p,t²,w² and affinity in x. Add it to the
negative weighted residual. The centered estimate reached the depth
limit in cases 4 and 7 when used to enter the last window.

## Signed comparison in the last two stages

We use the signed estimate in both window.cpp and check.cpp.
The former must exclude or enter the fourth window. Only the latter
permits a local theorem exit. The upper bounds are computed over
each box in its own domain.

Assume passage at M*, hence at M=1.998055962. Scale costs by
c=H/M. By homogeneity they pass at H and the outputs scale by c.
Use δ=1.9·10⁻⁸<c−1.

By #8473 it suffices to treat U>10⁻⁴. Set r=(h,l). In the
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
[.000100,.000250062516] for every corner. These endpoints enclose
a. The same equation prices apply to all corners and both endpoints.
The expression is affine in a. Its expectation would be nonnegative
at a passing point by the interpolation and row identity above.

All five programs check negative objectives k+b·X on necessary
cost inequalities DX≤g. With nonnegative prices v they require

    −k > v·g + 2 Σ_i max(0,b_i−(vᵀD)_i).

This charges the worst deficit on each slot in [0,2]. The row and
label tests, circle tangents, loop squares and geometric mean
bounds are unchanged. Prices and directions can be proposed
numerically. The acceptance check is integer arithmetic.

In check.cpp no local exit is permitted for cases 0–6. For case 7 the first 16
branch decisions from depth 26 encode a path P. Take the top two
bits of 2654435761 P modulo 2³² to assign a worker at depth 42.
Geometric splits depend only on the region. For every point fix a
consistent path. Its assigned worker must certify an ancestor or
the assigned subtree independently of the other workers.

## Transfer to the local theorem

Case 7 uses the #8464 mass proxies, requiring ratios strictly
between .98110 and 1.01890 on A, .98001 and 1.01999 on J. Test heavy ratios at all corners by
clearing the positive denominator and using separate affinity.
For light ratios use both extrema of the squared share bounds.
The heavy block total D=1−U−C, with one-way cross mass C≤U,
gives local scale ε=U/D strictly between zero and 1/3990.
Removing cross mass e from a face row gives D(k−h)=Ch−e for the
new normalized mass k. Thus |k−h|≤ε since 0≤e≤C. The light
proportions are unchanged.

This shift plus the inherited 10⁻¹² comparison error fits inside
251·10⁻⁶ on A. On J the same denominator U is used before and
after transfer, so 10⁻⁶ suffices. Lean and GMP independently verify that widening the
proxy intervals by this amount stays inside two percent of the
reference in order 3,1,2,0,4,6,5 after undoing the shift and
swapping low bits. They use the twenty cell floors of #8280.
Divide the heavy block by D and the other blocks by U to obtain
the representation at scale ε. The strict increase in
[#8289](https://github.com/isogeny-labs/crypto/pull/8289)
then contradicts passage at M*.

## Arithmetic and review

Relative to #8473, the numerical changes in the five standalone
kernels are confined to the following places.

| Kernel | Changed quantities |
|---|---|
| anchor.cpp | Ratio-sensitive anchor floor, product floor, one-orientation loss and quadratic correction, light multiplier and corner thresholds |
| center.cpp, sharp.cpp | α in penalty |
| window.cpp | Signed endpoint verification on the third window, with the same arithmetic grid and stopping region |
| check.cpp | Scale endpoints, criterion for trying the preceding prices, center search cutoff, local proxy ratios |

Use binary64 nearest arithmetic without contraction. All dyadic
subdivisions and depth guards are unchanged. The signed integer
check pads outward by five units on the 10⁹ grid, or 10¹⁰ in
case 7 of check.cpp. Under the first cover, L<2 and W≥.25 when
dividing. The light share operations on [0,1] with denominators
at least 1/3 perturb the collision sum by less than 10⁻¹² (each
share uses fewer than twenty operations on nonnegative values).
The 10⁻⁶ addition absorbs this error before taking the root.
For the remaining base, root and division paths the positive
factors use fewer than 40 roundoffs. Min, max and clipping preserve
absolute error bounds. With S≤2 and L/W≤8 the added error in a
constant is below 10⁻¹². For the centered stages n_i≥25/1024 and S≤2, so even
with the new α the absolute terms per expression sum to less
than .05. A hundred roundoffs plus the final addition keep
the extra error below 10⁻¹³. In both signed domains each n_i exceeds
(3/10), since (15/32)(15/16)²(7/8)²>.3, and S⁺≤17/8.
The light coordinates are at least 11/64. Thus the extra
coefficients before scaling are sums of nonnegative terms bounded
in total by 100 per slot. For instance each root ratio is below
two, the light shares are at most one, and each link has its own
slots. The calculation with 500 roundoffs in #8466 still gives
less than 10⁻¹¹ before multiplication by a, contributing less than
2.6·10⁻¹⁵. Endpoint rounding and final additions keep total extra
error below 10⁻¹². Even at the finer grid, the inherited 4.47 units,
.5 for nearest rounding and .01 extra fit inside five.

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP and
GNU xargs. The independent GMP audit checks the anchor floors,
proxy intervals, 128 loss fixtures and 28,672 exact row identities
on positive-scale tables including sparse supports and both
off-face endpoints in both signed domains. It also sums all eight corners in 47,872
rational boxes, including 16,932 divided tests with zero factor.
Each kernel checks 2,048 label and
interpolation examples. The final kernel additionally checks
14,336 complementary rows by grouping the table directly.

Run `lean QuarterScale.lean` under Lean 4.35.0. The module proves
the product bound, unique orientation, centered energy and loss,
the corner filters, the clipped estimate from the loss budget,
the sampled correction through third moments, the signed endpoint
argument, root and link bounds for the larger signed domain,
the perspective chord for centered charges and separate
reference transfer inequalities for the two layers. It also proves
the strict dual test for finite lists given the aggregation identity
and outward padding. The repository axiom audit passed 95 declarations,
including 89 named theorems, with no failures or trusted native proofs.
The table-to-chart construction, generation and coverage of boxes,
floating-point error analysis and cited results remain external.

All eight orientations passed at each preliminary stage, with
90,861, 43,123, 30,540 and 22,778 strict exclusions. The eleven
final jobs recorded 56,317 terminal visits including 30,518 in
case 7 and 600 local exits. Those counts include inherited cap
exits and repeated upper branches. We ran the components separately
and compared the combined output in replay order with check.txt.
All 57 lines matched. Counts can vary with the numerical search.
