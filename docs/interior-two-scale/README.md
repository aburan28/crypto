# Positive-scale comparison at two parts per thousand

Consider the binary cube punctured at 111. For a symmetric probability
table q on the seven remaining sites, assume all marginals m are
positive. Let s_w be the mass on real directed difference w=j−i.
The costs z_ij=q_ij²/(m_i m_j s_w) vanish on absent entries. At
budget M bound each row and directed label sum of z by M and require

    Σ_i z_ii/(1−Σ_j z_ij²/(2M²)) ≤ M.

Write M* for the boundary minimum of
[#8449](https://github.com/isogeny-labs/crypto/pull/8449).
An intact coordinate face has four sites. Let U be its complement
mass. We treat 0<U≤.002, starting with the full parameter domain.

**Every positive-marginal law passing at M* leaves strictly more
than .002 mass outside each intact coordinate face.** This extends
the exclusion of [#8479](https://github.com/isogeny-labs/crypto/pull/8479)
by a factor of two. The unrestricted interior comparison remains open.

**Stronger band result.** On .001≤U≤.002, even passage at
M=1.998055962 is impossible. All four shards of the exceptional
orientation closed without a local exit. This part uses neither
the local theorem nor the exclusion at smaller positive scales.
By [#8280](https://github.com/isogeny-labs/crypto/pull/8280),
M*<1.9980559619682794498962229. Thus the band has a uniform
budget gap greater than 3.17·10⁻¹¹ above the boundary minimum.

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
By [#8480](https://github.com/isogeny-labs/crypto/pull/8480)
the mass outside any pair exceeds 2500 millionths, and the mass
outside any singleton exceeds 2601 millionths. Both smaller members
together have mass at most t². Excluding the opposite pair, both
anchors, and the opposite anchor, respectively, gives

    2X > 2500−V,   Y > 2500−V,   X+Y > 2601−V.

For V≤2000 these imply X>250, Y>500 and X+Y>601. The smaller
partner weighs at most X Y/10⁶ in millionths. Thus

    X+XY/10⁶ > 500.

If XY≤249000 then X>499, whence XY>499·500>249000.
The checker uses the product floor 2.49·10⁻⁷ in probability
units. We need no positive lower bound on w.

We can also reject entire boxes before solving for prices. Let P,Q
bound p,1−p from above, and T,Z bound t²,w² from above. Since
(1−U)/S≤1, the two smaller members together weigh at most
R=PT+TZ. Thus 10⁶R>500 and 10⁶(min(P,Q)+R)>601. The checker
rejects below 499 and 600 respectively, leaving a full millionth
for errors in at most ten operations on numbers bounded by four.

The pair test also gives 10⁶P(1+T)>500S and
10⁶Q(1+TZ)>500S by clearing the face denominator. Use 499
times a lower bound on S on the right, with the same error margin.
The splitter gives p more weight near either endpoint. Only the
coverage of both halves matters to the proof.

## A stronger pair estimate when one class is small

The initial cover reached its depth limit with p near .99945
and light coordinate x₆ near zero. In this region more information
is available than the uniform .0025 bound.

**Sparse pair lemma.** Suppose the two chosen sites each weigh at
least 1/4 and the three other binary quotient classes have masses
B≥C≥D with 48D≤C. Then their total V₀ exceeds .004096.

Use the two-class proof of #8480, with V₀ in place of its U.
For clarity, the quotient identifies sites differing by XOR of
the chosen pair. Real differences still label the costs. Each
crossing light edge can affect only contacts to the remaining
class. Select B,C. Let H be their horizontal fraction sum, R₀
their nonhorizontal light cost sum, counting each selected endpoint,
and √V₀ E the weighted light-edge sum of #8480. With W=1/B+1/C,
crossing edges have weight W, and an internal edge of a selected
class X has weight 2/X. If p_e counts selected endpoints and
s_e is the directed label total, Cauchy gives

    E² ≤ V R₀,    V₀ V = Σ_e w_e² m_i m_j s_e/p_e.

For a crossing between X,Y, the other class Z has contact fraction
A_Z. Label Cauchy and the tangent bound of #8480 give
s_e≤(5/4) Z A_Z+(25/8) XY. Put K=W²BCD/V₀ and T_XY=WXY/V₀.
Now K≤2D/C≤1/24, T_BC≤1 and T_BD,T_CD≤1/48. The BC term has
divisor two. Each selected class contributes at most V₀/4 from
its internal edges. Since A_B+A_C≤2−H and A_D≤1, at V₀≤.004096

    V ≤ (5/96)(2−H+1/2)+(25/8)V₀(1/2+1/1152)+V₀/2
      ≤ .054(2−H)+.04.

Thus E≤2 initially by R₀≤8. Run the exact two-class rectangle
test of #8480 on the smaller chosen mass in [1/4,1/2] and the
mutual mass divided by it in [0,1]. That argument uses no ordering
against the remaining sites once the smaller mass is bounded.
Use L=.004096, u=.064 and update the error ceiling with
√((.054(2−H₋)+.04)R₊). Both independent covers reject every box.

### Applying the lemma

Either coordinate pair in the face has XOR 1, so its other
classes are the opposite face pair of mass M, sites 4 and 5,
and site 6. If x₆≤.04, then l₆≤3(.04)² since Σ x_i²≥1/3.
Hence 48U l₆≤.0004608<M by M+U>.0025 and 48l₆≤1−l₆.
The anchor program checks x₆ at all vertices. It requires the
chosen numerator p or 1−p at least .99 and the corresponding
ratio t or tw at least .75. Even replacing .99 by .98 gives
a smaller mass of at least .998·.98·.75²/2>1/4.

For the opposite pair use the upper numerator Q(1+TZ) or
P(1+T) from above. If this is below .002095 times the lower
bound on S then M≤.002096, giving V₀=M+U≤.004096 and a
contradiction. The millionth of slack covers rounding, as in
the other filters. The tw comparison uses .751 and the .99
comparison has .01 slack. For x₆, Lean checks the comparison
against the binary64 representation of .04 on the exact grid.

## First cover and the singular row

On horizontal labels let p_w be the mass from A×A. Retain each
horizontal cell with factor p_w/s_w at present labels, and cross
cells only in light rows. Write e_i for the row loss and F_i for
the retained mass divided by (1−U)² on A and U(1−U) on J. By the
row and label estimates of [#8468](https://github.com/isogeny-labs/crypto/pull/8468),

    e_i² ≤ 6m_i U² on A,    e_i ≤ 2U m_i on J.

For d_i=1−F_i/h_i on A we have (1−U)m_i d_i=e_i−U m_i, so
m_i d_i≤e_i. If d_i≥0, then m_i d_i²≤24000000·10⁻¹².

Let P be the lower bound for p or 1−p, and T,t₊ the lower and
upper t endpoints. The anchor base B=max(500·10⁻⁶/(1+t₊²),.499 P)
bounds the mass below by the partner estimate and S≤2.
For its partner replace B by max(2.49·10⁻⁷,B max(250·10⁻⁶,T²)).
Thus B≤m_i for ordinary rows and B w²≤m_j for the last small
row. The first bound L₀=4900·10⁻⁶/√B on d_i or w d_j can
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
    C₀ ≤ Ue + Σ_links a_k a_l.

Consequently the same completed square holds with F replaced by
2 Σ_links (1+2m_j) a_k a_l. For a box let M_j be the upper
numerator of heavy site j divided by the lower bound
1+t₋²(p₋+(1−p₊)w₋²) for S. Let b_k be the upper share obtained
from the largest x_k² and the two other lower squares. Define

    E_i = 10⁻⁶ + 2 Σ_links (1+2M_j) b_k b_l,
    J_i = min(1.5,3D,E_i).

All three bounds apply to the same left side, giving

    (e−mU)² ≤ m(5mU²+U² J_i).

For example a large light pair can have no corresponding edge
at i. Even when it does, the horizontal contribution can carry
a very small opposite mass. This matters when the base B is small.

Use the exact identity (1−U)m d_i=e−mU before taking the
one-sided bound. For an ordinary row set v=1 and for row j
carrying w² set v=w. As Bv²≤m and v≤1,

    (1−U)v d_i ≤ .004473 + .002√(J_i/B),
    v d_i ≤ L=min(L₀,.004482+.00200401√(J_i/B)).

Indeed .004473²>20·10⁻⁶, .004473/.998<.004482 and
.002/.998<.00200401. This keeps the offset small even when
the pair contribution vanishes.

Multiply ordinary left sides by max(0,1−L), valid since d_i≤1.
When T and the lower endpoint
W of w are both at least 1/4, divide the last small equation by w
and use max(0,1−L/W). The raw factor can now be negative.
Indeed w d_j≤L implies d_j≤L/W, and F_j≥0 gives d_j≤1.
The clipped factor therefore lies between zero and 1−d_j.
Otherwise keep the equation undivided and subtract L times the
uncorrected S at each sampled corner.
The light row factor .997995 is at most 1−U/(1−U).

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
P=Σ_A λ_i, a=U/(1−U).

## Signed comparison from the second stage

Use the signed estimate in center.cpp, sharp.cpp, window.cpp
and check.cpp. Only check.cpp permits a local theorem exit.
The first stage used only passage at H.

Assume passage at M*, hence at M=1.998055962. Scale costs by
c=H/M. By homogeneity they pass at H and the outputs scale by c.
Use δ=1.9·10⁻⁸<c−1.

By #8479 it suffices to treat U>.001. We include the left endpoint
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
[.001,.002004008017] for every corner. These endpoints enclose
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

In check.cpp no local exit is permitted for cases 0–6. For case 7 the first 16
branch decisions from depth 26 encode a path P. Take the top two
bits of 2654435761 P modulo 2³² to assign a worker at depth 42.
Geometric splits depend only on the region. For every point fix a
consistent path. Its assigned worker must certify an ancestor or
the assigned subtree independently of the other workers.

## Transfer to the local theorem

This is an available fallback. The stronger band result requires
zero uses of it. Each job prints its local exit count, and
`replay.sh` explicitly checks that every count is zero.

Case 7 uses the #8464 mass proxies, requiring ratios strictly
between .98660 and 1.01760 on A, .98001 and 1.01999 on J. Test heavy ratios at all corners by
clearing the positive denominator and using separate affinity.
For light ratios use both extrema of the squared share bounds.
The heavy block total D=1−U−C, with one-way cross mass C≤U,
gives local scale ε=U/D strictly between zero and 1/497.
Removing cross mass e from a face row gives D(k−h)=Ch−e for the
new normalized mass k. The heavy proxy tests give .23≤h≤.26.
Use 0≤e≤C to keep the dependence on h,

    −U(1−h) ≤ D(k−h) ≤ Uh.

Since D≥.996, the downward shift plus the inherited 10⁻¹²
comparison error fits inside 1548·10⁻⁶. The upward shift with
the same error fits inside 524·10⁻⁶. On J the same denominator U is used before and
after transfer, so 10⁻⁶ suffices. Lean and GMP independently verify that widening the
proxy intervals by these amounts stays inside two percent of the
reference in order 3,1,2,0,4,6,5 after undoing the shift and
swapping low bits. They use the twenty cell floors of #8280.
Divide the heavy block by D and the other blocks by U to obtain
the representation at scale ε. The strict increase in
[#8289](https://github.com/isogeny-labs/crypto/pull/8289)
applies through ε=.01 and contradicts passage at M*.

## Arithmetic and review

Use binary64 nearest arithmetic without contraction as in
[#8464](https://github.com/isogeny-labs/crypto/pull/8464).
Each bisection increases the dyadic denominator exponent by at
most one. Starting exponents at most 1,7,5,6,5 plus at most
52,46,46,42,44 splits respectively stay within 53. The signed
integer check pads outward by five units on the 10⁹ grid, or
10¹⁰ in case 7 of check.cpp.

In the first cover L₀<10 and W≥.25 when dividing. The lower
share calculation has denominator at least 1/3. Upper shares use
nonnegative terms and a positive numerator since the triangles
are nondegenerate. All nonzero coordinate squares are at least
2⁻¹⁰⁶. The sums for E_i and the collision term have fewer than
200 roundoffs each, with exact dyadic differences from one,
positive denominators and nonnegative products and sums. Before
the final subtraction or padding the sums are at most 30 and 3
respectively. The error is below 10⁻¹², absorbed by the 10⁻⁶
addition. For the remaining base, root and division paths the
positive factors use fewer than 40 roundoffs. Min, max and
clipping preserve absolute error bounds. With S≤2 and L/W≤40
the additional error per row constant is below 10⁻¹².

In all signed charts n_i≥25/1024, n_i≤3/4, S⁺≤3 and x_k≥5/64.
Each root ratio is below six, each upper share at most one,
each link has its own slots and prices are in [0,1]. Thus
before scaling, the added terms per slot have absolute sum below
100. The bound with 500 roundoffs in #8466 gives less than
10⁻¹¹ before multiplication by a. Including endpoint rounding
and final additions the total extra error stays below 10⁻¹².
Even on the finer grid the inherited 4.47 units, .5 for nearest
rounding and .01 extra fit inside five.

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP,
GNU xargs and Python 3. The sparse lemma passed 13,271 GMP rectangles
and 36,994 Fraction rectangles using the independent split schedule,
root rounding and weaker cubic correction of #8480.
The separate GMP audit checks the anchor floors,
proxy intervals, 128 loss fixtures and 57,344 exact row identities
on positive-scale tables including sparse supports and both
off-face endpoints across four signed domains. It also sums all eight corners in 100,096
rational boxes, including 46,308 divided tests with zero factor.
Each kernel checks 2,048 label and
interpolation examples. The final kernel additionally checks
14,336 complementary rows by grouping the table directly.

Run `lean TwoScale.lean` under Lean 4.35.0. The module proves
the sparse class estimates, box exit implication, asymmetric
transfer, product bound, reflected link rule, orientation uniqueness,
directional and global energy estimates, loss conversion, corner
filters, clipping and third-moment corrections. In particular
`chart_exclusion` composes the weighted row balance, the budget
margin and the endpoint tests for any finite lists of rows and
corners, given the interpolation and coefficient bounds. The
module also includes root and link bounds and separate
reference transfer inequalities for the two layers. It also proves
interval and triangle subdivision coverage, the worker range,
the matrix certificate given outward padding and the dynamic
supporting inequalities above. The repository axiom audit passed
143 declarations, including 137 named theorems, with no failures or trusted native proofs.
The table-to-chart construction, the concrete traversal of boxes,
floating-point error analysis and cited results remain external.

All eight orientations passed each of the four preliminary covers.
They recorded 168,110, 37,464, 20,212 and 20,223 strict exclusions.
The eleven final jobs recorded 24,575 terminal visits including
12,267 in case 7 and zero local exits. Terminal counts include
inherited cap exits and repeated upper branches. We ran the
components separately, checked all eleven zero counts and compared
the combined output in replay order. All 59 lines matched check.txt.
Counts can vary with numerical search.
