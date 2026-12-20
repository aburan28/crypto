# Choosing the number of light classes by mass

**Every positive-marginal symmetric probability table passing at
budget two on the binary cube punctured at 111 leaves strictly
more than .004096 mass outside every pair.**

This removes both the quarter-mass and small third-class assumptions
of [#8481](https://github.com/isogeny-labs/crypto/pull/8481).
The previous unconditional pair bound was .0025 in
[#8480](https://github.com/isogeny-labs/crypto/pull/8480).
The proof uses its combined light-edge estimate, choosing between
two and three equations by the actual coefficient of that estimate.
A second improvement uses the ordering of the heavy and light
sites to bound the loss at a small second-largest site.

Write q for the table, m for its marginals and s for the mass on
a directed **real** difference j−i. Costs z_ij=q_ij²/(m_i m_j s)
are zero at absence. Each row and directed label sum of z is at
most two and

    Σ_i z_ii/(1−Σ_j z_ij²/8) ≤ 2.

The same bounds apply at the smaller boundary minimum by
monotonicity. For a nonzero difference we can count each undirected
edge of its unsigned label once, as q and z are symmetric. Its
edges form a matching since no binary point is a proper midpoint.

## Reduction to a compact strip

Choose the largest two marginals a≥b as the heavy sites. Their
complement mass U is minimal among pairs. By #8480 and the
ordering of the five light sites,

    .0025 < U ≤ 5b,    .0005 < b ≤ (1−U)/2 < .49875.

Suppose U≤L=.004096 and put t=√U≤.064. All uses of the ordering
below are for this extremal pair. Once this case is excluded, all
other pairs follow by comparison of complement masses.

## Three classes, one error sum

Translate bits by XOR to put the heavy pair at 0,d. The cosets
of {0,d} in the binary vector space each contain two sites before
puncturing. Thus the three light cosets are nonempty and have
masses B≥C≥D>0 with B+C+D=U. Translation only reflects coordinates
of the real differences. A real difference determines the XOR of
its endpoints by its nonzero coordinates. Consequently

* Horizontal entries (loops and real steps parallel to the heavy
  step) stay in one class.
* A nonhorizontal edge inside a light class cannot share a label
  with any heavy edge.
* For a label between classes X,Y all other edges are between X,Y
  or are contacts from the heavy pair to the remaining class Z.

We either select B,C or select all three by the rule below.
Denote the number selected by n. For each class X let A_X and h_X be its fractions
of row mass in heavy contacts and horizontal entries. Write H
for the sum of selected h_X and F,G for the selected contact
costs in the two heavy rows. On a contact label with contact
mass f, Cauchy gives

    f²/s ≤ X Σ m_i z_ij,

summing over heavy endpoints i and their partners j in X. The
remaining discrepancy f−f²/s is at most s−f. Divide by X and
sum over selected labels. Each nonhorizontal light edge already
appears with the reciprocal mass of each selected endpoint class
in the direct light fractions. For a crossing edge the contact
discrepancy can add at most the reciprocal of the third class,
and only if selected. Thus

    n ≤ H+aF+bG+tE,    t=√U,
    tE = Σ_e w_e q_e.

Here the sum is over unordered nonhorizontal light edges meeting
the selection. Every crossing edge has weight W=Σ_selected 1/X.
Inside a selected X the weight is 2/X.

Let p_e count selected endpoints, and R=Σ p_e z_e. By Cauchy,

    E² ≤ V R,    U V = Σ w_e² m_i m_j s_e / p_e.

This accounts for both orientations of an edge with two selected
endpoints while spending the corresponding row costs only once.

## Bounding V

Within a class the nonhorizontal labels have no heavy contacts and
all their edges stay inside classes. The sum of endpoint products
is at most (B²+C²+D²)/4≤U²/4. Label Cauchy gives s≤U²/2.
There is at most one such edge per class, so its contribution to
V is at most U/4.

Between X,Y, label Cauchy gives (s−f)²≤2sXY and f≤Z A_Z.
Completing a square, or using s−f≤s/5+5XY/2, yields

    s ≤ (5/4) Z A_Z + (25/8) XY.

Put K=W²BCD/U and T_XY=WXY/U. Summing endpoint products at
most XY over the whole class pair, its contribution to V is at most

    [(5/4) K A_Z + (25/8) U T_XY²] / p_XY.

## The adaptive decision

Let K₂ and K₃ denote K for the two possible selections. The
weight increases from W₂=1/B+1/C to W₃=W₂+1/D. This gives

    √(K₂ K₃) = W₂ W₃ BCD/U = K₂ + (B+C)/U ≤ 1+K₂.

For r=D/C, l=C/B and d=1+l+rl we have

    K₂=r(1+l)²/d,    K₃=(1+r+rl)²/(rd).

In particular r≤K₂≤2, using 1+l≤d≤(1+l)² and 0<r,l≤1.
The decision is to select two classes for K₂≤1/20, three
for K₂≥1/20. Either choice works at equality. In the second
case (20K₂−1)(20−K₂)≥0 implies

    20 K₂ K₃ ≤ 20(1+K₂)² ≤ 441 K₂,    K₃ ≤ 441/20.

The decision depends on both ratios. For example at r=1/30,
l=1 gives K₂=4/61>1/20, while l=1/3 gives K₂<1/20.
A cutoff on r alone would treat these cases identically.

**Two classes.** T_BC≤1, T_BD,T_CD≤r≤1/20. The BC term has
divisor two and the others have divisor one. Use A_D≤1 and
A_B+A_C≤2−H. Then

    V ≤ (5/80)(2−H+1/2) + (25/8) U (1/2+1/200) + U/2
      ≤ .063(2−H)+.04.

**Three classes.** T_BC≤K₃ since W₃D≥1. Also
W₃BD=B+D+BD/C≤2U, and W₃CD≤W₃BD. All divisors are two
and Σ A_X≤3−H. Hence

    V ≤ (5/8)(441/20)(3−H) + (25/16) U ((441/20)²+8) + 3U/4
      ≤ 13.8(3−H)+3.2.

Write these final bounds as I(n−H)+J.

## Exact rectangle exclusion

Let x,y,z denote the two heavy loop costs and mutual cost, M the
selected loop cost and Z the selected nonloop horizontal cost
counted once. Write s₀,s_d for the loop and heavy-step totals.
The unchanged horizontal and heavy inequalities from #8477 give

    R+M+2Z+F+G ≤ N,    Z+z ≤ 2,    N=8 or 10,
    H² ≤ n(s₀ M+2s_d Z),
    ax+by+(1−U)z+aF+bG ≤ 2.

Indeed the selected classes use at most four or five rows.
With within-class shares p,1−p the two horizontal terms are at
most √((1−2p(1−p))s₀ M_X) and 2√(p(1−p)s_d Z_X).
Apply Cauchy within classes and then across them. The last
inequality follows by weighting the two heavy rows by a,b.

### Two bounds for each small-site loss

Write br for the mutual mass, so 0≤r≤1. The contacts of the
smaller heavy site with the five light sites have distinct
unsigned labels. Each corresponding matching has total at most
U. Their totals also sum to at most U, since every edge counted
touches a light site and the matchings are disjoint as edge sets.
If be is the mass of those contacts, row Cauchy gives

    b² e² ≤ 2b Σ_j m_j s_(j−i) ≤ 2b min(U²,bU).

Here i is the smaller heavy site, and the second bound uses
m_j≤b. Thus e²≤2 min(U²/b,U).

On the heavy step, let P be the sum of endpoint products over
the remaining matching edges. We have P≤U²/4 by summing the
squared endpoint sums divided by four. Also P≤bU/2 by
2m_i m_j≤b(m_i+m_j). Since (s_d−br)²≤2s_d P by label Cauchy,

    (br−(br)²/s_d)² ≤ 2br P.

At absence the left side is zero. Otherwise multiply the previous
label bound by (br/s_d)² and use br≤s_d. As (br)²/s_d=abz,

    (r−az)² ≤ r min(U²/(2b),U).

The new alternatives stay useful as b approaches the lower end
of the strip. Neither correction needs a factor growing like
1/√b there.

### Interval update

Cover b∈[l,h]⊂[.0005,.49875], r∈[v,w]⊂[0,1]. Define

    α=1−h−L,    β=.9975−l,    S=1−2lv,    T=hw+L/2.

Then α≤a≤β by #8480. Also s₀≤S and s_d≤T by matching.
Reject S≤0 since 2br≤1−U<1. Use at most U mass of contacts
for the larger site and the two improved estimates for the
smaller site. This gives lower bounds on x,y,z and on H+tE,

    X=(1−(hw+L)/α)₊²/S,
    Y=(1−w−√(2 min(L,L²/l)))₊²/S,
    Q=(v−√(w min(L,L²/(2l))))₊/β,
    d=αX+lY+(1−L)Q+n−2.

Here a subscript + means maximum with zero. Then d≤H+tE.
Start f,g at zero as lower bounds on F,G. Start the upper bound e
on E at 2 or 22 by E²≤(In+J)N. In the three-class case
the upper bound on E² is 446, so the bound alone does not justify 21.
Reject heavy row violations,
nonpositive circle denominators or negative available circle budget.
With c(x,z,f)=x/[1−(x²+z²+f²/5)/8], compute

    C₀=2−c(X,Q,f)−c(Y,Q,g),    M₊=C₀−C₀³/250,
    H₊=√(n[S M₊+2T(2−Q)]),    H₋=(d−ue)₊,
    P=(n−H₊−ue)₊.

Five contacts suffice for each heavy row. Each selected loop of
cost j consumes at least j+j³/8, giving M+M³/200≤C₀ and M≤M₊
by splitting at .94 C₀ as in #8477. Thus H₋≤H≤H₊, P≤aF+bG.
Reject H₋>n or d>H₊+ue. Since H²/n≤T(M+2Z)+(S−T)₊ M₊,

    W₀=(H₋²/n−(S−T)₊ M₊)₊/T ≤ M+2Z,
    R₊=N−W₀−P/β ≥ R.

Reject negative R₊. Replace e by the smaller of its old value
and √((I(n−H₋)+J)R₊), repeat the strict rejection and set

    f=(P−h(2−Y−Q))₊/β,    g=(P−β(2−X−Q))₊/h.

These use the opposite heavy row's remaining capacity. Every
iteration bounds the same hypothetical law. After eight rounds
the GMP checker requires both children of each surviving box.
Depth exhaustion fails.

## Verification and limits

Run `sh replay.sh` with GNU C++17, GMP and Python 3. Both native
programs use undefined-behavior checks. The geometry program
enumerates all 21 pairs and 252 unsigned label partitions. It
checks 30,240 rational fixtures by summing the coefficient edge by
edge. These include 5,040 visits to exact equality in the decision
test, generated by solving for D/C at each B/C and testing both
branches. The fixtures are regression checks. The symbolic bounds
above apply to the whole range of masses.

GMP rejected 6,746 two-class and 4,932 three-class rectangles.
The independent Fraction program uses different initial strips,
alternating axes, ten iterations, divisor 260 and a different
root grid. It rejected 11,230 and 5,031 boxes respectively.
Both round roots upward with integer arithmetic.

Run `lean Adaptive.lean` with Lean 4.35.0. The axiom audit passed
89 declarations, including 85 named theorems, with zero failures
and no trusted native proofs. In particular `mass_switch` derives
the alternative directly from the mass and weight equations,
`contact_ceiling` and `matching_ceiling` prove finite sum bounds,
and `rectangle_step` composes the horizontal, remaining cost and
error updates. Lean also checks the binary quotient geometry,
label estimates, pooled Cauchy inequality, coefficient arithmetic,
circle estimates and strict rejection. The assembly of the inputs
from an arbitrary table, the cited prior pair bound and the actual
rational traversal of rectangles remain external to this module.

For the face chart of #8481 at off-face mass at most .003,
`next_product` gives X>548, Y>1096 and XY>1199000 in millionth
coordinates. Exclusion on that larger face region remains open.
