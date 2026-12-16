# One percent outside every pair

**Every positive-marginal symmetric table on the binary cube punctured
at 111 passing at budget two leaves strictly more than .01 of its
mass outside every pair.** This improves the .0064 bound of
[#8484](https://github.com/isogeny-labs/crypto/pull/8484) by 56.25%.

The main step is to weight the smallest light class by 3/10 in
the intermediate range. Its contribution to the required mass
is linear in that weight, while its contribution to the squared
horizontal bound is quadratic. At the sparse end a different
improvement comes from charging the same horizontal edge in both
loop denominators. The two heavy contacts and the light mass on
the heavy step share a single allowance throughout.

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
complement mass U is minimal among pairs. By #8484 and the
ordering of the five light sites,

    .0064 < U ≤ 5b,    .00128 < b ≤ (1−U)/2 < .4968.

Suppose U≤L=.01 and put t=√U≤.1. All uses of the ordering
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

Give B,C,D weights 1,1,λ, where λ is 0, .3 or 1. A class is
selected when its weight is positive. Write n=2+λ and m=2+λ².
For a class X let A_X and h_X be the fractions of its row
mass in heavy contacts and horizontal entries, respectively.
Set H=h_B+h_C+λh_D. Write F,G for the **unweighted** costs
of contacts with selected classes at the two heavy sites.
On a contact label with contact
mass f, Cauchy gives

    f²/s ≤ X Σ m_i z_ij,

summing over heavy endpoints i and their partners j in X. The
remaining discrepancy f−f²/s is at most s−f. Divide by X,
multiply by the class weight and sum. Each contact cost can
be charged at full price since λ≤1. Each crossing light edge
contributes its endpoint weights divided by the corresponding
class masses. The discrepancy can add at most the weight of
the third class divided by its mass. Hence

    n ≤ H+aF+bG+tE,    t=√U,
    tE = Σ_e w_e q_e.

Sum over unordered nonhorizontal light edges meeting the
selection. Every crossing edge has weight W=1/B+1/C+λ/D.
Inside a selected X use 2/X, rounding up when X=D.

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

Write K₀ for K at λ=0, Kλ for its value at general λ, and
c=(B+C)/U. Then

    K₀ Kλ = (K₀+λc)²,       K₀ T_BC=K₀c+λc².

For r=D/C, l=C/B and d=1+l+rl, K₀=r(1+l)²/d.
In particular r≤K₀≤2 since 1+l≤d≤(1+l)² and r,l≤1.
Choose the weight by this table. Adjacent choices both work at
the common endpoint. The last two columns bound V by I(κ−H)+J, using κ from the table.

| Mode | K₀ | λ | n | m | κ | I | J |
|---|---|---|---|---|---|---|---|
| 0 | ≤1/9 | 0 | 2 | 2 | 2 | .139 | .091 |
| 1 | [1/9,1/2] | .3 | 2.3 | 2.09 | 3 | .951 | .275 |
| 2 | ≥1/2 | 1 | 3 | 3 | 3 | 2.813 | .45 |

**Mode 0.** T_BC≤1 and T_BD,T_CD≤r≤1/9. The BC term
has divisor two and the others have divisor one. Use A_D≤1
and A_B+A_C≤2−H to get

    V ≤ (5/36)(2−H+1/2)+(25/8)U(1/2+2/81)+U/2.

**Mode 1.** Since c≤1 and (9K₀−1)(81−100K₀)≥0,

    900 K₀ Kλ ≤ 9(10K₀+3)² ≤ 1369 K₀.

Thus Kλ≤1369/900. Also T_BC≤1+.3/K₀≤3.7 and
T_BD=(D+BD/C+.3B)/U≤1.3, with T_CD≤T_BD.
Every divisor is two and Σ A_X≤3−H. Consequently

    V ≤ (5/8)(1369/900)(3−H)+(25/16)U(3.7²+2·1.3²)+3U/4.

**Mode 2.** Use (2K₀−1)(2−K₀)≥0 to get Kλ≤9/2.
Here T_BC≤Kλ since WD≥1, and T_CD≤T_BD≤2. Thus

    V ≤ (5/8)(9/2)(3−H)+(25/16)U((9/2)²+8)+3U/4.

Substituting U≤.01 gives the displayed table with outward
rounding. In every mode E²≤10(3I+J)≤144.

## Exact rectangle exclusion

Let x,y,z denote the two heavy loop costs and mutual cost, M the
selected loop cost and Z the selected nonloop horizontal cost
counted once. Write s₀,s_d for the loop and heavy-step totals.
Using the horizontal and heavy estimates of #8477 with the new weights gives

    R+M+2Z+F+G ≤ N,    Z+z ≤ 2,    N=8 or 10,
    H² ≤ m(s₀ M+2s_d Z),
    ax+by+(1−U)z+aF+bG ≤ 2.

Indeed the selected classes use at most four or five rows.
With within-class shares p,1−p the two horizontal terms are at
most √((1−2p(1−p))s₀ M_X) and 2√(p(1−p)s_d Z_X).
Apply Cauchy within classes, then across them with squared weight sum m. The last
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

Cover b∈[l,h]⊂[.00128,.4968], r∈[v,w]⊂[0,1], U∈[u₀,L]
with .0064≤u₀≤L≤.01, and δ=s_d−br∈[i,j]⊂[0,.005].
The latter quantity counts light mass on the heavy step once
per unordered edge. Reject 2l+u₀>1 or 2i>L. Set

    α=1−h−L,    β=1−l−u₀,    S=1−2lv−2i,    T=hw+j,
    L′=L−2i,    u=√L.

Then α≤a≤β and s_d≤T. We have s₀≤S and S>0 since the
singleton light class cannot meet the heavy step and has positive
mass. For the two heavy contact masses c₁,c₂ we have
c₁+c₂+2δ≤U. Use the reduced allowance L′ for contact mass.
For x,y,z start with the lower bounds

    X=(1−(hw+L′)/α)₊²/S,
    Y=(1−w−min(L′/l,√(2 min(L,L²/l))))₊²/S,
    Q=max((v−√(w min(L,L²/(2l))))₊/β, lv²/(βT)).

A subscript + means maximum with zero. The second term of Q
uses a s_d z=b r², including at absence.

### Recovering a shared loop surplus

Let c₁,c₂ be the contact masses from the two heavy sites to all
five light sites. Symmetry and the total mass identity give

    c₁,c₂ ≥ 0,    c₁+c₂ ≤ U−2δ ≤ L′,    s₀ ≤ S−2(c₁+c₂).

For l≥.1 define two directions and their residual slopes. Here j denotes the second direction.

    k=(1−(hw+L′)/α)₊/S,    j=(1−w−L′/l)₊/S,
    p=k/α−k²,             q=j/l−j².

If both slopes are nonnegative replace the two individual bounds by

    X=k²(S+2L′),    Y=j²(S+2L′).

The joint gain is

    Δ=2L′ min(p+q,p+j²,q+k²).

Otherwise, and for l<.1, use the original bounds with Δ=0.
To verify the replacement, put h₁=1−(br+c₁)/a and
h₂=1−r−c₂/b. Then s₀x=h₁² and s₀y=h₂². The square
(h₁−ks₀)²≥0 gives x≥2kh₁−k²s₀, valid also when s₀=0
since then h₁=0. For k>0 we have h₁≥kS+(L′−c₁)/α.
After multiplication by k this inequality also holds at k=0.
Substitute the bound on s₀, and repeat for j. This yields

    x ≥ X + 2[p(L′−c₁)+k² c₂],
    y ≥ Y + 2[q(L′−c₂)+j² c₁].

Both bracketed terms are nonnegative. Their sum is affine in
the contact masses. The three vertices (0,0),(L′,0),(0,L′)
therefore give x+y≥X+Y+Δ. The GMP program uses the closed
formula. The integer checker rounds the directions down. This preserves the
minorants since kS and jS only decrease.

By the heavy row inequality and the contact estimate we obtain

    d=αX+lY+min(α,l)Δ+(1−L)Q+n−2 ≤ H+tE.

Indeed ax+by≥αX+lY+min(α,l)Δ. The same surplus can be used
in the separate circle inequality. Let d₀ bound the true loop
denominator d₁ from above using X,Q and the lower contact cost.
Then d₀−d₁≥X(x−X)/4 and 1−d₁≥(X²+Q²)/8. Thus

    x/d₁−X/d₀ = (x−X)/d₁+X(d₀−d₁)/(d₀d₁)
               ≥ (x−X)(1+(3X²+Q²)/8).

Use the smaller slope for the sum of the two surpluses.

### Updating the remaining costs

Start f,g at zero as lower bounds on F,G and e at 12 as an upper
bound on E. Reject heavy row violations, nonpositive circle
denominators and negative circle budget. Put p=4 for mode 0
and p=5 otherwise. There are at most p selected contacts in a
heavy row. With c(x,z,f)=x/[1−(x²+z²+f²/p)/8], compute

    C₀=2−Δ(1+(3 min(X,Y)²+Q²)/8)−c(X,Q,f)−c(Y,Q,g),
    M₊=C₀−C₀³/250,
    H₊²=m min(S M₊+2T(2−Q), M₊+2T(2−Q−M₊)₊).

The second horizontal bound follows from s₀+2s_d≤1, since the
two orientations of the heavy step have equal mass. In detail,

    s₀M+2s_d Z ≤ (1−2s_d)M₊+2s_d(2−Q)
                ≤ M₊+2T(2−Q−M₊)₊.

Each selected loop of cost j consumes at least j+j³/8,
giving M+M³/200≤C₀ and M≤M₊ by splitting at .94 C₀
as in [#8477](https://github.com/isogeny-labs/crypto/pull/8477).

### Charging the horizontal edge in both loop denominators

In mode 0 fix one selected class with relative masses p,q,
p+q=1. Let z′ count its horizontal edge cost once, zero if
absent. Write d₁,d₂ for the two loop denominators and C_X for
the sum of the two loop costs divided by their own denominators.
Pad a missing site with mass and cost zero. The class fraction
h_X is a dot product with first vector

    (p√d₁, q√d₂, √(2pq))

and second vector consisting of the roots of the two circle
terms times √s₀ and the entry √(2s_d z′). This follows from
the cost identity, with zero terms at absence. Both denominators
are at most 1−z′²/8. Thus the first squared norm is at most
1−z′²/16 since p²+q²≥1/2. Concatenate the vectors from both
classes and use Cauchy. As the two z′ sum to Z,

    H² ≤ (2−Z²/32)(S C₀+2T Z).

The right side is increasing on [0,2] if 26T≥S C₀. Indeed
its derivative times 32 is 128T−2S C₀ Z−6T Z²≥0. In this
case intersect the previous bound on H₊² with the value at
Z=2−Q. This uses C₀ directly because the circle denominators
are already accounted for in the dot product.

### Iteration

Use H₊ as an upper bound for H and set

    H₋=(d−ue)₊,   P=(n−H₊−ue)₊.

Then H₋≤H and P≤aF+bG.
Reject H₋>n or d>H₊+ue. Since H²/m≤T(M+2Z)+(S−T)₊ M₊,

    W₀=(H₋²/m−(S−T)₊ M₊)₊/T ≤ M+2Z,
    R₊=N−W₀−P/β ≥ R.

Reject negative R₊. Replace e by the smaller of its old value
and √((I(κ−H₋)+J)R₊), repeat the strict rejection and set

    f=(P−h(2−Y−Q))₊/β,    g=(P−β(2−X−Q))₊/h.

These use the opposite heavy row's remaining capacity. Every
iteration bounds the same hypothetical law. After ten rounds
the GMP checker requires both children of each surviving box.
Depth exhaustion fails.

## Reproduction and scope

Run `sh replay.sh` with GNU C++17, GMP and Python 3. The C++ builds
enable undefined-behavior checks and require assertions. The first
program reconstructs the matching and class geometry from the
actual differences for all 21 pairs and 252 unsigned label
partitions. It checks 15,795 contact fixtures and 37,800 rational
coefficient fixtures, including 10,080 visits to the two switching
surfaces. These examples test the formulas. The inequalities
above cover arbitrary positive class masses.

The two exhaustive checks use the same mathematical inequalities
with different arithmetic and subdivisions.

* `audit.cpp` uses rational arithmetic with upper roots on a 10⁻⁷
  grid. It bisects b or r and retries rectangles with increasingly
  fine subdivisions of U and δ. A failed inner test can only force
  further subdivision. The run fails on reaching the depth limit.
  The three modes closed 191,339, 17,415 and 165 outer rectangles
  in 2,862,538, 110,186 and 329 tests respectively. The first mode
  took about 38 CPU minutes in the development environment.
* `verify.py` uses integers in units of 10⁻¹², starts with three
  b intervals and selects the widest weighted axis among all four
  coordinates. The test uses twelve updates, divisor 260 for the
  weaker cubic rebate, and intersects H₊ with n. It retained
  418,283 terminal boxes in mode 0, 48,237 in mode 1 and 176 in
  mode 2. All 466,696 were excluded.

In the integer version, floors are used for lower bounds and
negated floors of negatives for upper divisions. The square root
of a scaled nonnegative integer x is bounded above by
isqrt(10¹² x)+1 in these units. S and T are rounded up, every
lower cost and surplus down. The slope checks use exact integer
cross products and individual lower bounds on p,q. In the
horizontal upper bound the squared cost subtraction is rounded
down, and the whole expression is rounded up before taking a root.
The lower demand and required row costs are rounded down, the
remaining allowance and error charge up. The check rejects on
strict violation and fails if any interval cannot be split.
Neither checker samples a point in place of an interval.

Run `lean Percent.lean` under Lean 4.35.0. The axiom audit passed 132 declarations,
including 127 named theorems, without failures or trusted native proofs.
The coefficient identities, mode selection, weighted Cauchy
bound, shared step allowance, circle slope, two-class horizontal
rebate and cubic endpoint test are included. `rectangle_step`
keeps the three constants n,m,κ distinct. `cover_sound` proves
binary subdivision soundness given leaf rejection, and
`pair_exclusion` combines the conditional mode exclusions with
the prior bound and the choice of the two largest sites.

The conversion of an arbitrary table to the hypotheses, the
prior bound and the concrete arithmetic and traversal of the
two programs remain outside Lean. The result does not settle
the full interior comparison. For the face chart of
[#8485](https://github.com/isogeny-labs/crypto/pull/8485),
`next_product` now gives X>1000, Y>2000 and XY>3992000 in
millionth coordinates for V≤8000.
