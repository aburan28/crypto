# More than 2.89 percent outside every pair

**On the binary cube punctured at 111, every symmetric probability
table with positive marginals passing at budget two leaves strictly
more than .0289 mass outside every pair.** This raises the threshold
of [#8492](https://github.com/isogeny-labs/crypto/pull/8492) by
.0064, or about 28.4 percent.

We keep the common mass of the two heavy sites' contacts as an
additional variable. Larger contact mass decreases the loop
allowance. Smaller contact mass limits both the loss on the
smaller heavy site and the total on its contact labels. We also
use the step mass to limit the remaining crossing costs, split the smaller
site's contact cost at one, and choose weights by eleven cases.
The proof below includes the estimates inherited from #8492.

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
complement mass U is minimal among pairs. By #8492 and the
ordering of the five light sites,

    .0225 < U ≤ 5b,    .0045 < b ≤ (1−U)/2 < .48875.

Suppose U≤L=.0289 and put t=√U≤.17. All uses of the ordering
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

Give B,C,D weights 1,1,λ, where λ is 0, .14, .23, .43 or .75. A class is
selected when its weight is positive. Write n=2+λ and m=2+λ².
For a class X let A_X and h_X be the fractions of its row
mass in heavy contacts and horizontal entries, respectively.
Set H=h_B+h_C+λh_D. Write F,G for the **unweighted** costs
of contacts with selected classes at the two heavy sites.
On a contact label with contact
mass f, Cauchy gives

    f²/s ≤ X Σ m_i z_ij,

summing over heavy endpoints i and their partners j in X. For the two classes of weight one use f−f²/s≤s−f.
For D use the sharper

    λ f ≤ f²/s + η(s−f)

with (λ,η) equal to (0,0), (.14,.0053), (.23,.0151),
(.43,.0601) or (.75,.25).
Indeed (λ+η)²≤4η, so 4f²−4(λ+η)fs+4ηs²≥0 by completing
the square. All terms vanish at absence. Divide by X and sum.
The charged heavy costs enter with coefficient one for every
selected class. The remaining mass s−f consists of light edges
between the other two classes. On writing W_v=1/B+1/C+v/D,

    n ≤ H+aF+bG+tE,    t=√U,
    tE = Σ_e w_e q_e.

Sum over unordered nonhorizontal light edges meeting the selection.
A BC edge contributes directly to both unit-weight classes and can
pay for discrepancy on contacts to D. Thus use W_η on BC and W_λ
on BD and CD. Inside a selected X use twice its weight divided by X.

Let p_e count selected endpoints, and R=Σ p_e z_e. By Cauchy,

    E² ≤ V R,    U V = Σ w_e² m_i m_j s_e / p_e.

This accounts for both orientations of an edge with two selected
endpoints while spending the corresponding row costs only once.

## The split and the eleven cases

Write K_v=W_v²BCD/U, c=(B+C)/U, r=D/C and l=C/B. Then

    K₀ K_v = (K₀+vc)²,    K₀ T_BC=K₀c+ηc²,
    K₀=r(1+l)²/(1+l+rl),   T_XY=w_XY XY/U.

Here w_XY is the applicable crossing price. Thus r≤K₀≤4/3.
For the lower bound use 1+l+rl≤(1+l)². For the upper bound,
4(1+l)≥3+2l+3l²≥r(3+2l+3l²). Also
T_CD≤T_BD=rc+λB/U≤r+λ and T_BC≤1+η/K₀.

For a light class X put σ_X=2pq if the sites form an unsigned
heavy-step edge, with p,q their fractions of X. Set σ_X=0
otherwise. Put σ=σ_B+σ_C. Each summand is at most 1/2.
Choose the mode (λ,η) by K₀ as indicated. In each row n=2+λ
and m=2+λ². Adjacent cases suffice at common endpoints.

| Case | K₀ interval | σ interval | λ | η | I | J | ρ |
|---|---|---|---|---|---|---|---|
| 0 | (0,.05] | [0,.6] | 0 | 0 | .063 | .093 | 0 |
| 1 | [.05,.09] | [0,.6] | .14 | .0053 | .402 | .093 | .60 |
| 2 | [.18,.5] | [0,.6] | .43 | .0601 | 1.149 | .241 | .46 |
| 3 | [.5,4/3] | all | .75 | .25 | 2.036 | .401 | .42 |
| 4 | (0,.05] | [.6,.75] | 0 | 0 | .060 | .062 | 0 |
| 5 | [.05,.09] | [.6,.75] | .14 | .0053 | .382 | .047 | .60 |
| 6 | (0,.05] | [.75,1] | 0 | 0 | .054 | .051 | 0 |
| 7 | [.09,.18] | [0,.6] | .23 | .0151 | .633 | .111 | .56 |
| 8 | [.09,.18] | [.6,1] | .23 | .0151 | .601 | .069 | .56 |
| 9 | [.18,.5] | [.6,1] | .43 | .0601 | 1.092 | .189 | .46 |
| 10 | [.05,.09] | [.75,1] | .14 | .0053 | .345 | .042 | .60 |

We claim

    V ≤ I(n−H−ρtE)+J.

First consider the part of w_e paid directly by the two endpoint
rows, before including any discrepancy from the third class.
On BC its fraction is K₀/(K₀+ηc). On BD it is at least
λ/(λ+r), since the added term is 1/C and the direct terms
include λ/D. On CD this estimate follows from B≥C. Internal
edges pay their entire price directly. All fractions are at least
ρ by the table. Consequently

    A_B+A_C+λ A_D ≤ n−H−ρtE.

### Matching restrictions

Let P_d be the sum of endpoint products on light edges joining
X,Y on one unsigned label. Write P_d≤μ_XY XY. Use μ=1 in
cases 0 through 3 and 7. When σ≥.6, both B and C contain two sites
forming horizontal edges, so D is a singleton and there are no
nonhorizontal within-class edges. For BC, complete any partial
matching to a bijection. Twice the sum of its products of relative
shares is at most the sum of all four squared shares, or 2−σ.
Each of B,C has 2pq≥.1, so each individual share is at most .95.
For σ≥.75 the bounds improve to 2pq≥.25 and share at most .86.
Thus the following fractions suffice.

| Cases | μ_BC | μ_BD and μ_CD |
|---|---|---|
| 4,5,8,9 | .70 | .95 |
| 6,10 | .625 | .86 |

### Prices and constants

For a nonhorizontal within-class label the endpoint products sum
to at most (B²+C²+D²)/4≤U²/4. There are no heavy contacts on
it, so label Cauchy gives s≤U²/2. At most one internal edge per
selected class contributes to V, at most U/4 per class.

For a crossing label let f be its heavy contact mass. Label Cauchy
gives (s−f)²≤2sP_d. For 0<θ<1 the square bound
s−f≤θs+P_d/(2θ) implies

    s ≤ a f + b P_d,   a=1/(1−θ),   b=a/(2θ).

Use θ=1/5 except on BD,CD when λ=.14, .23 or .43, where θ=1/10.
Thus the available (a,b) are (5/4,25/8) and (10/9,50/9).
Across labels ΣP_d=XY and Σf≤Z A_Z, where Z is the third
class. Bounding one P_d in each product by its matching ceiling,
the contribution of XY to V is at most

    μ_XY [a K_v A_Z + b U T_XY²] / p_XY.

Here v=η on BC and λ otherwise. For λ>0 every divisor p_XY
is two. For λ=0 only BC has divisor two, the others one.

For λ=0 put k=.05, μ=μ_BC and ν=μ_BD. Use A_D≤1 and
A_B+A_C≤2−H. It suffices to take

    I ≥ (5/4)ν k,
    J ≥ (5/8)μ k + (25/8)U(μ/2+2ν k²) + j₀,

where j₀=U/2 in case 0 and zero otherwise.

For λ>0 let L₀,L₁ be the endpoints of the K₀ interval,
r₊=min(1,L₁), and use (a,b) for the BD price. It suffices that

    (a/2)ν K_λ ≤ I,    (5/8)μ K_η ≤ Iλ+ε,
    J ≥ ε + U[(25/16)μ(1+η/L₀)²+bν(r₊+λ)²] + j₀.

Here ε=.0068 in case 1 and zero elsewhere, j₀=0 in cases 5,8,9,10 and
3U/4 otherwise. Indeed the excess on A_D costs at most ε.
Since c≤1 we have K_v≤(K₀+v)²/K₀. The right side is convex in K₀,
so checking the upper bound at both endpoints suffices.
Substitution of U=.0289 verifies the table. In particular
E²≤10(In+J)≤144. The Lean theorem `price_table` evaluates
these rational tests directly in the kernel.

## Exact rectangle exclusion

Let x,y,z denote the two heavy loop costs and mutual cost, M the
selected loop cost and Z the selected nonloop horizontal cost
counted once. Write s₀,s_d for the loop and heavy-step totals.
Using the horizontal and heavy estimates of #8477 with the new weights gives

    R+M+2Z+F+G ≤ N,    Z+z ≤ 2,    N=8 or 10,
    H² ≤ m(s₀ M+2s_d Z),
    ax+by+(1−U)z+aF+bG ≤ 2.

Indeed the selected classes use at most four or five rows.
The two terms for each class are at most
√((1−σ_X)s₀ M_X) and √(2σ_X s_d Z_X) by Cauchy on
the loops and the cost identity on the single possible step.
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

### The largest head limits the smaller heavy site's contacts

Let c₂=be and locally write P=Σ m_j s_(j−i) for the smaller heavy site i.
Let M,N be the two largest light masses and q the contact to the
site of mass M. The matching for that contact uses no other edge
incident with this site. The other contact matchings can charge at
most N per unit incident there. Charge every included edge to
one light endpoint, preferring the largest when present. Then

    P ≤ M(U−M)+N(M−q)+Mq ≤ M(U−M)+N(M−c₂)+Mc₂.

The second step uses M≥N and q≤c₂. If M≥c₂, substitute N≤U−M
to obtain 2P≤U²+c₂² by the square (2M−U−c₂)². Otherwise drop
the nonpositive N term and use 4M(U+c₂−M)≤(U+c₂)².
Row Cauchy gives b e²≤(2−y−z)P, hence

    b[2−b(2−y−z)] e² ≤ (2−y−z) U².

### Interval update

Cover b∈[l,h]⊂[.0045,.48875], r∈[v,w]⊂[0,1], U∈[u₀,L]
with .0225≤u₀≤L≤.0289, and δ=s_d−br∈[i,j]⊂[0,.01445].
This last quantity counts light mass on the heavy step once per
unordered edge. Reject 5h<u₀, 2l+u₀>1 or 2i>L.

Let c₁,c₂ be the total contact masses from the respective heavy
sites, including unselected classes. Then c=c₁+c₂≤U−2δ.
For 0≤p≤q≤16 restrict to the slice
p(U−2δ)≤16c≤q(U−2δ). This covers zero residual mass too.
Starting with [0,16], bisect these integer ranges only as needed.
Put

    A=p(u₀−2j)₊/16,    L′=q(L−2i)/16,
    α=1−h−L,    β=1−l−u₀,    S=1−2lv−2i−2A,    T=hw+j,    u=√L.

Thus A≤c≤L′, α≤a≤β and s_d≤T. Counting both directions of the
step and every contact gives s₀+2(c−A)≤S. In fact S>0. If A=0 this follows from
2s_d<1 since the singleton class has positive mass and cannot use
the heavy step. Otherwise p>0. For δ<j we have A<c by strictness
in the floor estimate. For δ=j we have i<δ since every interval
has positive width. Either strict inequality gives S>0.

For x,y,z start with the lower bounds

    X=(1−(hw+L′)/α)₊²/S,
    Y=(1−w−min(L′/l,√(2 min(L,L²/l))))₊²/S,
    Q=max((v−√(w min(L,L²/(2l))))₊/β, lv²/(βT)).

A subscript + means maximum with zero. The second term of Q
uses a s_d z=b r², including at absence.

### Remaining row and step allowances

Reject Y+Q>2. For λ>0 all heavy contacts count in G. The checkers
may separately test G≤1 and G≥1, requiring both to close. In
the first test use R′=min(1,2−Y−Q), and otherwise R′=2−Y−Q.
Use g=1 as a lower bound on G in the second test. With λ=0
use the unsplit upper bound for all contacts.

Let s be the sum of the smaller site's five contact label totals.
Every counted edge is a contact or an unordered nonhorizontal
light edge. Such light edges have total at most (U−2δ−c)/2.
Thus s≤(L−2i+L′)/2. In the largest-head argument P≤bs,
so intersect the bound on e with

    √[R′ min((L−2i+L′)/2, L²/(l(2−hR′)))].

Recompute Y after each update, three times in the interval check
and four in fixed point. Keep F′ as the minimum of L′ and all
upper bounds on he, so c₂≤F′≤L′. Independently, the other edges on the heavy step have total
cost at most 2−z. Returning to the step product sum P, we have δ²≤(2−z)s_d P. Reject a box if

    4i² > (2−Q) T min(L²,2hL).

These tests use the same hypothetical table as the subsequent circle
and horizontal bounds. They impose necessary inequalities separately.

### Recovering a shared loop surplus

Let c₁,c₂ be the contact masses from the two heavy sites to all
five light sites. Symmetry and the total mass identity give

    c₁,c₂ ≥ 0,    A≤c₁+c₂≤L′,    s₀≤S−2(c₁+c₂−A).

Set B′=(F′−A)₊. Define

    k=(1−(hw+L′)/α)₊/S,    j=(1−w−F′/l)₊/S,
    p=k/α−k²,             q=j/l−j².

Here j,p,q are local variables unrelated to the slice indices.
If either slope is negative use the initial bounds and Δ=0.
Otherwise set

    X=k²(S+2(L′−A)),    Y=j²(S+2B′),
    H₀=min(pL′+qF′, j²L′+qF′, pL′+k²F′,
            pF′+j²(L′−F′)+k²F′),
    Δ=2 max(0, H₀+j²(F′−B′−A),
            min(k/α,j/l)F′−k²(L′−A)−j²B′).

To verify, put h₁=1−(br+c₁)/a and h₂=1−r−c₂/b.
Then s₀x=h₁² and s₀y=h₂². The square (h₁−ks₀)²≥0 gives
x≥2kh₁−k²s₀, valid also when s₀=0 since then h₁=0.
For k>0 we have h₁≥kS+(L′−c₁)/α. After multiplication by k
the inequality holds at zero too. Using the lower contact floor
and doing the same at the second site gives

    x ≥ k²S+2[(k/α)(L′−c₁)+k²(c−A)],
    y ≥ j²S+2[(j/l)(F′−c₂)+j²(c−A)].

Nonnegative slopes give x≥X and y≥Y, using c≥A for F′<A.
After subtracting X and Y, the sum of the remainders divided
by two is at least

    p(L′−c₁)+k²c₂+q(F′−c₂)+j²c₁+j²(F′−B′−A).

The first four terms are affine. Evaluate them at (0,0),(L′,0),
(0,F′),(L′−F′,F′) to obtain H₀. Alternatively drop both
nonnegative c−A terms before subtracting and use L′+F′−c≥F′.
This gives the second price in Δ. Thus x+y≥X+Y+Δ. Rounding the
directions down preserves both initial tangent inequalities.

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

Start f,g at zero (g=1 on the upper G branch) as lower bounds on F,G and e at 12 as an upper
bound on E. Reject heavy row violations, nonpositive circle
denominators and negative circle budget. Put p=4 for λ=0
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

For λ=0 fix one selected class with relative masses p,q,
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

In cases 5,8,9,10 the third class is a singleton. Append its loop
coordinate with first squared norm at most λ². This replaces
2 by m in the previous estimate and only increases the derivative.

### One step bound for both the horizontal and row estimates

In cases 0,1,2,7, rescale the step coordinate in the horizontal
Cauchy inequality by √(3/2) and its partner by √(2/3).
The first squared norm grows by at most (.6+λ²/2)/2. Hence

    m′=m+.3+λ²/4,    H² ≤ m′(S M+4T Z/3).

Use this with M₊ and Z≤2−Q. In cases 4 and 5 do the same rescaling
in the circle argument. The first norm grows by at most .75/2
while retaining the full deduction on the loops. This gives

    H² ≤ (m+3/8−Z²/32)(S C₀+4T Z/3).

At 17T≥S C₀ the product increases on [0,2]. Its derivative
times 96 is at least 304T−6S C₀ Z−12T Z²≥0. Use Z=2−Q then.

### Iteration

Intersect the stated upper bounds for H and set

    H₋=(d−ue)₊,   P=(n−H₊−ue)₊.

Then H₋≤H and P≤aF+bG. Reject d>H₊+ue. The row costs satisfy

    W₀=(H₋²/m−(S−T)₊ M₊)₊/T ≤ M+2Z.

This follows from H²/m≤T(M+2Z)+(S−T)₊M₊. In cases 0,1,2,7
raise W₀ to at least (3H₋²/m′−(3S−2T)₊M₊)₊/(2T) by the
rescaled inequality. When λ>0 all horizontal edges count in Z, so also raise W₀ to
at least 8i²/(T min(L²,2hL)) using the step product bound.
Update the lower bounds on F,G (retaining the branch floor) by

    f=(P−h(2−Y−Q))₊/β,    g=(P−β(2−X−Q))₊/h.

Either the previous or the updated g gives

    R₊=N−W₀−P/β−(1−h/β)₊ g ≥ R,

since β(F+G)≥aF+bG+(β−h)₊G. Reject negative R₊. As
d≤H+tE, an upper bound for n−H−ρtE is n−H₋−ρ(d−H₋)₊.
This uses 0≤ρ≤1. Substitute this expression in the table
to obtain V₊ and reduce e to min(e,√(V₊ R₊)). Repeat the
strict rejection. Every iteration bounds the same law. At
the iteration limit both children must pass. The checkers
fail on exhaustion of subdivision.

## Consequence for the face problem

Use the millionth coordinates of [#8493](https://github.com/isogeny-labs/crypto/pull/8493).
For either face anchor X with satellite x, write V for the mass
outside the face and Y for a million times the larger squared
satellite ratio. We have x≤X, 10⁶x≤XY, X+x+V>28900 and
Y+V>28900, using the opposite pair and the two anchors.

* At V≤24000 we get X>2450, Y>4900 and XY>23892400.
* At V≤26000 we get X>1450, Y>2900 and XY>8383900.

Indeed failure of the first product bound gives x≤23.8924, hence
X>4876. Failure of the second gives x≤8.3839, hence X>2891.
Multiplying by the respective bound on Y gives a contradiction.
These are input estimates for the next cover. The exclusion of
intact faces beyond .018 and the full interior comparison remain open.

## Reproduction and proof boundary

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP and
GNU xargs. The builds use assertions and undefined-behavior checks.
The GMP checks cover 21 pairs, 252 unsigned label partitions,
14,850 joint contact fixtures and 17,073 evaluations of the slice
inequalities, including slices meeting at a common endpoint.
The 47,880 pooled examples include 20,160 switching visits and
3,402 examples with σ>.6. These fixtures check formulas separately
from the two exhaustive covers.

Both covers start with the four continuous intervals above. A
node represents the product of these intervals with a contact
slice. A strict rejection on the whole slice closes it. When the
smaller site may have low mass the programs can also reject both
G branches. A slice half can be removed only after it passes.
If neither half passes, a worker can subdivide both or keep the
whole slice and bisect a continuous axis. Every bisection shares
its endpoint. Neither program accepts a node at a depth limit.
There is no reliance on selecting a particular subdivision order.

* `audit.cpp` uses binary64 nearest mode, no contraction and one
  step outward for every interval operation, including square roots.
  Decimal input bounds are expanded by one step. Exact binary
  doublings are used in some tests. The program uses weights
  2,1,.5,1.2 for b,r,U,δ, eleven updates, divisor 250 and the
  previous g. It starts testing halves at depth 18, branching on
  unresolved halves from depth 25. It excluded 62,097,810 boxes.
* `verify.cpp` uses signed 128-bit integers in units of 10⁻⁸.
  Positive upper bounds round by ceiling division, lower bounds
  by floor division. Square roots proposed by floating point are
  checked by exact squaring. The gain uses downward rounded slopes
  and upward rounded subtractions. It starts with three b ranges,
  weights 20,12,3,9, thirteen updates, the weaker divisor 260,
  the updated g and H₊ capped at n. Its slice depths are 17 and
  24. It excluded 82,642,806 boxes.

The cases were run as separate processes. The 26 lines in replay
order are recorded in `check.txt`.

Run `lean Pair289.lean` under Lean 4.35.0. The axiom audit passed
224 declarations including 208 named theorems with no failures
or trusted native proofs. The file includes the earlier estimates.
The new proofs cover the scaled contact bracket and positivity of
S, packing of the smaller site's contact labels, the two slice
tangents and joint prices, step reserve, singleton tilt and the
two face products. `price_table` checks the eleven rational cases
in the kernel. `priced_iteration` combines the discounted charge
and row reserve to bound the updated error. `pair289` transfers
exclusion of the ordered strip to every pair. The table reduction,
the previous threshold from #8492 and the concrete arithmetic
and traversal of the covers remain external to Lean.
