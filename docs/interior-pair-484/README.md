> **Working draft.** The fixed-point cover passed. The independent interval cover still needs cases 3 and 4. Until then, replay will show two extra lines against the partial transcript.

# More than 4.84 percent outside every pair

**On the binary cube punctured at 111, every symmetric probability
table with positive marginals passing at budget two leaves strictly
more than .0484 mass outside every pair.** This raises the .04
threshold of [#8506](https://github.com/isogeny-labs/crypto/pull/8506)
by 21 percent.

We refine the prices from #8506 in two directions. A small third
class constrains the second heavy mass. Large horizontal shares in
the first two classes limit the mass any one matching can reach.
For sparse horizontal edges we double their weight in a Cauchy
estimate and use the same estimate to reserve row costs. The
last section derives a sharp input to the face problem of
[#8509](https://github.com/isogeny-labs/crypto/pull/8509).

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
complement mass U is minimal among pairs. By #8506 and the
ordering of the five light sites,

    .04 < U ≤ 5b,    .008 < b ≤ (1−U)/2 < .48.

Suppose U≤L=.0484. All uses of the ordering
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

Give B,C,D weights 1,1,λ. Write n=2+λ and m=2+λ².
Let h_X be the fraction of row mass in X on horizontal entries.
Put H=h_B+h_C+λh_D. Let F,G be the **unweighted** costs of
all contacts at the two heavy sites. Count each nonhorizontal
light edge twice in the cost R, once at each endpoint. Keep
all five light rows even when λ=0.

## One price per label

Choose a discount 0<γ<1. Put w_B=w_C=γ and w_D=γλ.
The sum of the weighted nonhorizontal fractions is γ(n−H).

Consider one unsigned crossing label with light edges between
classes X,Y and possible heavy contacts to the third class Z.
Here X,Y,Z also denote class masses. Let q be the sum of its
light entries, f the sum of contacts and s=q+f. Write P for
the sum of endpoint products of the light edges, including those
with zero entries. Write L for their cost sum counted once, and
C for the sum of contact costs multiplied by the corresponding
heavy marginal. Since each label is a matching, Cauchy gives

    q² ≤ P s L,    f² ≤ Z s C.

Indeed the light partners of the heavy sites on this label are
distinct and their masses sum to at most Z. The accounting
required for this label, with d=w_X/X+w_Y/Y and w=w_Z, is

    d q + w f/Z ≤ C + 2t L.

It suffices to choose t≥0 so that

    P [d + Z(d+w/Z)²/(4(1−w))] ≤ 2t.                    (1)

For s>0, multiply the requested bound by Zs and use the
contact inequality. The remaining expression on the left is

    Zd q² + (Zd+w)fq − (1−w)f²
    ≤ [Zd + (Zd+w)²/(4(1−w))] q² ≤ 2t Zs L.

The first inequality completes a square and the second uses (1).
At absence the bound holds directly. A label with only contacts
has s=f and is covered by w≤1. In particular none of this
requires dividing by w.

### Internal labels

A nonhorizontal label within classes has at most two edges and
no heavy contacts. Put s=∑ q_e and L=∑ z_e, both counted once.
The sum of endpoint products is at most U²/4, so s≤U²L/4.
An internal edge of X satisfies (2q_e/X)²≤s z_e. Consequently

    (∑ 2q_e/X_e)² ≤ 2sL ≤ U²L²/2.

Thus 2γτ L suffices for the discounted internal fractions when
8τ²≥U². The table checks this whenever such edges are possible.

### Class ratios and direct terms

Put k=(1/B+1/C)²BCD/U, c=(B+C)/U, r=D/C and l=C/B. Then

    k=r(1+l)²/(1+l+rl),    r≤k≤4/3,
    K=(1/B+1/C+λ/D)²BCD/U,    kK=(k+λc)².

For the upper bound on k use 4(1+l)≥3+2l+3l²≥r(3+2l+3l²).
For a crossing XY let μ bound P/(XY), and Y₀ bound dXY/(γU).
On BC use Y₀=1. On BD and CD the larger of the two direct
terms is

    (D+λB)/U = (λ+rl)/(1+l+rl).

If r≤r₊, use Y₀=max(λ,(λ+r₊)/(2+r₊)). The fraction
increases with r. Clearing the denominator at r₊ leaves
an affine inequality in l, so check l=0,1. Take r₊ to be
the smaller of 1 and the upper endpoint of the k interval.

On k≤1 use c≤1. On [1,4/3] use kc≤1, hence c≤(7−3k)/4
by (k−1)(4−3k)≥0. Indeed (1+l)³≤(1+2l)² and

    (1+l+rl)²−r(1+2l)²=(1−r)((1+l)²−rl²) ≥ 0.

These bounds on c give the following ceilings for K. Multiply
by k and check the square of the affine numerator against the
linear right side at both endpoints, splitting at 1. In the
first interval K=k directly.

| Column | k | λ | γ | K ceiling |
|---|---|---|---|---|
| 0 | (0,.03] | 0 | .989 | .03 |
| 1 | [.03,.08] | .05 | .935 | 16/75 |
| 2 | [.08,.2] | .12 | .878 | .512 |
| 3 | [.2,.5] | .4 | .780 | 1.8 |
| 4 | [.5,4/3] | 1 | .650 | 4.5 |

Each column also gives a mass test. Since B,C≤2b and D≤r₊C,
we have U≤(4+2r₊)b. In particular the first column forces
b>.04/4.06 even though the global strip permits b just above .008.

A further analytic refinement is available independently of the
cover. Put p=B/(B+C) and F=(k+λ)²/k. Then 1−c=kp(1−p)
and F−K≥2λ(1−c). For α≥0 this implies

    (D+λB)/U + αK ≤ αF + λp + (1−2αλ)kp(1−p).

Indeed the direct term is 1−c+λpc. For any nonnegative upper
bound h on (1−2αλ)k, the last two terms are at most λ when
h≤λ and at most (λ+h)²/(4h) for h>0 by completing the square.
This can exploit a common class shape on side labels with
α=γ/(4(1−γ)). The numerical certificate uses the separate ceilings.

### Matching and the singleton row

For each class X put σ_X=2pq when its two sites form a
heavy-step edge, p and q being their shares. Set σ_X=0
otherwise. Put σ=σ_B+σ_C. For σ>.5 both B,C have horizontal
edges, since each summand is at most .5. D is then a singleton
and there are no internal nonhorizontal edges. On BC, complete
the matching to a bijection. Twice the sum of relative products
is at most the sum of all four squared shares, or 2−σ.
For σ≥.75 each of B,C has 2pq≥.25, giving share at most .86.
For σ≥.875 the lower bound is .375, giving share at most .75.
A side matching touches the singleton at most once.

| Cases | σ | μ on BC | μ on BD, CD |
|---|---|---|---|
| 0–4 | [0,.5] | 1 | 1 |
| 5–9 | (.5,.75] | .75 | 1 |
| 10–14 | [.75,.875] | .625 | .86 |
| 15–19 | [.875,1] | .5625 | .75 |

Each group uses the five k columns in order. At σ=.5 use
the first group. Choose t=γτ on BC and t=γ(τ+ε/4) on BD
and CD. Entries below give (τ,ε) in millionths.

| Cases | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| 0–4 | 24380,0 | 25466,0 | 27240,0 | 48290,0 | 74761,0 |
| 5–9 | 18285,0 | 19100,3916 | 20430,21531 | 27410,83522 | 56071,74761 |
| 10–14 | 15238,0 | 15917,5405 | 17025,20696 | 22842,74753 | 46726,70276 |
| 15–19 | 13714,0 | 14325,2937 | 15323,16148 | 20558,62642 | 42053,56071 |

Indeed the left side of (1) is at most

    μ U γ [Y₀ + γ K/(4(1−w))].

Here w=γλ on BC and γ otherwise. At U=.0484 this is at most
2t by substitution. Lean checks these constants in `dual_rates484`.
The cost on BD and CD counted twice is at most four when ε>0,
because all these edges touch the singleton row of budget two.
Summing the label inequalities therefore proves

    γ(n−H−E) ≤ aF+bG,      E=τR+ε ≤ 10τ+ε ≤ 1.           (2)

The same R enters (2) and the five light row budgets below.

## Exact rectangle exclusion

Let x,y,z denote the two heavy loop costs and mutual cost, M the
light loop cost and Z the light nonloop horizontal cost
counted once. Write s₀,s_d for the loop and heavy-step totals.
Using the horizontal and heavy estimates of #8477 with the new weights gives

    R+M+2Z+F+G ≤ N,    Z+z ≤ 2,    N=10,
    H² ≤ m(s₀ M+2s_d Z),
    ax+by+(1−U)z+aF+bG ≤ 2.

Indeed all five light rows contribute to the first bound.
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

Cover b∈[l,h]⊂[.008,.48], r∈[v,w]⊂[0,1], U∈[u₀,L]
with .04≤u₀≤L≤.0484, and δ=s_d−br∈[i,j]⊂[0,.0242].
This last quantity counts light mass on the heavy step once per
unordered edge. Reject (4+2r₊)h<u₀, 5h<u₀, 2l+u₀>1 or 2i>L.

Let c₁,c₂ be the total contact masses from the respective heavy
sites, including all classes. Then c=c₁+c₂≤U−2δ.
For 0≤p≤q≤16 restrict to the slice
p(U−2δ)≤16c≤q(U−2δ). This covers zero residual mass too.
Starting with [0,16], bisect these integer ranges only as needed.
Put

    A=p(u₀−2j)₊/16,    L′=q(L−2i)/16,
    α=1−h−L,    β=1−l−u₀,    S=1−2lv−2i−2A,    T=hw+j.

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

Reject Y+Q>2. All contacts at the smaller site count in G. The checkers
may separately test G≤1 and G≥1, requiring both to close. In
the first test use R′=min(1,2−Y−Q), and otherwise R′=2−Y−Q.
Use g=1 as a lower bound on G in the second test.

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

### Additional mass bounds for small b

There is a second way to bound the label mass in the preceding
estimate. Take all nonhorizontal unsigned labels and count once per
edge. Let W be the mass of their light-light edges and t²=c₁+c₂+W
the total mass, t≥0. In particular s≤t²≤(L−2i+L′)/2.
With the initial X,Y,Q define

    P₁=√(βh(2−X−Q)),   P₂=h√R′,   P₃=h√10.

Reject a negative remaining row allowance first. Then

    c₁≤P₁t,   c₂≤P₂t,   W≤P₃t.

Indeed on any label there is at most one contact from each heavy
site. Its endpoint product is at most βh or h², respectively.
For the remaining light edges there are at most two per label by
the matching property on five sites. Their endpoint products sum
to at most 2h². Apply Cauchy within labels and then over labels,
using F≤2−X−Q, G≤R′ and R/2≤5. This is the aggregation in
`pool_charge`. Summing and cancelling t when positive yields

    t²≤(P₁+P₂+P₃)².

Let J be the smaller of this upper bound and (L−2i+L′)/2.
Use s≤J and reject A>C′=min(L′,(P₁+P₂)√J).
Let M₀ bound the sum of the five light loop costs. The light
loop mass is at least (u₀−2j−C′−2P₃√J)₊ by mass conservation.
Its square is at most S h L M₀ by Cauchy since the light
marginals have sum U and are each at most h. For M₀ one may
subtract the heavy circle terms at X,Y,Q with F≥0 and the
branch floor for G from two, omitting the shared gain.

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

By the heavy row inequality and (2), set

    B₀=2−αX−lY−min(α,l)Δ−(1−L)Q ≥ aF+bG,
    d=n−B₀/γ ≤ H+E.

Reject B₀<0.

Indeed ax+by≥αX+lY+min(α,l)Δ. The same surplus can be used
in the separate circle inequality. Let d₀ bound the true loop
denominator d₁ from above using X,Q and the lower contact cost.
Then d₀−d₁≥X(x−X)/4 and 1−d₁≥(X²+Q²)/8. Thus

    x/d₁−X/d₀ = (x−X)/d₁+X(d₀−d₁)/(d₀d₁)
               ≥ (x−X)(1+(3X²+Q²)/8).

Use the smaller slope for the sum of the two surpluses.

### Updating the remaining costs

Start f,g at zero (g=1 on the upper G branch) as lower bounds
on F,G and e at 1 as an upper bound on E. A larger initial
value also works. Reject heavy row violations, nonpositive circle
denominators and negative circle budget. Put p=5. There are at
most p contacts in a heavy row. With c(x,z,f)=x/[1−(x²+z²+f²/p)/8], compute

    C₀=2−Δ(1+(3 min(X,Y)²+Q²)/8)−c(X,Q,f)−c(Y,Q,g),
    M₊=C₀−C₀³/250,
    H₊²=m min(S M₊+2T(2−Q), M₊+2T(2−Q−M₊)₊).

The second horizontal bound follows from s₀+2s_d≤1, since the
two orientations of the heavy step have equal mass. In detail,

    s₀M+2s_d Z ≤ (1−2s_d)M₊+2s_d(2−Q)
                ≤ M₊+2T(2−Q−M₊)₊.

Each loop of cost j consumes at least j+j³/8,
giving M+M³/200≤C₀ and M≤M₊ by splitting at .94 C₀
as in [#8477](https://github.com/isogeny-labs/crypto/pull/8477).

### Charging the horizontal edge in both loop denominators

For cases 5–19 fix one of B,C as a class with relative masses p,q,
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

In cases 5–19 the third class is a singleton. Append its loop
coordinate with first squared norm at most λ². This replaces
2 by m in the previous estimate and only increases the derivative.

### One step bound for both the horizontal and row estimates

In cases 0–4, rescale the step coordinate in the horizontal
Cauchy inequality by √(3/2) and its partner by √(2/3).
The first squared norm grows by at most (.5+λ²/2)/2. Hence

    m′=m+.25+λ²/4,    H² ≤ m′(S M+4T Z/3).

Also use √2 and 1/√2 on the same two coordinates to get

    H² ≤ (m+Σ)(S M+T Z),    Σ=.5+λ²/2.

Use both with M₊ and Z≤2−Q. In cases 5–9 do the same rescaling
in the circle argument. The first norm grows by at most .75/2
while retaining the full deduction on the loops. This gives

    H² ≤ (m+3/8−Z²/32)(S C₀+4T Z/3).

At 17T≥S C₀ the product increases on [0,2]. Its derivative
times 96 is at least 304T−6S C₀ Z−12T Z²≥0. Use Z=2−Q then.

### Coupling row slack to the circle inequality

Let hᵢ be the sum of the seven costs in a light row.
Set sᵢ=2−hᵢ and s=Σ sᵢ. On a window s₋≤s≤s₊ we have

    R+M+2Z+F+G+s₋ ≤ N.

For the loop denominator dᵢ, distinguish the cost z′ of the
class step and apply Cauchy to the remaining six entries. Then

    1−dᵢ ≥ hᵢ²/56 + (7/48)(z′−hᵢ/7)²
         ≥ (1−sᵢ)/14 + (7/48)(z′−2/7)₊².

The excess term alone is also valid. If there is no such edge,
use seven-entry Cauchy and take the excess zero.

Let uᵢ be the squared relative site share times squared class
weight. Write σ_w=σ+λ²σ_D. Then Σuᵢ≤m−σ_w, with possible
strict inequality for two sites without a horizontal edge.
Write Σ for an upper bound on σ_w, taking .5+λ²/2 in cases
0–4, .75 in 5–9, .875 in 10–14 and 1 in 15–19. Set

    E′ = ∑ᵢ uᵢ (z′ᵢ−2/7)₊².

Weight the row bounds by uᵢ≤1 and charge the difference
m−σ_w−∑ᵢ uᵢ as additional loss. This bounds the loop part of
the first squared norm in the circle dot product by

    m−σ_w−(m−Σ−s₊)₊/14−(7/48)E′.

In cases 5–19, only B,C
can contribute to Z. Each step occurs in both endpoint rows,
whose squared shares sum to at least 1/2. Two-term Cauchy gives
4E′≥(Z−4/7)₊². Use e(Z)=(Z−4/7)₊ then and zero elsewhere.

Scale the first vector's step coordinates by √τ and their
partners by its reciprocal for τ=1,5/4,3/2. Cauchy gives

    H² ≤ [m+(τ−1)Σ−(m−Σ−s₊)₊/14−(7/192)e(Z)²] (S C₀+2T Z/τ).

When S C₀≤10T the product increases on [0,2]. The first factor
is at least 3/2 and decreases by at most (y−x)/8 from x to y
by the difference of squares. The second factor is at most 14T
and grows by at least 4T(y−x)/3. Thus the gain dominates the loss.
In this range evaluate all three bounds at Z=2−Q.

In cases 0–4 we can also take τ=2. We drop the excess term,
so the first factor is constant in Z. Without any guard use

    H² ≤ [m+Σ−(m−Σ−s₊)₊/14] (S C₀+T(2−Q)).

### Iteration

Intersect the stated upper bounds for H and set

    H₋=(d−e)₊,   P=γ(n−H₊−e)₊.

Then H₋≤H and P≤aF+bG. Reject d>H₊+e. The row costs satisfy

    W₀=(H₋²/m−(S−T)₊ M₊)₊/T ≤ M+2Z.

This follows from H²/m≤T(M+2Z)+(S−T)₊M₊. In cases 0–4
raise W₀ to at least (3H₋²/m′−(3S−2T)₊M₊)₊/(2T) by the
rescaled inequality. With doubled step weight also raise W₀ to

    (2H₋²/(m+Σ)−(2S−T)₊M₊)₊/T.

This uses 2(S M+T Z)=T(M+2Z)+(2S−T)M. All light step edges count in Z, so also raise W₀ to
at least 8i²/(T min(L²,2hL)) using the step product bound.
Update the lower bounds on F,G (retaining the branch floor) by

    f=(P−h(2−Y−Q))₊/β,    g=(P−β(2−X−Q))₊/h.

Either the previous or the updated g gives

    R₊=N−s₋−W₀−P/β−(1−h/β)₊ g ≥ R,

since β(F+G)≥aF+bG+(β−h)₊G. Reject negative R₊. Reduce e to min(e,τR₊+ε) and repeat
the strict rejection. Every iteration bounds the same law.
An inconclusive box requires subdivision. Both children must
pass and the checkers fail on exhaustion of subdivision.

## Consequence for the face problem

Use probability units. On an intact coordinate face write the
two anchor masses as X,Q and their satellites as x,y, each no
larger than its anchor. Let Y=max(x/X,y/Q). Write U for the
mass outside this **face**, c=.9516 and d=.0484−U. Take
.039≤U≤.048. Then X+Q<c and X+x+Q+y=c+d, so cY>d.
Thus Y>1/2379 and X>d/2 since X+x>d.

For a sharper product bound use D=c−Q. Every one of the
three outside sites has mass below D by the mixed pair constraint.
Hence U<3D. If QY≥D, then cY≥D(1+Y), so cXY>dD.
Otherwise X<D and

    dD ≤ D[X(1+Y)+QY−D] = cXY−(D−X)(D−QY) < cXY.

Consequently for either anchor

    XY > U(.0484−U)/(3c) ≥ 40/5947500.

The quadratic decreases on this band. This controls a satellite
of mass XYw² even as its normalized ratio w approaches zero.

The constant is sharp under just the marginal and pair constraints.
At U=.048 use three equal outside masses b=40/2500. Take
Y=40/2339, Q=2339/2500−e, X=2339/5947500+e and
x=XY, y=QY, where 0<e≤1/2500. These masses sum to one.
The largest pair is Q,b with sum c−e. Now XY=40/5947500+eY.
This family makes no assertion about feasible joint tables.
The intact-face threshold from #8509 remains .039.

## Reproduction and proof boundary

Run `sh replay.sh` on x86-64 Linux with GNU C++17, GMP and
GNU xargs. The builds use assertions and undefined-behavior checks.
The GMP checks cover 21 pairs, 252 unsigned label partitions,
13,230 joint contact fixtures and 15,387 slice checks. They include
45,360 mass fixtures, 311,040 crossing and 32,400 internal checks,
7,749 row examples and 28,611 monotonicity tests. These fixtures
check formulas separately from the two exhaustive covers.

Both covers start with the four continuous intervals above. A
node represents the product of these intervals with a contact
slice. The slack interval [0,10] can be tested whole, or in
quarters up to 2 with a final tail. Both programs can close a
whole remaining tail early. A strict rejection on the whole slice closes it. When the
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
  unresolved halves from depth 25. Interval count pending.
* `verify.cpp` uses signed 128-bit integers in units of 10⁻⁸.
  Positive upper bounds round by ceiling division, lower bounds
  by floor division. Square roots proposed by floating point are
  checked by exact squaring. The gain uses downward rounded slopes
  and upward rounded subtractions. It starts with three b ranges,
  weights 20,12,3,9, thirteen updates, the weaker divisor 260,
  the updated g and H₊ capped at n. Its slice depths are 17 and
  24. It excluded 302,086,038 boxes.

The cases were run as separate processes. The completed lines in replay
order are recorded in `check.txt`.

Run `lean Pair484.lean` under Lean 4.35.0. The axiom audit passed
322 declarations including 301 named theorems, with no trusted
native decisions. The file retains
the earlier estimates. New proofs include the ratio screen,
joint side-price bound, matching share cap, all twenty rational
price checks by kernel reduction, doubled step bounds, mixed
face estimate and its sharpness for marginal vectors. The theorem
`pair484` transfers rejection of the ordered strip to every pair.
The reduction from tables to scalar inequalities, #8506 and
the concrete traversal and arithmetic of both covers remain
external to Lean.
