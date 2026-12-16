# A third light class strengthens concentration on the punctured cube

Every positive-marginal symmetric probability table passing at
budget two on the binary cube punctured at 111 has

* **more than .0025 mass outside every site**, and
* **more than .001296 mass outside every pair**.

The pair bound is 3.6 times the .00036 of
[#8474](https://github.com/isogeny-labs/crypto/pull/8474).
The improvement comes from a choice between two and three class
equations. If the third class has little mass it limits the errors
in the first two equations. Otherwise its own equation gives a
third unit of demand with at most five light rows in total.

Let m be the marginals of the table q. Let s denote the mass on a
directed real difference w=j−i. Set z_ij=q_ij²/(m_i m_j s_w),
zero at absence. Every row and directed label sum of z is at most two
and the circle constraint is

    Σ_i z_ii/(1−Σ_j z_ij²/8) ≤ 2.

These conclusions apply at the boundary minimum by monotonicity.

## Common estimates

Call the distinguished site or pair heavy. Write U for total light
mass and t=√U. With a pair, project light offsets from one heavy site
modulo the line of the heavy step, identifying opposite projections.
This gives classes. For a singleton take each light site as one class.
For each selected class of mass B split its row mass divided by B as

    1 = A+h+g.

Here A counts heavy contacts, h counts horizontal entries (loops
and steps parallel to the heavy step), and g counts other light
entries. All horizontal partners stay in the class. A nonzero step
is a matching even with orientation forgotten, since no binary site
can both start and end the same step. Each unsigned contact label
determines its class. In the singleton case this uses the fact that
the heavy site cannot be a midpoint.

On one unsigned contact label let f count the contact mass once,
s be its directed total, and P the sum of products of endpoint
masses over remaining light edges counted once. The matching and
Cauchy give, with zero terms at absence,

    f²/s ≤ B Σ m_i z_ij,       (s−f)² ≤ 2sP,

where i is heavy. The first inequality sums light endpoint masses
at most B. The second uses symmetry and the label budget. Thus
(f−f²/s)²≤2fP. Summing by Cauchy gives

    A ≤ weighted contact cost + te,   e² ≤ 2A ΣP/(BU).

Write g=tj. If for each selected vertex v its other light partners
w satisfy Σ m_w s_(w−v) ≤ κ BU, Cauchy gives j²≤κ R, where R is the
sum of costs on those other entries in the selected rows. Indeed the
sum of products m_v m_w s_(w−v) is at most κ B²U.

For a fixed v the nonhorizontal labels in that sum are distinct
even up to sign. Their directed totals sum to at most U, since
each unordered edge occurs at most once and touches a light site.
Also, suppose a step leaves the direction space of an affine hull
containing the heavy sites, and every outside class has mass at most
B. Then f≤B and P≤BU, charging each matching edge from one outside
endpoint. Hence s≤kB whenever (k−1)²>2kU and k>1, by monotonicity
of (x−1)²/x above one. We use k=1.08 for singletons and 1.06 for
pairs.

Below, H,E,J denote sums of h,e,j over the selections. Subscripts
index selections. We reuse R for the sum of the selected R_i.
Cauchy gives E²≤(Σ 2ΣP_i/(B_i U)) Σ A_i and J²≤(Σ κ_i) R.

## Singleton

Suppose U≤.0025, so t≤.05. Starting with the heavy site, choose
a largest-mass vertex outside the current affine hull and add it.
The seven sites span dimension three, so this gives three choices.
Each has one contact label leaving the old hull, so ΣP_i≤B_i U.
Other partners outside the old hull have mass at most B_i. For those
inside, the step leaves the old hull and its total is at most 1.08B_i.
Thus the three κ values can be taken as 1, 2.08, 2.08.

Write A for the sum of contact fractions, F for the unweighted
contact cost, M for the sum of selected loop costs and x for the
heavy loop cost. We have

    E²≤6A,   J²≤5.16R,   A≤F+tE,   F+x≤2,
    3≤H+F+t(E+J),   H²≤3M,   R+F+M≤6.

The loop estimate uses s₀≤1. The heavy loop entry is at least
1−2U, so x≥.995²>.99. Initially E+J≤10 from A≤3 and R≤6.
Then E²≤6(1.01+.05E) implies E≤2.7 and

    R≤3+H−H²/3+.5≤4.25,     J≤4.7.

The heavy circle term is at least .99/(1−.99²/8)≥1.128.
Hence H≤1.618, contradicting 3≤1.618+1.01+.05·7.4.

## Pair geometry and the cutoff

Suppose U≤L=.001296, so t≤u=.036. Denote the three largest class
masses by B≥C≥D and set V=U−B−C. The following facts are checked
on the full cube in Lean and independently on the punctured cube
in C++.

* After bit complements and coordinate permutations the heavy sites
  are 0 and 1, 3 or 7. Projections of bits x,y,z are respectively
  (y,z), (x−y,z), (x−y,x−z). The kernel in each case is the heavy line.
* Each class contains at most two sites, so at least three classes
  remain. Parallel nonzero projections are equal up to sign. No
  light projection is twice another up to sign. The first class and
  the heavy sites therefore span a plane with no other sites.
* On contact labels of class c, no light edge touches c. Neighbors
  of a vertex with projection v lie in at most two classes, v±c.
  A step between distinct classes can have heavy contacts only in
  a third class. A step within a light class has no heavy contacts.

### Small third class, 8D≤C

Use just the first two classes. On the first class's contact labels
no light edge lies wholly in the second class. Charge from the
second class at most 2D per vertex mass, since neighbors lie in
at most two remaining classes. Charge edges within the remainder
half at each end. Interchange the first two classes for the second
estimate. This yields

    ΣP₁≤D(2C+V),    ΣP₂≤D(2B+V),
    ΣP₁/(BU)+ΣP₂/(CU) ≤ 2D/C ≤ 1/4.

For a step between the selected classes the contact mass is at
most D. The step leaves the first plane, hence P≤CU and s≤1.06C.
Thus s−f≤√(2sCU)≤.06C and s≤.185C. Within either class a
nonhorizontal step has f=0, so s≤2U². For remaining partners use
their mass bound D and the sum of directed totals. Consequently

    κ₁ ≤ 2U + .185 C²/(BU) + D/B,
    κ₂ ≤ 2U + .185 B/U + D/C,
    κ₁+κ₂ ≤ 4U+.185+.25 ≤ .45.

Here and below κ denotes the least admissible coefficient. In total

    E²≤.5(2−H),    J²≤.45R,    R≤8,    E+J≤3.

### Large third class, 8D≥C

Use three equations. For class one, no contributing light edge
touches it. Sum mass times neighbor mass at most 2B over its
complement and halve. For class two charge from the first class
at most 2C per vertex mass, and charge edges wholly outside the
first class half at each end. For class three the same bound works
since its step also leaves the first plane. Hence

    ΣP₁≤B(U−B),   ΣP₂,ΣP₃≤C(U+B).

The three normalized coefficients for E² sum to at most
2(1−B/U)+2(1+B/U)+4C/D≤36. For class one use 1.06B on steps
outside the class and 2U² on nonhorizontal steps within. For class
two use partner masses at most C outside the first plane and label
totals at most 1.06C for partners inside it. The same calculation
for class three costs at most an additional factor C/D. Thus

    κ₁≤1.06(1−B/U)+2U,   κ₂≤1+1.06 B/U,   κ₃≤2.06 C/D,
    E²≤36(3−H),    J²≤18.6R,    R≤10,    E+J≤25.

The row cap counts the five light vertices only once.

## Joint horizontal and circle charges

Write n=2 or 3 for the number of selections, N=8 or 10 for the
row cap, and I,K for the multipliers in E²≤I(n−H), J²≤KR.
Let a≥b be the heavy masses, x,y their loop costs and z their
mutual cost. Write F,G for the unweighted contact costs to selected
classes from each heavy site. Put d₀=ax+by+(1−U)z. Then

    n ≤ H+aF+bG+t(E+J),       d₀+aF+bG ≤ 2.

Let M be the total selected loop cost, Z the sum of horizontal
nonloop costs counted once. Symmetry gives

    R+M+2Z+F+G≤N,      Z+z≤2.

For shares p,1−p within a class, padding with zero as needed,
the loop and edge bounds followed by Cauchy give

    h_i ≤ √((1−2p(1−p))s₀ M_i)+2√(p(1−p)s_d Z_i)
        ≤ √(s₀ M_i+2s_d Z_i),
    H² ≤ n(s₀ M+2s_d Z).

Here s₀ and s_d denote the loop and heavy-step totals. A heavy
circle term costs at least

    c(x,z,F)=x/[1−(x²+z²+F²/5)/8]

since at most five contacts contribute F. Each light loop of cost
v consumes at least v+v³/8. The sum of cubes over at most five
selected sites is at least M³/25 by convexity. For any upper bound
C₀≤2 on the remaining circle budget this gives

    M+M³/200≤C₀,    M≤C₀−C₀³/250.

For the second inequality split at M=.94 C₀ and use .94³>.8.

## Rectangle verification

By the singleton result b>.0025−L>.0012. Write the mutual entry
as br. Cover b∈[l,h]⊂[.0012,.5], r∈[v,w]⊂[0,1]. Set

    α=1−h−L,   β=1−l,   S=1−2lv,   T=hw+L/2.

Thus α≤a≤β, s₀≤S and s_d≤T since remaining edges on that step
match light endpoints. Reject S≤0 since 2br≤1−U. The smaller
heavy site loses at most U to light sites and at most √(2b)U
by row Cauchy with contact label masses at most U. Its relative
loss is thus at most .06. Lower bounds for x,y,z,d₀+n−2 are

    X=(1−(hw+L)/α)₊²/S,    Y=(1−w−min(.06,L/l))₊²/S,
    Q=v²/[(v+L/(2l))β],    d=αX+lY+(1−L)Q+n−2.

Use monotonicity of r²/(r+c) for c>0 in the mutual cost.

Initialize the upper bound e on E+J as above. Start contact floors
f,g at zero. Reject a heavy row violation, nonpositive circle
denominator or negative available budget. Iterate the following
bounds, all necessary for the same passing law.

    C₀=2−c(X,Q,f)−c(Y,Q,g),   M₊=C₀−C₀³/250,
    H₊=√(n[S M₊+2T(2−Q)]),    H₋=(d−ue)₊,
    P=(n−H₊−ue)₊ ≤ aF+bG.

Reject d>H₊+ue or H₋>n. Since H²/n≤T(M+2Z)+(S−T)₊ M₊,

    W=(H₋²/n−(S−T)₊ M₊)₊/T ≤ M+2Z,
    R₊=N−W−P/β ≥ R.

Reject R₊<0. Decrease e to the minimum of its old value and
√(I(n−H₋))+√(K R₊), and repeat the strict rejection test.
The opposite heavy row's remaining capacity gives new floors

    f=(P−h(2−Y−Q))₊/β,     g=(P−β(2−X−Q))₊/h.

After eight rounds the GMP program requires both children of
any unresolved rectangle. Reaching the depth limit fails. Roots
are rounded up on a 10⁻⁷ grid and checked by squaring.

## Verification and scope

Run `sh replay.sh` with GNU C++17, GMP and Python 3. The geometry
and GMP programs passed under undefined-behavior sanitization.
A separate Fraction checker starts with three strips, alternates
axes, rounds roots up on a 10⁻⁹ grid, retains monotone contact
floors and uses ten rounds with the weaker cubic divisor 260.

| Selected classes | GMP rectangles | Fraction rectangles |
|---|---:|---:|
| Two | 11,596 | 17,679 |
| Three | 386 | 538 |

Run `lean PairGeometry.lean` with Lean 4.35.0. The axiom audit passed
75 declarations including 71 named theorems, with zero failures
and no trusted native proofs. Lean checks projected geometry, scalar
singleton exclusion, contact and partner charges, the cubic correction,
and the generalized error update and rejection inequalities. The
table-to-scalar translation and continuous covers remain external.

For the face chart in [#8476](https://github.com/isogeny-labs/crypto/pull/8476)
at off-face mass at most .001, these results yield X>148, Y>296
and XY>355000 in millionth coordinates. The final Lean theorem
checks this implication. The global interior comparison remains open.
