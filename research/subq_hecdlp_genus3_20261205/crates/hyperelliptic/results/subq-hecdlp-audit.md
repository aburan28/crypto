# Sub-`q` HECDLP audit: controls, barriers, and the remaining novelty gate

Status: active research audit, 2026-12-04. This note records algorithms that
really do run below `q` on precisely scoped HECDLP families, but it does **not**
claim that any of them is a new algorithm.  The pairing and Weil-restriction
mechanisms below are prior art.  They are controls for the stronger goal of a
genuinely novel exponent move.

Throughout, the genus is fixed, `Q` denotes the cardinality of the field of
definition of the input curve, and `Q -> infinity`.  The active acceptance
target requires a prime DLP subgroup of order `Q^(g-o(1))`.  The weaker lower
bound `Q^(2+delta)` for fixed `delta>0` is used only as a nontriviality check:
below it, generic Pollard rho may already run below `Q`.

## What has actually reached below `Q`

### 1. Gaudry's Weil-restriction index calculus

Let `C/F_(p^e)` be a genus-`g` curve and put `Q=p^e`.  Restriction of scalars
turns `J_C(F_(p^e))` into the `F_p`-points of an abelian variety of dimension

```text
d = g e.
```

Gaudry's general-abelian-variety index calculus chooses a one-dimensional
decomposition base, solves fixed-size polynomial decomposition systems, uses
the double-large-prime graph, and performs sparse linear algebra.  Under its
stated decomposition and mixing heuristics its expected running time is

```text
p^(2 - 2/d + o(1))
  = Q^(2/e - 2/(g e^2) + o(1)).
```

Consequently quadratic base fields already give

| genus | field | expected exponent in `Q` |
| ---: | ---: | ---: |
| 3 | `F_(p^2)` | `5/6` |
| 4 | `F_(p^2)` | `7/8` |

The restriction-of-scalars group identity is exact and the published attack is
intended for the whole group, rather than a lower-dimensional Jacobian factor.
The Rust artifact in this PR recomputes only the exponent balance: it does not
verify an explicit bounded-degree restriction model, factor-base absolute
irreducibility/generation, decomposition density, graph mixing, or matrix
rank.  Those are recorded as false gates.  The method is also not new: the
journal version explicitly applies it to Weil restrictions of hyperelliptic
Jacobians over small-degree extension fields.

Nagao makes the hyperelliptic specialization concrete.  For `g=3,e=2`, take
the decomposition base of points whose `x` coordinate lies in `F_p`.  A
random class is represented by a degree-six Riemann--Roch divisor and forcing
its six support points into that base yields six quadratic equations in six
variables over `F_p`.  With a small factor base of size `p^(5/6)`, retain
relations containing four small-base points and at most two large primes.
The acceptance probability is `p^(-2/3)`; collecting `Theta(p)` graph edges
and solving the final `p^(5/6)`-column sparse system both cost `p^(5/3)`, or
`Q^(5/6)`.  Nagao reports a Magma decomposition experiment for exactly
`(g,e)=(3,2)`.  This is an especially plausible Rust reproduction target,
but it is still known algorithmics rather than a new exponent.

This control is important for terminology: a statement that only promises
"sub-`Q` for genus three" is already classical when extension fields are
allowed.  A novel target must at least improve the proof status or cover a
regime not already supplied by this method, such as generic prime fields.

Primary source: Pierrick Gaudry,
[*Index calculus for abelian varieties of small dimension and the elliptic
curve discrete logarithm problem*](https://doi.org/10.1016/j.jsc.2008.08.005),
Journal of Symbolic Computation 44 (2009), 1690--1702.  The older ePrint
version is [2004/073](https://eprint.iacr.org/2004/073).  See also Nagao,
[*Decomposition Attack for the Jacobian of a Hyperelliptic Curve over an
Extension Field*](https://eprint.iacr.org/2007/112), and Vitse,
[*Field extensions and index calculus on algebraic curves*](https://www-fourier.ujf-grenoble.fr/~viva/research/articles/AGCT.pdf),
for the explicit decomposition systems and the optimized framework.

### 2. An exact genus-three pairing control over `F_169`

Let

```text
k = F_13[u]/(u^2-2),       gamma = 1+2u,
C/k: y^2 = x^7-gamma,      Q = 169.
```

The element `gamma` has order `168`.  The curve is the simultaneous
quadratic and seventh-power twist of `C_0: y^2=x^7-1`.  Since `14 | 13+1`,
`C_0` is a quotient of the degree-14 Hermitian/Fermat curve and is maximal
over `k`; its Frobenius on the Jacobian is `[-13]`.  The twist cocycle changes
this to `13 alpha`, where `alpha(x,y)=(zeta_7 x,y)`.  Therefore

```text
P_C(T) = 13^6 Phi_7(T/13)
       = T^6 + 13 T^5 + 169 T^4 + 2197 T^3
         + 28561 T^2 + 371293 T + 4826809,

#J_C(k) = P_C(1) = 5,229,043.
```

The theorem-derived order is prime.  Rust also proves the order independently
of the uncomputed higher extension counts: a nonzero class is killed by the
prime `r=5,229,043`, while the Hasse upper bound is `14^6<2r`; hence the group
order is exactly `r`.  The full Jacobian group is cyclic and the seed is not a
small-factor artifact.  Moreover `ord_r(169)=7`.  The reduced Tate pairing
therefore embeds its DLP in

```text
mu_r subset F_(169^7)^*.
```

Finite-field NFS gives the familiar heuristic `L_(Q^7)(1/3)=Q^o(1)` target
cost.  On the family template the source generic cost is
`Q^(3/2+o(1))`; on the fixed seed Rust directly checks that the prime subgroup
exceeds `Q^2`, so Pollard is not already sub-`Q`.  This is nevertheless the classical
Frey--Rueck attack on a supersingular Jacobian.  The Jacobian is simple over
`k` but geometrically isogenous to `E^3`; "base-field simple" must not be
misreported as "absolutely simple".

The Rust `subq-audit` command also executes this fixed transfer.  It constructs
`F_(169^7)=F_169[z]/(z^7-gamma)`, rejects a reducible tower or degenerate
Miller support, evaluates the exact reduced Tate pairing on the fixed source
generator and target independently, and recovers `1,234,567` with target-field
BSGS.  The expected scalar is consulted only after the BSGS result replays.
This certifies the fixed classical transport, not the cited asymptotic NFS
solver.

Rubin and Silverberg construct the corresponding genus-three
superelliptic/hyperelliptic family, prove simplicity and cyclicity, and
compute its cryptographic exponent in Theorem 20 and Example 21 of
[*Supersingular abelian varieties in cryptology*](https://www.math.uci.edu/~asilverb/bibliography/ssavs.pdf),
CRYPTO 2002.  Their `n=7` member has the `Phi_14` polynomial; the displayed
`Phi_7` seed is its additional quadratic twist, not literally the same member.
Galbraith gives the general higher-genus Tate-pairing attack in
[*Supersingular curves in cryptography*](https://www.math.auckland.ac.nz/~sgal018/ss.pdf).

The natural asymptotic template takes primes `p == -1 (mod 14)` and the same
twist.  Its order is `Phi_7(p)`.  Proving that this polynomial has a prime
factor of size at least `(p^2)^(2+delta)` for infinitely many such `p` is an
open large-prime-factor problem.  The fixed prime seed proves the mechanism,
not that missing infinitude statement.

There is also a rigorous fixed-characteristic version already implicit in
Rubin--Silverberg.  Take their `q=13^m` with odd `m`, so the curve is over
`F_Q` with `Q=13^(2m)`.  Their Jacobian is cyclic of exact order
`Phi_14(13^m)=Q^(3+o(1))` and has pairing target `F_(Q^7)=F_(13^(14m))`.
Kleinjung--Wesolowski then gives expected `Q^o(1)` target DLP without an NFS
heuristic.  This is an infinite family of large *cyclic composite groups*;
the separate assertion that infinitely many members contain a prime factor
`>=Q^(2+delta)` remains unproved.

### 3. A rigorous fixed-characteristic genus-four control

Consider the genus-four hyperelliptic curve

```text
C/F_2: y^2+y = x^9+x^3+x.
```

Its Weil polynomial over `F_2` is `T^8+16`.  For every odd `n`, with
`Q=2^n`, the base-changed Jacobian has

```text
P_n(T)=T^8+Q^4,       #J_C(F_Q)=Q^4+1.
```

If

```text
r_n = (2^(4n)+1)/17
```

is prime, then `r_n=Q^(4+o(1))` and `ord_(r_n)(Q)=8`.  Thus Frey--Rueck moves
the `r_n`-DLP to `F_(Q^8)^*`.  Unlike the large-characteristic control, the
target theorem need not rely on NFS heuristics: Kleinjung--Wesolowski solve
finite-field DLP in fixed characteristic in expected time

```text
(2m)^(2 log_2(m)+O(1)) = exp(O((log log Q)^2)) = Q^o(1)
```

for extension degree `m=8n`.  Pairing evaluation is polynomial in `n`.
Consequently this is a rigorous expected `Q^o(1)` attack on every promised
member with such a prime `r_n`.

There is also an unconditional classical statement for the full Jacobian,
which does not require `r_n` to be prime.  Put `N=Q^4+1`.  Because

```text
gcd(P_n(1), P_n'(1)) = gcd(Q^4+1, 8) = 1,
```

the rational `ell`-torsion has rank one for every `ell | N`; hence
`J_C(F_Q)` is cyclic of order `N`.  Moreover `Q^4 == -1 (mod N)`, so
`ord_N(Q)=8`.  Nondegeneracy of the `N`-Tate pairing sends a generator to a
full-order element of `mu_N` for a proportion `phi(N)/N` of second arguments,
and this is an expected `O(log log N)` number of trials.  The same
Kleinjung--Wesolowski target theorem therefore gives an unconditional infinite
expected-`Q^o(1)` algorithm for these full cyclic Jacobian DLPs.  This is a
family theorem, not an assertion that every member contains a cryptographically
large prime factor; that stronger source-hardness gate remains open.

The toy member `n=3` has `Q=8`, `#J=4097=17*241`, and embedding degree eight
for the order-241 subgroup.  Larger proven prime seeds include `n=23`, where

```text
r_23 = 291280009243618888211558641.
```

The Rust `subq-audit` command executes this toy transfer end to end.  It
checks the `F_8` source arithmetic, the irreducible `F_(2^24)` target tower,
the order-241 source subgroup, and embedding degree eight; runs generalized
Cantor/Miller arithmetic; obtains independent nontrivial reduced Tate images
of the fixed source generator and target; and recovers `73` again with target
BSGS.  The reported Jacobian order is theorem-derived rather than reconstructed
from eight extension counts.  Target BSGS proves the fixed transport only: the
Kleinjung--Wesolowski asymptotic solver is cited, not implemented.

This again does not prove infinitely many hard prime-subgroup members:
infinitude of prime values of `r_n`, or even an infinite lower bound
`P^+(r_n)>=Q^(2+delta)`, is open.  For prime `n`,
`r_n=Phi_(8n)(2)`; primitive-divisor theorems force only factors congruent to
`1 mod 8n`, and known unconditional largest-prime-factor bounds are
`Q^o(1)`, far below the required `Q^(2+delta)`.  More importantly, the
algorithm is a composition of classical supersingular pairings with a known
finite-field DLP theorem.  It is a strong rigorous control, not a defensible
novelty claim.

Primary sources:

- Scholten--Zhu,
  [*Hyperelliptic curves in characteristic 2*](https://arxiv.org/abs/math/0012178),
  for the genus-four supersingular normal family;
- McGuire--Zaytsev,
  [*The number of rational points on hyperelliptic supersingular curves of
  genus 4 in characteristic 2*](https://doi.org/10.1016/j.ffa.2012.05.003),
  for the point-count classification;
- Balakrishnan--Belding--Chisholm--Eisentrager--Stange--Teske,
  [*Pairings on hyperelliptic curves*](https://cacr.uwaterloo.ca/techreports/2009/cacr2009-30.pdf),
  for generalized Cantor/Miller function tracking;
- Kleinjung--Wesolowski,
  [*Discrete logarithms in quasi-polynomial time in finite fields of fixed
  characteristic*](https://doi.org/10.1090/jams/985), JAMS 35 (2022), for the
  proven expected target-field algorithm.

### 4. Exact double-large-prime staged-tree verifier

The new double-large-prime artifact replaces the floating-point control with
an exact ledger.  Put `d=2g` and `M=p^alpha`.  Diem's staged-tree parameters
are

```text
alpha = 1-1/d,
tau   = 1-1/d+1/d^2,
M     = p^alpha,
Nmax  = p^tau.
```

The first grid `B^(d-1) x new` and the final grid `(B union T)^d` both have
tuple-count exponent `d-1+1/d`.  Tree construction, final relation
collection, and `M^2` sparse linear algebra balance at

```text
p^(2-2/d+o(1)) = Q^(1-1/d+o(1)).
```

Thus genus three has exact source-field exponent `5/6` and tree-storage
exponent `31/72`; genus four has `7/8` and `57/128`.  The exponent,
double-large-prime method, and staged-tree construction are prior art due to
Gaudry, Nagao, and Diem.

Rust also executes a mechanics-only genus-three transcript over the additive
group of order 101.  Seven Stage-1 factor-base-plus-large-prime edges grow a
star from the distinguished root `*` to seven large vertices; seven signed
two-large-prime chords give fundamental cycles.  The cycle matrix has full
row rank because every row has a unique chord, tree substitution cancels all
large endpoints, and the resulting `7 x 6` named-column matrix has an
answer-independent left kernel.  Its projections are 68 and 78, so extraction
returns `-68/78 = 82 mod 101`, and every raw relation replays.  This is a
finite algebra transcript, not a curve DLP or an asymptotic inversion.

The fixed `F_169` genus-three fixture now supplies a real curve execution.
Rust enumerates its 12 affine `x in F_13` factor points, all 12,376 unordered
six-point multisets, and 6,321 distinct canonical Cantor sums.  Fixed-beta
scans, without a DLP oracle, find three FP tree relations and four final
relations.  All raw curve equalities replay; tree substitution gives a
rank-three `4 x 3` factor-base matrix; a matrix-only kernel has projections
3,646,955 and 230 and recovers the fixed log `1,234,567`, which replays on the
curve before comparison with the external expected value.  Exhaustive fixed
tuple enumeration is not the missing varying-field inversion and is not
promoted to an asymptotic claim.

A direct Riemann--Roch chart now makes the missing inversion equations
explicit. For dense targets it has exactly six quadrics in six base-field
variables in genus three and eight in eight in genus four, with Bezout bounds
64 and 256. Rust exhaustively solves the normalized `F_169` chart for a
literal target, checks all 4,826,809 candidates, finds one completely split
solution, reconstructs six factor points, and replays their Cantor sum. A
second path compiles the six actual quadrics, constructs a certified
64-dimensional grevlex quotient, converts it to lex shape position, and
returns exactly the same three chart solutions without an `F_13` field scan.
The normalization executes the nonzero-leading-`B` dehomogenized chart; it
does not compute a homogeneous saturation ideal. This closes the fixed
integration gate, but not the genus-four, varying-field, scaling, or
asymptotic implementation gates.

A separate resource-capped `BigUint` path now crosses the next coefficient-
width boundary.  At a Pratt-certified 133-bit prime it validates a target with
an explicit nonsingular solution, constructs the exact six-variable Jacobian
determinant (degree six, 782 terms) and all seven Rabinowitsch equations, and
pins their canonical SHA-256.  A bounded grevlex-to-shape solver then proves
the six-equation ideal zero-dimensional, certifies its 64-dimensional quotient,
and enumerates every rational solution without scanning the field.  At each
returned point the symbolic determinant is checked by direct Gaussian
elimination; every nonzero determinant has one inverse coordinate, and every
lift replays the original seven equations.  This proves complete rational
projection/lift enumeration for the fixed 133-bit system.  An additional
shape-level certificate computes the determinant polynomial in the primitive
coordinate, removes the complete gcd-at-infinity factor, records a saturation
power and extended-Euclid inverse, transforms the appended-`z` basis, and
replays bivariate cofactors for both ideal containments.  It thereby proves
the fixed affine equality with the determinant-saturated ideal and returns
exactly the same rational lifts.  This is not a direct seven-variable
Groebner-basis computation, a genus-four complete solve, or a varying-field
execution.  The separate `F_169` projection still agrees termwise with the
word compiler and has three nonsingular solutions.

The post-large-prime structured-solve audit is equally scoped.  Under a
declared model of independent uniform stage-one factor-base supports, an exact
balanced-separator union bound gives `tw >= n/100-1`.  The same conclusion
after tree substitution additionally *assumes* that `n-o(n)` independent
uniform terminal supports survive; the endpoint-collision estimate alone
proves neither survival nor independence.  In that model, standard
treewidth-based symbolic LU has exponents `61/72` and `113/128`, already worse
than the classical controls.  Those figures are not lower bounds for every
exact solver, and no curve-generated relation distribution is proved to meet
the model.

The verifier reuses the explicit `F_17` genus-three and genus-four tangent
witnesses from the one-large-prime candidate.  The possible proof-status
contribution is only the explicit-family decomposition-density specialization,
which remains pending external review. The integrated varying-field Groebner inversion,
an infinite hard-prime family, novelty, and goal-completion gates remain
false.  See
[subq-double-large-prime-candidate.md](subq-double-large-prime-candidate.md)
for the exact ledger and transcript boundary.

### 5. Candidate rigorous one-large-prime synthesis

There is a stronger proof-status lead for quadratic extension fields.  Let
`K=F_(p^2)`, `Q=p^2`, `d=2g`, and

```text
C/K: y^2=f(x),
```

with `f` monic squarefree of degree `2g+1` and `f^sigma!=f`.  The normalization
of the factor-base locus `x in F_p` is geometrically irreducible.  Its pullback
of the `d` invariant differentials on `Res_(K/F_p)(J_C)` is injective, so its
`d`-fold sum map is generically finite and separable.  Away from a
fixed-complexity bad locus, its fibers have bounded degree.  For every
`M`-point subset `B`, the tuple grid
`B^(d-1) x (X(F_p)-B)` has `M^(d-1)(p+O_g(sqrt(p))-M)` points, whereas the bad
locus contributes only `O_g(p^(d-1))`.  At the optimized `M`, this proves
`Omega(p M^(d-1))` distinct good one-large-prime tuples without a smoothness
or random-thinning heuristic.

Accepted large endpoints may follow an arbitrary distribution on `O(p)`
points.  With `Theta(sqrt(Mp))` accepted records, a concavity bound and
McDiarmid concentration give `M+O_g(1)` root-subtracted collisions; no graph
mixing assumption is needed.  Including a constant number of random full-group
generators as matrix columns makes sampled targets uniform without a cofactor
assumption, and `M+O_g(1)+1` rows guarantee a nonzero left kernel without a
matrix-rank assumption.  The total balance is

```text
Q^((2d-1)/(2d+1)+o(1)),
```

namely `Q^(11/13+o(1))` in genus three and `Q^(15/17+o(1))` in genus four.
The in-memory collision collector stores
`p^(2d/(2d+1)+o(1))` accepted roots/records.

The exponent and one-large-prime method are already Nagao's Claim 1(2), while
Diem supplies closely related bad-locus, full-group-sampling, and rank-free
templates. The only candidate contribution is an explicit hyperelliptic
specialization that removes the remaining decomposition, endpoint, and rank
heuristics on this input class. The varying-field Groebner inversion is not
implemented, the existence of infinitely many
`r=Q^(g-o(1))` subgroup members is unproved, and external novelty review is
pending.  The full theorem and proof boundary are in
[subq-one-large-prime-candidate.md](subq-one-large-prime-candidate.md).

## Hard-prime-family audit

The active goal is stronger than merely making Pollard rho exceed `Q`: it
requires `r=Q^(3-o(1))` in genus three or `r=Q^(4-o(1))` in genus four.
The best unconditional genus-three bridge reaches a prime-order abelian
threefold but stops at the curve-realization boundary. Short-interval primes
plus the prescribed-order theorem give an ordinary simple prime-order
principally polarized threefold over `F_(p^2)`. Off-center order does not by
itself make it absolutely simple: a concrete ordinary `zeta_7` twist exposes
a missing case in a printed classification. The corrected 2026 `d=3,7`
classification leaves at most four split exceptional orders per field, while
Baker--Harman--Pintz supplies `Omega(q^0.925)` primes in the prescribed-order
interval. Avoiding those orders gives an absolutely simple prime-order PPAV,
subject to external verification of the recent classification.

Even then, arithmetic Torelli may put the genus-three Jacobian on its
quadratic twist, whose order is `P(-1)` rather than the prescribed prime
`P(1)`. A bounded two-candidate repair of Construction 8.4 preserves the
prescribed order, keeps the middle coefficient nonzero modulo `p`, and forces
the reciprocal coefficient `t` odd. This removes the proved Costa
coefficient obstruction, but it is a candidate synthesis pending external
review; odd `t` is not a theorem that the class contains a hyperelliptic
Jacobian. Base extension kills the sign obstruction but reduces the subgroup
exponent to `3/2` in the new field size.

Requiring both `P(1)` and `P(-1)` to be prime would repair the order loss, but
their sum is constrained modulo `2(q+1)` and their difference lies in a thin
Weil-coefficient band.  Existing one-prime short-interval theorems do not
prove this coupled prime pair.  Conversely, explicit simple hyperelliptic CM
families are known in genera three and four, but a near-full largest prime
factor of their reduction orders is a refined-Koblitz-type conjecture.  Thus
one side supplies prime order without an explicit same-field curve, and the
other supplies explicit curves without a proved hard prime factor.  The full
proof and citations are in
[subq-hard-family-obstruction.md](subq-hard-family-obstruction.md).

Two more structural bridges were audited.  In the mixed-`Z[i]` genus-three
route an internal conditional synthesis combines maximal-order polarization,
integral `i`, strong Torelli, and hyperelliptic descent to propose a same-field
hyperelliptic Jacobian for every ordinary irreducible admissible output.  The
theorem hypotheses and descent chain still require external review, and no
equation-reconstruction algorithm or cost is supplied.  Conditional on that
synthesis, the order problem reduces to finding a Gaussian prime (or a
prime times `p^o(1)`) in a moving short annular sector intersected with a
translated non-ideal rank-two lattice of index `p-1`.  Existing short-sector
and Bombieri--Vinogradov theorems do not handle that simultaneous moving
coordinate congruence.  The explicit `F_229` curve recorded in the successor
audit is

```text
y^2=x(x^2-1)(x^2-2)(x^2-5).
```

The bounded Rust verifier obtains complete point counts over the first three
extensions by exhaustive square tables and one representative of each
verified `{x,-x}` orbit: `218`, `52768`, and `12007442`.  It reconstructs
`T^6-12T^5+235T^4-2760T^3+53815T^2-629292T+12008989`; and obtains
`#J(F_229)=64*178609`, with `178609` prime.  Irreducibility modulo 11 plus a
complete check of all 72 possible root-of-unity ratio orders
`phi(n)<=36`—each transformed polynomial is squarefree modulo 1009—proves
absolute simplicity without the ordinary-threefold shape shortcut.
Cofactor multiplication by 64 projects onto the unique order-`178609`
subgroup.  No DLP is executed.  This is one finite control, not the missing
prime-distribution theorem, an infinite hard family, an exponent improvement,
or a novelty result.  A genus-four
hyperelliptic `(2,2)` gluing gives an explicit degree-16 isogeny from a
quadratic Weil restriction and preserves the full odd-prime DLP group, but
prescribed order does not force the required codimension-two branch overlap;
even if it did, the transported classical attack costs `Q^(3/2+o(1))` over
the gluing base field.

## Novel exponent frontier

One conditional exponent-moving synthesis survives the structural search.
For `Q=p^2`, the non-split `V_4` cover in
[subq-v4-segre-candidate.md](subq-v4-segre-candidate.md) transports odd-order
source DLPs injectively to a genus-`3g` target through a 2-primary-kernel
isogeny.  Its special bidegree-`(4,g+1)` model projects birationally to a
degree-`g+4` reflexive plane model, so Diem's published full-DLP theorem gives
the conditional one-shot bounds `Q^(4/5+o(1))` for `g=3` and
`Q^(5/6+o(1))` for `g=4`.  The cover, quotient geometry, and isogeny are
prior art in substance; only the low-degree projection and exponent synthesis
remain a novelty candidate pending external review.  No infinite subfamily is
proved to contain the required prime `r=Q^(g-o(1))`, and the quotient
transport, staged target solve, and independent DLP have not been executed.

The other structural routes remain rejected. A same-field homomorphism from a `g`-dimensional source cannot carry the accepted
prime subgroup into dimension `h<g`, because the target has only
`Q^(h+o(1))` rational points. This rules out the hard subgroup on elliptic
quotients, lower-dimensional Pryms, and split factors.

Two conditional escape routes remain useful research targets. Scalar-orbit
column folding would give exponent

```text
E=2g(1-delta)/(g+1)
```

if the projected scalar images had the required density and all
`Q^(g delta)` scalar tuples could be inverted simultaneously at polylogarithmic
cost. Inspecting them cancels the entire gain; even a scalar-only
meet-in-the-middle oracle optimizes to `Q^(6/5)` in genus three and `Q^(4/3)`
in genus four. Endomorphism-orbit column folding is itself Tsakou--Ionica
prior art; the missing novelty would be a bounded-degree nongeneric batch
inverse. The proposed high-point auxiliary curve is also rejected: a
`g`-fold sum from `Q^u` rational images has average fiber
`Q^(g(u-1)+o(1))` when `u>1`, its ordinary column solve costs `Q^(2u)`, and
Weil forces genus `Q^(u-1/2+o(1))`. The correct subfield normalization is the
prior-art `E=2u(1-u/g)` for `u=1/n`, not the earlier high-point formula. A
proposed graph-linear collision solve also fails in the generic model: under
roughly uniform prefixes its collision cost is `Q^(g/2)`, while concentrated
prefixes have no known spanning/rank guarantee. More generally, replacing an
`n^2` sparse solve cannot push ordinary index calculus below `Q`, even
formally for `lambda<1`, because the factor base is capped at `Q`. In the
quadratic-factor model a genuine linear structured solve would conditionally
retune the two-large-prime ledger to `Q^(1/2)`, but peeling leaves a linear
core, graph rows are too rare, and band structure loses its gain to relation
density. More sharply, under the exactly-uniform-target model, restricting
supports to any proper uniformly bounded-degree algebraic locus costs at
least `Omega(Q)` just to collect `p` rows; faithful order-`p` algebraic row
orbits are also excluded by the rank-`4g` Tate-module bound. The exact
conditional ledgers and missing lemmas are in
[subq-novel-exponent-frontier.md](subq-novel-exponent-frontier.md).

## Why these controls do not complete the novelty goal

| route | below `Q`? | large source subgroup? | proof status | novelty verdict |
| --- | --- | --- | --- | --- |
| non-split `V_4` Segre cover | candidate `Q^(4/5)` / `Q^(5/6)` | conditional input subgroup; no proved infinite hard-prime subfamily | target geometry, transport theorem, and Diem one-shot ledger audited; fixed source DLP and point-level pullback support replayed, but no target-Jacobian/staged execution | cover/isogeny are prior art; low-degree projection plus exponent is a candidate synthesis pending external review |
| double-LP quadratic-extension candidate | `Q^(5/6)` / `Q^(7/8)` | conditional input subgroup | exact ledger, fixed `F_169` tree, and fixed RR-quadrics/shape-solver execution; integrated varying-field inversion pending | exponent, algorithm, and interpolation method are Gaudry--Nagao--Diem prior art |
| one-LP quadratic-extension candidate | `Q^(11/13)` / `Q^(15/17)` | conditional input subgroup | proof synthesis pending external review | exponent and algorithm are Nagao prior art |
| linear structured solve in the quadratic model | conditionally `Q^(1/2)` | conditional input subgroup | no curve-generated support, rank, or inverse theorem; bounded-degree structured supports hit an `Omega(Q)` collection barrier | open lever, not an algorithm |
| genus-3 supersingular pairing | `Q^o(1)` | exact prime seed and fixed E2E | NFS heuristic asymptotically | classical Frey--Rueck; Rubin--Silverberg family |
| genus-4 characteristic-2 pairing | `Q^o(1)` | infinite cyclic full groups; exact prime seeds only finitely | expected theorem for target | classical pairing synthesis |
| fixed automorphisms / CM / RM | constants only | may retain a large subgroup | rigorous obstruction | no exponent move |
| split Jacobian / low-dimensional Prym | often below `Q` | cannot carry `Q^(g-o(1))` to the small target | rigorous | small-factor artifact |
| hyperelliptic linear-series relations | at least `Q^(2-2/g)` | yes | within stated model | not below `Q` |
| genus-3 nonhyperelliptic transfer | soft `O(Q)` | yes | known | reaches, but does not cross, `Q` |

For a prime-order subgroup `r>=Q^(2+delta)` in dimension three or four,
`r^2>#J(F_Q)` asymptotically.  The rational `r`-torsion therefore has rank
one, so every rational fixed-degree endomorphism acts as a scalar on it.
CM/RM gives GLV-style constant-factor acceleration, not an exponent change.
A nonzero homomorphism from a simple abelian variety has full-dimensional
image, so a lower-dimensional target contradicts simplicity.  A proper
abelian variety also has no nonconstant algebraic-group map to an affine
torus; Tate pairings evade this only at the torsion/bilinear level.

The direct relation barrier is sharper than "sparse linear algebra is
quadratic."  In the standard genus-`g` two-large-prime model, replacing the
quadratic sparse solver by an `N^(omega_s+o(1))` solver gives the optimized
total exponent

```text
E = omega_s (g-1)/(g-2+omega_s).
```

Even the information-theoretic endpoint `omega_s=1` gives `E=1` for every
`g`: linear-time matrix solution can reach `Q`, but cannot cross it.  Thus a
strictly sub-`Q` prime-field attack needs new relation entropy or a genuine
transfer; faster generic sparse algebra alone is insufficient.  The fuller
derivation is in [direct-index-calculus-barrier.md](direct-index-calculus-barrier.md).

## Exact remaining breakthrough target

A candidate does not survive merely by displaying a runtime below `Q` on one
seed.  It must provide all of the following:

1. an explicit infinite family and a prime subgroup `r=Q^(g-o(1))` (the
   weaker `r>=Q^(2+delta)` is only the minimum nontriviality check);
2. a mechanism or synthesis not already implied by the published
   pairing/GHS/Weil-restriction and plane-index-calculus analyses above;
3. relation generation or transport with all setup costs included;
4. subgroup injection/coverage and individual logarithms, not only
   precomputation;
5. total expected exponent `<1`, with every heuristic named;
6. an answer-independent Rust execution of the actual transport and target
   DLP; and
7. an external prior-art review before the word "novel" is used without a
   qualifier.

No current candidate passes these gates.  The defensible result is therefore
twofold: sub-`Q` HECDLP is real and reproducible in classical structured
regimes, while the requested new prime-field/simple-factor exponent move
remains open.
