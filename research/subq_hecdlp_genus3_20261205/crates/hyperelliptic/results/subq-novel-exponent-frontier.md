# Novel exponent frontier after the sub-`Q` audit

Status: one explicit exponent-moving candidate synthesis pending external
review, 2026-12-04; no accepted novel algorithm or hard-prime family. This
note records the strongest leads found after separating the classical
Gaudry--Nagao--Diem quadratic-extension attack from the requested novelty
claim. No goal-completion flag follows from a conditional ledger.

Throughout, `Q` is the source-field cardinality, `g` is fixed in `{3,4}`, and
the input subgroup has prime order

```text
r=Q^(g-o(1)).
```

## Lead 0: non-split V4 cover with a low-degree Segre model

Put `Q=p^2`, choose a nonsquare `nu in F_p`, and write
`K=F_p(theta)`, `theta^2=nu`.  For `b=g+1` and generic coprime degree-`b`
polynomials `A,B in F_p[x]`, take

```text
C/K: y^2=B(A+2 theta B),
X/F_p: B(x)(t^4+nu)-A(x)t^2=0.
```

The smooth compactification of `X` has bidegree `(4,b)` and genus `3g`.
Its geometric `V_4` quotients are `C`, `C^sigma`, and
`D:y^2=A^2-4nu B^2`, giving a 2-primary-kernel isogeny

```text
Res_(K/F_p) J(C) x J(D) -> J(X).
```

The isogeny has degree `2^(3g)`.  Explicit pullback gives
`T(P)=pi_+^*P+pi_-^*(P^sigma)` and `Nm_(pi_+)(T(P))=2P`, so transport is
injective on every odd-prime subgroup and preserves its DLP.  Moreover,
`#J(X)(F_p)=#J(C)(K)#J(D)(F_p)`, which supplies the target group order needed
by the full class-group algorithm once the source and auxiliary orders have
been counted.

The series `O_X(1,1)` embeds `X` with degree `g+5` in the Segre quadric.
Projection from a rational smooth point gives a birational reflexive plane
model of degree `g+4`.  Applying Diem's published plane-model algorithm gives

```text
p^(2-2/(g+2)+o(1)) = Q^((g+1)/(g+2)+o(1)),
```

namely `Q^(4/5)` in genus three and `Q^(5/6)` in genus four.  These improve
the classical quadratic-restriction controls `Q^(5/6)` and `Q^(7/8)`.

The cover/isogeny geometry is prior art in substance: Iijima--Momose--Chao
already contain the genus-three quadratic-source/genus-nine row, and the
genus-four extension follows the standard generalized-Howe construction.
Diem's algorithm is prior art.  The possible new contribution is only the special
coefficient constraint, low-degree Segre/plane model, and exponent synthesis;
the audit found no exact prior statement of that combination, but it remains
pending external novelty and theorem review.  The fatal
acceptance blocker remains number theoretic: no infinite subfamily is proved
to have an odd prime subgroup `r=Q^(g-o(1))`.  Rust now recovers one
independently committed fixed source DLP and enumerates its point-level
quotient fibres, but arbitrary degree-zero transport, target-Jacobian
arithmetic, and the staged target collector/solve are not implemented.  See
`subq-v4-segre-candidate.md` for the full scoped statement.

## A transport obstruction for structural splittings

Let `A/F_Q` have dimension `g`, let `B/F_Q` have dimension `h<g`, and let
`phi:A->B` be a homomorphism. The restriction of `phi` to a prime-order
subgroup of order `r` is either zero or injective. But the Weil bound gives

```text
#B(F_Q)=Q^(h+o(1))<r.
```

It therefore cannot be injective for sufficiently large `Q`. Covers, Prym
maps, split Jacobians, elliptic quotients, and lower-dimensional isogeny
factors cannot carry the accepted hard subgroup nontrivially over the same
field. A map with `r` in its kernel degree merely kills that subgroup. This
does not rule out same-dimensional transports or extension-field attacks,
but it closes the most tempting dimension-reduction shortcuts.

## Lead A: scalar-orbit column folding

Choose `B subset C(F_Q)` with `#B=Q^a` and a scalar set `S subset F_r` with
`#S=Q^delta`. Treat every `[s]R`, for `R in B` and `s in S`, as a possible
factor element. With `N=#J(F_Q)`, assume `r || N` and put `h=N/r`; retain
only one projected unknown column per `R` because

```text
log_(hP)(h[s]R)=s log_(hP)(hR).
```

If one could detect, in polylogarithmic time per target, every decomposition

```text
T=sum_(j=1)^g [s_j]R_j,      s_j in S, R_j in B,
```

and if sufficiently many projected columns `hR` are nonzero and distinct,
the scalar images have the required relation-image density, and the resulting
rows have full subgroup coverage and rank, then the apparent success
probability is

```text
Q^(-g(1-a-delta)).
```

Collecting `Q^a` rows costs exponent

```text
a+g(1-a-delta),
```

while sparse linear algebra costs exponent `2a`. Balancing gives

```text
a = g(1-delta)/(g+1),
E = 2g(1-delta)/(g+1).
```

Thus the conditional ledger crosses below one at

```text
delta>1/3     for g=3,
delta>3/8     for g=4.
```

The missing lemma is exactly as expensive as the apparent gain. Fixed
scalars give an ordinary Abel inversion, but checking all scalar tuples costs
`Q^(g delta)` per target. Rebalancing then cancels `delta` completely and
gives

```text
E = 2g/(g+1),
```

namely `3/2` in genus three and `8/5` in genus four. Even granting an
unrealistically favorable scalar-only meet-in-the-middle cost
`Q^(g delta/2)` per target does not cross `Q`. Optimizing on both sides of the
saturation boundary `a+delta=1` gives

```text
a = g/(g+2),    delta = 2/(g+2),    E = 2g/(g+2),
```

or `6/5` and `4/3`. Treating all projected atoms as an ordinary generic
`g`-sum dictionary is worse; Nechaev--Shoup's generic-group bound alone is
`Q^(g/2-o(1))` for the accepted subgroup. Any survivor must therefore use
nongeneric curve-coordinate algebra.

That algebra is exactly what is missing. The multiplication map `[s]` has
degree `s^(2g)`; a double-and-add circuit trades this degree for `O(log Q)`
new variables, so the fixed-variable geometric-resolution argument no longer
applies. Fixed automorphisms have only constant-size orbits, Frobenius is the
identity on `J(F_Q)`, and GLV/CM maps accelerate evaluation without giving a
`Q^delta` family of bounded-degree maps. No fixed-degree batch inversion is
known.

The column-folding mechanism itself is also prior art. Tsakou--Ionica fold
effective-endomorphism orbits into one factor-base column with eigenvalue
powers as coefficients; they explicitly leave large eigenvalue-order classes
unhandled, and their summation-polynomial degrees grow with orbit length and
endomorphism degree. Nagao's Riemann--Roch coefficient folding is another
distinct established technique. The speculative novelty would have to be the
simultaneous scalar-orbit inverse, not the folded columns.

## Rejected lead: a high-point auxiliary relation curve

Suppose a smooth projective geometrically integral curve `X_Q -> J` had
`M=Q^u` distinct rational images. The earlier candidate ledger incorrectly
treated `u>1` as if it reduced the decomposition arity while retaining bounded
fibers. A geometrically dominant sum map from powers of a curve to the
`g`-dimensional Jacobian needs at least `g` factors, so the fixed-degree
classical inversion cannot lower its arity. A `Q`-varying high-degree curve
can nevertheless cover many rational targets without being geometrically
dominant, as the Lang example below shows; such rational coverage does not
supply a bounded-degree algebraic inverse. For the minimal `g`-fold map, the
rational source has `M^g=Q^(ug)` tuples while
`#J(F_Q)=Q^(g+o(1))`. If its image has positive density, the average rational
fiber therefore has size

```text
Q^(g(u-1)+o(1)).
```

Thus `u>1`, positive relation-image density, and uniformly bounded rational
fibers cannot hold simultaneously. Treating the `M` images as ordinary
factor-base columns is worse: generic sparse linear algebra alone costs
`Q^(2u+o(1))`. The Weil bound also forces

```text
genus(X_Q) >= Q^(u-1/2+o(1))
```

when `u>1`, invalidating the fixed-degree inversion premise. A reducible
one-dimensional scheme with a growing number of components only moves this
cost into construction, component naming, and independent columns.

There is a universal construction showing why point count alone is
algorithmically empty. Choose `P_0 in C(F_Q)`, embed `i:C->J` with
`i(P_0)=0`, put `N=#J(F_Q)`, and let `L=Frob_Q-1` be the Lang isogeny. The
pullback

```text
X = L^(-1)(i(C)) subset J
```

is a finite etale degree-`N` cover of `C`. The Abel--Jacobi map surjects on
the relevant geometric abelianized fundamental group, so the pullback is
geometrically connected, and Riemann--Hurwitz gives

```text
genus(X)=1+N(g-1).
```

Every rational point of `J` lies on `X`, and conversely, because `L` vanishes
on `J(F_Q)` and `0 lies in i(C)`. Hence `X(F_Q)=J(F_Q)` and this succinctly
described curve has the maximal `Q^(g+o(1))` distinct images. It supplies no
compression: every rational target has exactly `N^(g-1)` ordered `g`-term
decompositions. Geometrically, from

```text
L o sum_X = sum_C o L^g
```

and `deg(sum_C)=g!`, one obtains

```text
deg(sum_X)=g! N^(g-1).
```

Even granting a free uniform fiber sampler, requiring `g-1` entries to lie in
a factor base of size `Q^a` succeeds with fraction
`Q^(-(u-a)(g-1))`. Collecting `Q^a` rows and balancing against `Q^(2a)`
linear algebra gives

```text
a=u(g-1)/g,       E=2u(1-1/g),
```

which is already above one for every `u>1`. The Lang preimage is therefore an
explicit counterexample to any ledger based only on many rational images and
easy membership.

The correct normalization is visible in the established subfield attack. If
`Q=p^n`, the prime-subfield factor curve has size `p=Q^u` with `u=1/n`, and
dimension requires `d=ng=g/u` summands. Diem's double-large-prime cost
`p^(2-2/d)` becomes

```text
E = (2-2/(ng))/n = 2u(1-u/g)
```

over `Q`. At `n=2`, this is `1-1/(2g)`, exactly `5/6` and `7/8`; higher fixed
extension degrees give further classical Nagao--Diem controls, not a novel
high-point mechanism.

A Hermitian curve reaches `u=3/2`, while Suzuki and Ree curves reach still
larger powers; their Jacobians are supersingular, so a nonconstant map to a
simple ordinary target would force a forbidden supersingular quotient.
High-genus towers and reducible models do not avoid the fiber or column
counts. They only move the cost into growing genus, components, or the missing
low-dimensional quotient.

A surviving high-point idea would need to compress `Q^u` distinct atoms into
far fewer independent columns, provide implicit sampling and membership,
control the necessarily large fibers, and invert output-sensitively within a
strict sub-`Q` budget. No known construction supplies those properties.

## Rejected lead: structured factor-base linear algebra

There is an exact reason that target-specific trees and recursive relation
descent do not by themselves remove the matrix problem. Write every collected
relation in the prime-order target group as

```text
a_i*P+b_i*Q = sum_j M_(i,j)*F_j,       Q=x*P.
```

Any elimination obtained by combining these relations must choose a nonzero
left-kernel vector `gamma` with `gamma^T M=0`, and then

```text
x = -(gamma^T a)/(gamma^T b)
```

when the denominator is nonzero. Graph cycles, tree reconciliation, and
special-`q` descent are therefore mechanisms for finding a sparse nullspace
vector, not algebraic substitutes for one. At rank density a generic
constant-weight hypergraph leaves a linear two-core.

Let `n=Q^a` be the number of factor-base columns and suppose the final solve
costs `n^(lambda+o(1))`. For ordinary genus-`g` smooth relations, collection
costs `Q^(g-(g-1)a+o(1))`. For `lambda>=1`, balancing gives

```text
a = g/(g-1+lambda),       E = lambda*g/(g-1+lambda).
```

At `lambda=1` this reaches `a=E=1`. For `lambda<1`, the formal balance would
require the impossible `a>1`; the constrained optimum remains `a=1,E=1`.
Thus even an output-sublinear black-box solve cannot make ordinary index
calculus strict sub-`Q` by itself. The quadratic factor-curve model is
different. Write the factor-base size as `p^alpha` over `Q=p^2`; the retuned
staged two-large-prime collection floor is

```text
p^(d-1-(d-2)alpha),       d=2g.
```

For `lambda>=1` (the output-size range for an all-logs solve), balancing it
against a `B^lambda` solve gives

```text
alpha=(d-1)/(d-2+lambda),
E_Q=lambda*(2g-1)/(2*(2g-2+lambda)).
```

This recovers `1-1/(2g)` at `lambda=2`, while a genuine linear-time
`lambda=1` solve would give `E_Q=1/2`. Faster linear algebra is therefore a
real conditional exponent lever in this model; the missing theorem is a
curve-generated relation structure that actually permits such a solve.
For the purely formal range `lambda<1`, `alpha` is capped at one and the
collection floor remains `p^(1+o(1))=Q^(1/2+o(1))`.

Restricting the row supports to manufacture that structure has a rigorous
entropy barrier. View the quadratic target over `F_p`: its restriction of
scalars has dimension `d=2g`, so its group has `p^(d+o(1))` elements, while
the factor curve `X` has `p^(1+o(1))` points. For any allowed support set

```text
S_p subset X(F_p)^d
```

and an exactly uniform known target `T`, the union bound gives

```text
Pr[mu^(-1)(T) meets S_p] <= |S_p| / #A(F_p).
```

Collecting `p` rows therefore costs at least
`p^(d+1+o(1))/|S_p|` trials. Every proper bounded-degree algebraic support
locus has `|S_p|=O(p^(d-1))`, hence already costs `Omega(p^2)=Omega(Q)`.
Consequently a strict-sub-`Q` structured solve cannot come from a proper
fixed-degree support condition: it must retain full-dimensional support
entropy, or use a genuinely nonalgebraic fractional-entropy family, while
still exposing a fast inverse. Exact circulant or Toeplitz orbit families
with only `p^(1+o(1))` supports fail this test by a wide margin. Prescribing a
support first and then asking for its scalar right-hand side is the original
DLP, not relation generation.

The natural algebraic orbit escape is also bounded. If a column shift `tau`
and a target endomorphism `u` satisfy

```text
phi(tau(P))=u(phi(P))+c
```

and `phi(X)` generates the restriction of scalars, then `tau^m=1` forces
`u^m=1`. A faithful order-`p` shift would make the degree-`p-1` cyclotomic
polynomial act on a Tate module of rank `4g`, forcing `p-1<=4g`; this is
impossible asymptotically. For sufficiently large characteristic the
fixed-genus source curve also has only `O_g(1)` algebraic automorphisms. These
observations leave constant-factor endomorphism folding, not a polynomial
orbit. Finally, an exact constant-block-size `2`-design on `p` columns needs

```text
lambda_design*p*(p-1)/(d*(d-1)) = Omega(p^2)
```

rows, again reaching the `Q` boundary before elimination begins.

Adaptive inactivation and fountain-style decoding do not evade this count.
Let `N=p`, `d=2g`, and suppose `K=N^beta` factor-base logarithms are already
known. Under uniform `d`-atom sampling, accepting rows with exactly one
unknown and growing the known set to all `N` columns takes

```text
Theta(N^(d-1)/K^(d-2) + N*log(N))
```

trials. Accepting exactly two unknowns and solving the resulting graph has
the same leading cost. Balancing either route against the `K^2` seed solve
gives

```text
beta=(d-1)/d,
T=N^(2-2/d)=Q^(1-1/d)=Q^(1-1/(2g)).
```

This is exactly `Q^(5/6)` in genus three and `Q^(7/8)` in genus four. A
linear supply of rows one atom shorter has density `N^-1`, so it already
costs `Omega(N^2)=Omega(Q)`. Adaptive pivoting, inactivation, and low-weight
fountain rows therefore rederive the existing double-large-prime envelope.

Peeling does not remove this barrier.  There is first a deterministic
left-kernel obstruction.  If a column of the relation matrix `M` occurs in
exactly one row `i`, then its coordinate in `gamma^T M=0` forces
`gamma_i=0`.  Iterating this deletion proves

```text
support(gamma) subseteq the rows of the incidence two-core.
```

Thus an empty peel core supplies no extraction vector at all.  A sublinear
core could still help, but it does not occur at dependency density in the
independent uniform `k`-support model.  For `m=c n` rows, put

```text
x=1-exp(-lambda),             lambda=k c x^(k-1).
```

The limiting two-core vertex and row densities are

```text
v(lambda)=1-exp(-lambda)(1+lambda),
e(lambda)=c x^k=lambda(1-exp(-lambda))/k.
```

For generic nonzero coefficients, the random matrix has no left-kernel
dependency with high probability before the core has row excess.  The
boundary `e(lambda)=v(lambda)` is already linear:

| support arity `k` | row-excess threshold `c_s` | core fraction at `c_s` |
| ---: | ---: | ---: |
| 4 | `0.976770164878` | `0.873671181792` |
| 6 | `0.997379552779` | `0.981146259517` |
| 8 | `0.999660398743` | `0.996921517803` |

At the reference `m=n+O(1)` density, the `(core vertices, core rows)`
fractions are approximately `(0.885138,0.906054)`, `(0.981416,0.983994)`,
and `(0.996929,0.997268)` for the uniform arity-`4`, arity-`6`, and
arity-`8` control models, respectively.  Under the separately declared
uniform terminal-support hypothesis, the substituted genus-three and
genus-four controls therefore retain about `88.5%` and `98.1%` of their
columns.  The arity-`6`/`8` numbers are only homogeneous controls for the raw
stage: the actual staged raw matrix has heterogeneous factor-base and
large-prime columns and is not described by this random-hypergraph formula.
These are random-support calculations, not lower bounds for every
curve-correlated collector; accidental coefficient dependencies below row
excess are also excluded only by the generic-coefficient hypothesis.

Bounded-degree fountain distributions do not change that conclusion.  With
`m=Theta(n)` they leave a positive fraction of columns isolated; collecting
`Theta(n log n)` rows covers the columns but drives essentially all of them
into the core.  Robust-soliton behavior uses growing row weights, whereas the
divisor relations here have fixed weight.  Overcollecting and harvesting
therefore changes constants in the uniform model, not the exponent.

If triangular rows were free, collecting `n=Q^a` smooth rows and emitting
their logs would balance at

```text
a=E=g/d,
```

which is the `Q` boundary for ordinary `d=g` and `Q^(1/2)` for quadratic
`d=2g`. They are not free. If a seed/core has `Q^b` columns, manufacturing
one-new-column rows from uniform `d`-term supports costs
`Q^(g-(d-1)b)`, while solving the seed costs `Q^(lambda*b)`. Balancing gives
`b=g/(d-1+lambda)` and exactly the original unstructured smooth-relation
exponent. A new support mechanism, not triangular back-substitution itself,
would be required.

The surviving peeling opening is consequently narrow: a curve family would
have to generate triangular supports at full relation entropy, supply
`Theta(n)` genuine weight-two relations without the collision cost below, or
expose a near-linear exact solver for the still-linear core.  No audited
family supplies any of these properties.

Genuine weight-two rows would be graph-solvable, but producing them is the
blocker. Under the uniform-support model, obtaining `n` pairs of raw `d`-term
relations that share `d-1` columns needs `n^(d/2)` raw relations. Including
relation density gives

```text
Q^g n^(-d/2) = Q^(g-ad/2).
```

At the largest possible factor bases this is `Q^(g/2)` in both the ordinary
and quadratic-factor models: `Q^(3/2)` in genus three and `Q^2` in genus four.
This is a uniform-model estimate, not an unconditional lower bound;
concentrated supports still lack a spanning and rank argument.

Forcing banded support also moves the cost back into relation collection. If
the support window has width `w=n^beta`, collecting `n` rows costs

```text
Q^(g-a*beta*(d-1)),
```

while band elimination costs `n*w^(omega-1)` and Wiedemann costs `n^2`. In
the quadratic model, band elimination beats Wiedemann only for
`beta<1/(omega-1)`, about `0.729`, but sub-`Q` collection needs `beta>4/5`
in genus three and `beta>6/7` in genus four. The ranges do not overlap.
Circulant row orbits would evade this count only if one relation generated
`Q^a` bounded-degree translates; fixed-genus automorphisms have constant-size
orbits, and large endomorphism folding returns to the rejected scalar-orbit
inverse.

There is an exact coding-theory near-miss. For the full section/point
incidence matrix `B` of a base-point-free complete projective linear system of
dimension `m`, assuming the rational points have distinct evaluation images,
projective-design counting gives

```text
B^T*B = p^(m-1)*I + ((p^(m-1)-1)/(p-1))*J,
```

so the unfiltered system has an explicit diagonal-plus-rank-one solve (and an
inverse when both eigenvalues are nonzero modulo `r`). But a section is a
factor-base relation only when its complete zero divisor splits over
`F_p`. After that Frobenius filter, the off-diagonal entry at `P,Q` is the
number `N_(e-2)(D-P-Q)` of split residual divisors with the prescribed Abel
sum. Its exact Fourier diagonalization runs over all
`#A(F_p)=p^(d+o(1))` characters; evaluating a nontrivial character on the
near-total prime subgroup is the original DLP unless a small-embedding-degree
pairing is already available. AG-code encoders operate on evaluation vectors
over `F_p`, while the valuation-incidence relations here are solved over the
different characteristic field `F_r`; the nonlinear zero-support map does
not transfer their fast decoder.

Nor can `O(p)` valid constant-weight rows retain an exact projective
`2`-design. With `v asymp p` columns, row weight `e`, and `b` blocks,

```text
b*e*(e-1)=lambda*v*(v-1).
```

If `lambda>=1`, then `b=Omega(p^2)=Omega(Q)`; if `lambda=0` and `e>=2`, then
`b=0`, so the design is trivial and under-ranked. Thus complete-splitting
destroys precisely the design/FFT structure that looked capable of a linear
solve.

## Rejected lead: AG, quasi-cyclic, and post-LP relation codes

There is a sharper circularity obstruction to treating the scalar HECDLP
relation space as a known algebraic-geometric code.  Fix a generator `G` of
the accepted order-`r` subgroup and write the projected factor-base classes as

```text
D_j = ell_j G,              ell=(ell_1,...,ell_n) in F_r^n.
```

The complete scalar relation code is then

```text
K={x in F_r^n : sum_j x_j D_j=0}=ker(ell^T).
```

For every proposed scalar syndrome matrix `H` over `F_r`, elementary linear
algebra gives the exact equivalence

```text
ker(H) subseteq K    if and only if    ell in rowspan(H).
```

Thus any parity check that certifies only genuine divisor relations must
already contain the unknown factor-base logarithm functional.  A one-row
check reveals it up to scale; with more rows, finding its required linear
combination is still the DLP.  The public map `x |-> sum_j x_j D_j` is
group-valued, not an explicit scalar syndrome over `F_r`.

Standard AG evaluation encoders do not remove this circularity.  They operate
over the curve's characteristic-`p` field, whereas the relation matrix is
solved over the prime subgroup field `F_r`, with `r=Q^(g-o(1))` and `r != p`.
There is no nonzero additive transfer between these coefficient fields that
preserves the required syndrome.  Fast evaluation/interpolation can process
an already specified AG codeword, and syndrome decoding can recover sparse
support for a known parity check; neither constructs the unknown logarithm
functional.  Moreover, a positive-rate AG code uses a divisor of degree
linear in the block length, while the fixed-degree Riemann--Roch relation
spaces used here have constant dimension and constant relation weight.

The quasi-cyclic escape is also too small at fixed genus.  In the explicit
hyperelliptic QC construction of Bonini--Dionigi--Ghiandoni, the co-index is
the order of a curve automorphism.  Their maximal displayed family has
co-index `4g+2`, only `14` in genus three and `18` in genus four; Frobenius
orbits over a proper subfield have only extension-degree length.  These are
`Q^o(1)` savings and leave the classical exponents `5/6` and `7/8`
unchanged.  The genus-four order-`18` example also fails the hard-subgroup
gate for a more structural reason.  For

```text
C: x^2=y^9+a,
```

the order-three subgroup gives the degree-three quotient

```text
C -> E: x^2=z^3+a,          z=y^3.
```

Away from `2` and `3`, the induced norm and pullback split `J(C)` up to
isogeny as an elliptic factor and a three-dimensional Prym.  Weil bounds make
both factor orders `Q^(1+o(1))` and `Q^(3+o(1))`, respectively, so a prime
`r=Q^(4-o(1))` cannot occur in either factor.  This rejects that explicit
high-symmetry family; it is not a claim that every genus-four QC curve splits
in the same way.

Large-prime recombination supplies no missing code theorem.  Forest/cycle
elimination already performs the graph-linear part and leaves a sparse Schur
complement on the factor-base columns.  An equivariant forest can preserve
only the same fixed automorphism orbits; a generic forest breaks them.  No
cited result proves that the recombined genus-three or genus-four matrices are
circulant, tensor, low-displacement, or expander-decodable.  This is a
fail-closed audit of the known constructions, not an unconditional lower
bound on all curve-correlated collectors.  The narrow remaining opening is
an answer-blind, characteristic-independent structure that appears after
recombination with `Q^Omega(1)` symmetry while retaining full relation
entropy and hard-subgroup coverage; no explicit family supplying it is
known.

## What can still move the exponent

For fixed genus, the direct Riemann--Roch inversion already has theoretical
cost `log(Q)^O_g(1)`. Making it explicit in Rust can close a theorem and
implementation gate, but cannot improve the `Q` exponent. An exponent move
must instead change at least one of:

- the number of eligible relation images per target;
- the number of independent columns that survive elimination;
- the exponent of factor-base linear algebra; or
- a same-dimensional target transport with genuinely cheaper DLP.

The implemented benchmarks are the classical quadratic-extension
`Q^(5/6+o(1))` and `Q^(7/8+o(1))` controls. More generally, every fixed
extension degree `n` has the Nagao--Diem two-large-prime control

```text
E_n = 2/n-2/(g n^2),
```

which is smaller for `n>2` but is also prior art and retains the disclosed
decomposition, solver, rank, and hard-family gates. The scalar orbit remains
a conditional research target. A genuinely linear structured solve is a
second conditional lever, but every examined peeling, collision, graph, and
band construction fails to supply it. The high-point route is rejected. None
is a new algorithm, and the novelty and goal-completion gates remain false.

## Prior-art boundary

- Gaudry, *Index calculus for abelian varieties of small dimension and the
  elliptic curve discrete logarithm problem*, JSC 44 (2009).
- Nagao, *Decomposition Attack for the Jacobian of a Hyperelliptic Curve over
  an Extension Field*, ePrint 2007/112.
- Gaudry--Thome--Theriault--Diem, *A double large prime variation for small
  genus hyperelliptic index calculus*, Mathematics of Computation 76 (2007).
- Diem, *On the discrete logarithm problem in class groups of curves*,
  Mathematics of Computation 80 (2011).
- Smith, *Isogenies and the discrete logarithm problem in Jacobians of genus
  3 hyperelliptic curves*, arXiv:0806.2995.
- Tian, *Transferring the discrete logarithm problem on Jacobians of genus 3
  hyperelliptic curves*, arXiv:2007.03172.
- Tsakou--Ionica, *Index calculus in Jacobian groups of hyperelliptic curves
  using endomorphisms*, ePrint 2021/721.
- Shoup, *Lower bounds for discrete logarithms and related problems*,
  EUROCRYPT 1997, refining Nechaev's generic-group lower bound.
- Lang's finite-field isogeny theorem and the standard degree-`g!` Jacobi
  inversion map, used for the universal high-point counterexample.
- Avanzi--Theriault, *A filtering method for the hyperelliptic curve index
  calculus and its analysis*, for harvesting as a constant-factor
  optimization.
- Wiedemann, *Solving sparse linear equations over finite fields*, IEEE
  Transactions on Information Theory 32 (1986).
- Beelen--Rosenkilde--Solomatov, *Fast Encoding of AG Codes*,
  arXiv:2003.13333, for fast evaluation and interpolation on `C_ab`
  semi-grids.
- Li--Liu--Ma--Wan--Xing, *Fast Encoding of Algebraic Geometry Codes*,
  arXiv:2407.04618, for quasi-linear encoding along towers of
  constant-degree Galois covers.  Neither encoding result supplies an
  `F_r` parity check for the split-divisor relation code above.
- Cheng--Wan, *On the List and Bounded Distance Decodability of the
  Reed--Solomon Codes*, arXiv:math/0405082, for a reduction from finite-field
  DLP to hard-radius decoding rather than a fast decoder.
- Cheng, *Hard Problems of Algebraic Geometry Codes*, arXiv:cs/0507026, for
  randomized NP-hardness of minimum distance and maximum-likelihood decoding
  even for elliptic AG-code families.
- Hess, *Computing Relations in Generalized Jacobian Groups*, SAC 2012, for
  reductions from generalized-Jacobian DLP to hard AG decoding problems.
- Bonini--Dionigi--Ghiandoni, *Quasi-Cyclic Algebraic Geometry Codes*,
  arXiv:2602.05097, for the fixed-genus hyperelliptic QC constructions and
  automorphism-order co-indices audited above.
- Lu--Moura, *Linear Time Encoding of LDPC Codes*, arXiv:0810.2781, for the
  preprocessing boundary behind the rejected fountain/LDPC analogy.
