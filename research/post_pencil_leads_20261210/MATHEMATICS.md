# Mathematics for post-pencil relation inverses

All constructions are candidate mathematics, novelty-unverified and
`[pcc:unverified]`.  Let `E: y^2=x^3+ax+b` over `F_p`, with `p>3`, and let `G`
be a prime-order subgroup.  Points at infinity, vertical lines, two-torsion and
repeated coordinates require explicit charts or exclusions.

## 1. Intersection divisors supply the required sign convention

If a plane curve `C` of degree `d` does not contain `E`, its intersection with
the plane cubic `E` has degree `3d`.  With the standard chord-tangent group law,
the sum of the intersection points, with multiplicity, is `O`.  Thus certified
contact of order `k` at `P` contributes `kP` to an exact relation.  This identity
is a control, not a claimed advance.  The advance would be a cheaper
target-conditioned construction and inverse than the matched solver.

## 2. Contact discriminant of a pencil restricted to E

Fix declared base points `P_1,...,P_s` and a target `Q`.  Let `C_t` be a pencil
of plane curves through those points and `Q`.  Restrict each member to `E` and
divide out the known base intersection factors, including their multiplicities.
Write the residual intersection polynomial as

```text
F_Q(x,t) = 0.
```

Unlike the ambient plane-cubic discriminant in
`research/pencil_discriminant_20261210/THEORY.md`, form

```text
Delta_Q(t) = Disc_x F_Q(x,t).
```

A root `t*` supplies only a repeated-root **candidate**.  Compute

```text
G(x) = gcd(F_Q(x,t*), partial_x F_Q(x,t*)).
```

A nonconstant `G` need not be linear and need not represent contact.  Acceptance
requires all of the following:

1. factor `G` and recover every candidate x-coordinate without assuming
   linearity;
2. recover both possible y/sign branches and check exact membership on E;
3. exclude collisions between distinct points `P` and `-P`, base-locus roots,
   leading-coefficient drops and chart artifacts;
4. certify the local intersection multiplicity and the complete residual
   divisor in a valid chart.

Only after those checks does order-two contact at `P` give

```text
2P + P_1 + ... + P_s + Q = O.
```

Discriminant-root multiplicity is not equated with contact order.  Higher
contact is a separate certified case.  The proposed operation is the complete
residual contact-to-witness procedure, not the discriminant or gcd identity.

## 3. Dual tangent incidence with an exact point inverse

At `P=(u,v)` with `v != 0`, its tangent is

```text
lambda(P) = (3u^2+a)/(2v),
mu(P)     = v - lambda(P)u.
```

A target `Q=(x_Q,y_Q)` lies on that tangent exactly when

```text
y_Q = lambda(P)x_Q + mu(P).
```

Since the tangent intersection divisor is `2P+Q`, a hit gives `2P+Q=O` after
curve verification.  In dual coordinates, store `(lambda(P),mu(P))` for the
factor base and query their incidence with the line

```text
mu = -x_Q lambda + y_Q.
```

An arrangement, partition structure or other exact finite-field incidence index
may replace a linear tangent scan, but cold setup, memory, query and recovery
are all charged.  Direct tabulation of `-2P` is a mandatory matched reference,
not just a tangent scan.  The generic-group-model control in `KN-OPEN-005` is
also mandatory: if the augmented oracle is simulable with constant overhead, no
sub-birthday interpretation is allowed even if an engineering gain remains
possible.

## 4. Osculating-conic residual

A plane conic meets `E` in six points with multiplicity.  Generically, impose
second-order contact at a variable base point `P`, passage through the target
`Q`, and passage through two declared base points `R_1,R_2`.  These five
conditions on the five-dimensional projective conic space determine a conic,
subject to a checked rank/nondegeneracy gate.  Let `T` be its residual
intersection.  Then

```text
2P + Q + R_1 + R_2 + T = O.
```

If `T` lies in the factor base, the conic supplies an exact relation.  The
matched control computes the same residual directly as
`T=-2P-Q-R_1-R_2`; therefore a positive result requires the contact construction
to have lower fully charged cost than that group-sum path or the corresponding
Semaev solve.  Existing conic-based group-law formulas are prior art, not the
proposed target-conditioned inverse.

## 5. Third-order-contact cubic with off-E normalization

Plane cubics form the nine-dimensional projective space `P^9`.  Third-order
contact at `P`, passage through `Q`, and passage through four declared base
points `R_1,...,R_4` give only eight conditions and generally leave a pencil.
To select one cubic without using that pencil's ninth-base-point mechanism, add
a ninth independent public linear condition at an off-E point `Z`:

```text
C(Z) = 0,  Z not in E.
```

The full nine-condition matrix must have certified rank nine.  Since `Z` is off
E, this normalization does not change the intersection divisor.  A plane cubic
meets `E` in nine points with multiplicity; let `T` be the residual intersection
after `3P`, `Q` and the four `R_i`.  Then

```text
3P + Q + R_1 + R_2 + R_3 + R_4 + T = O.
```

Without the off-E condition, the construction leaves a pencil and reduces to
the excluded Cayley–Bacharach ninth-point mechanism; that ambiguous formulation
is not accepted.  The previous higher-order-jets lead supplies local
coefficients useful for the contact check, while this lead's object is the
normalized global cubic intersection and its residual witness.  The direct
control computes `T=-3P-Q-R_1-R_2-R_3-R_4`.  Contact order, rank, base-locus
degeneracy and exceptional charts must all be checked before a relation counts.

## 6. Withdrawn Semaev discriminant formulation

An initial proposal used `Disc_t S_3(x,t,x(Q))` as a generic repeated-relation
source.  Independent review pointed out that the accepted identity makes this
`16 f(x) f(x(Q))`; away from two-torsion it has no generic affine roots.  Semaev
symmetry also means that choosing `t` is not a new direction from the reviewed
identity.  That formulation is withdrawn, not retained as a lead.

## 7. Common obstruction

The conic and normalized-cubic leads may collapse to expensive restatements of
direct residual group addition.  Contact gcd may recover only x-collisions or
trivial relations.  Dual incidence may lose its cold-cost comparison to a direct
`-2P` table.  These are expected failure modes to measure, not reasons to relabel
a valid identity as an algorithm.  No construction here is presented as a
sub-square-root method.
