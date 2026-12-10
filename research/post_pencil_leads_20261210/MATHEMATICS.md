# Mathematics for post-pencil relation inverses

All constructions are candidate mathematics, novelty-unverified and
`[pcc:unverified]`.  Let `E: y^2=x^3+ax+b` over `F_p`, with `p>3`, and let `G`
be a prime-order subgroup.  Points at infinity, vertical lines, two-torsion and
repeated coordinates require explicit charts or exclusions.

## 1. Intersection divisors supply the required sign convention

If a plane curve `C` of degree `d` does not contain `E`, its intersection with
the plane cubic `E` has degree `3d`.  With the standard chord-tangent group law,
the sum of the intersection points, with multiplicity, is `O`.  Thus contact of
order `k` at `P` contributes `kP` to an exact relation.  This identity is a
control, not a claimed advance.  The advance would be a cheaper target-conditioned
construction and inverse than the matched solver.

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

A root `t*` is accepted only after recovering the repeated residual coordinate

```text
u = gcd(F_Q(x,t*), partial_x F_Q(x,t*))
```

and constructing its point `P` in a valid chart.  If the contact has order two
and the residual divisor is `2P`, then

```text
2P + P_1 + ... + P_s + Q = O.
```

Higher contact order is handled separately, never inferred from a root alone.
Base-locus roots, leading-coefficient drops and inseparable/exceptional charts
are controls.  The proposed new operation is the residual contact-to-point
inverse, not the discriminant identity.

## 3. Repeated-root inverse on a Semaev branch

For a target coordinate `x(Q)`, write the three-coordinate Semaev polynomial as
`S_3(x,t,x(Q))`.  Compute

```text
D_Q(x) = Disc_t S_3(x,t,x(Q)).
```

At a root `x=x(P)`, recover the repeated `t` root by

```text
gcd(S_3(x(P),t,x(Q)), partial_t S_3(x(P),t,x(Q))).
```

If that root is `t=x(R)`, sign resolution must produce an exact relation among
`2P`, `R` and `Q`.  Repeated coordinates, `P=±R`, two-torsion and trivial
relations are separately labelled and excluded from independent-rank counts.

This differs from the reviewed `disc_T S_3 = 16 f(x_1) f(x_2)` identity and its
quadratic-character filter: the proposed inverse discriminates in a summand
variable and must return a repeated root and an exact curve relation.  A
character bit or a factorization pattern alone is not accepted.

## 4. Dual tangent incidence with an exact point inverse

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
are all charged.  The generic-group-model control in `KN-OPEN-005` is mandatory:
if the augmented oracle is simulable with constant overhead, no sub-birthday
interpretation is allowed even if an engineering gain remains possible.

## 5. Osculating-conic residual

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
Semaev solve.  Existing conic-based group-law formulas are prior art, not the proposed
target-conditioned inverse.

## 6. Third-order-contact cubic residual

A plane cubic meets `E` in nine points with multiplicity.  Generically, impose
third-order contact at `P`, passage through `Q`, and passage through four
declared base points `R_1,...,R_4`.  These eight conditions on the
eight-dimensional projective cubic space determine a cubic when the evaluation
matrix has full rank.  Let `T` be the residual intersection.  Then

```text
3P + Q + R_1 + R_2 + R_3 + R_4 + T = O.
```

The previous higher-order-jets lead supplies local coefficients useful for the
contact check, but this lead's object is the global cubic intersection and its
exact residual inverse.  The direct control computes
`T=-3P-Q-R_1-R_2-R_3-R_4`.  Contact order, rank, base-locus degeneracy and
exceptional charts must all be checked before a relation counts.

## 7. Common obstruction

Leads 5 and 6 may collapse to expensive restatements of direct residual group
addition.  Leads 2 and 3 may recover only trivial relations.  Lead 2's generic
resultant may cost more than the original Semaev solve.  These are expected
failure modes to measure, not reasons to relabel a valid identity as an
algorithm.  No construction here is presented as a sub-square-root method.
