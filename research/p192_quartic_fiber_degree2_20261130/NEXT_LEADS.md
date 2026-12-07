# Successors after the complete-fiber degree-two census

These are census-dependent designs, not amendments to the frozen 225-fiber
experiment.  They remain disabled until that experiment produces an
independently replayed payload and complete cost record.  A successor requires
its own protocol, source checkpoint and one-shot admission before scientific
execution.  Nothing below is a relation-yield or speed claim.
[pcc:unverified]

## Lead 1: Frobenius-stable quadratic-contact conic pencils

Let `Z={P,P^p}` be an irreducible degree-two place retained by the census.
For a conic `N`, incidence and first-order contact at both conjugates give four
base-field linear conditions on the six coefficients of `N`.  When the
constraint matrix has rank four, its kernel is two-dimensional and therefore
defines a projective conic pencil.  The rank condition and both extension-field
contact conditions must be checked explicitly; exceptional or singular
members are classifications, not silent omissions.  [pcc:unverified]

On the plane quartic, every proper member of this pencil has complete
intersection divisor

```text
D_N = 2 Z + R_N,             deg(R_N) = 4.
```

Thus this family is neither the completed fixed-base line schedule nor any
prior rational-anchor conic family.  Its residual universe is confined to a
quartic divisor while the fixed contact support is nonrational.  Relative to
the retained conic reference, the transported row is

```text
2 Tr(B(Z)) + Tr(B(R_N)) - 2 B(H_ref) = O.
```

The fiber census supplies the independent identity `Tr(B(Z))=[2]Q`, so the
contact contribution must equal `[4]Q`.  The checker must also evaluate both
conjugates directly; substituting the census identity without replay is not an
accepted transport check.  [pcc:unverified]

Classify the squarefree residual factorization before admission.  The primary
mixed-base patterns are

```text
1+1+1+1,  1+1+2,  2+2.
```

Patterns `1+3`, `4`, repeated factors, degree drop and exceptional map charts
remain fully counted.  For a random squarefree quartic over a large finite
field, the permutation-cycle calibration for the three admitted patterns is

```text
1/24 + 1/4 + 1/8 = 5/12.
```

Conditional on that calibration, the mean number of residual closed-place
columns is

```text
(4/24 + 3/4 + 2/8) / (5/12) = 14/5.
```

These fractions are only a preregistration baseline.  They do not predict the
actual quartic pencil, support reuse, transported-column collisions or rank.
[pcc:unverified]

### Deterministic schedule after the census

If the replayed census has no quadratic place, record this family as
inapplicable and do not replace it with a post-hoc rational schedule.  If it
has `m>0`, preserve the producer's canonical place order.  A successor may use
exactly 4,096 raw pencil members, balanced by `place_index = a mod m` for raw
ordinal `a`.  Canonical row reduction fixes a pencil basis.  Local ordinal zero
selects the projective infinity member; later parameters are SHA-256 reductions
of the protocol identifier, complete place key and local ordinal modulo `p`.
Duplicate parameters, rank drops and singular members remain charged.

This rule is a deterministic function of the census payload, not its relation
outcomes.  The exact protocol identifier, hash-to-field encoding, basis
normalization and 4,096 cap must be frozen before any contact member is
factored.  [pcc:unverified]

For every place, retain the first admitted member as its pencil reference.
Check both forms of each later row:

1. the full divisor `D_N-2H_ref`; and
2. the anchor-cancelled divisor `R_N-R_reference`, obtained by subtracting two
   members of the same pencil.

The second form tests whether a shared pencil reference reduces private-column
growth.  It is derived from two separately checked full rows; it is not allowed
to bypass a Khuri--Makdisi check or a P-192 sum check.
[pcc:unverified]

### Required measurements

Record all raw members and factor patterns; distinct rational points and
quadratic places; extension-map and exceptional-chart counts; projected-image
collisions up to sign; private columns; component sizes and coefficient-aware
2-core; full-row, residual-row and pencil-difference rank/nullity; combined
rank gain over the accepted predecessor; and every dependency recombination.
Report both unweighted column count and total geometric degree.

Price source import, `F_p^2` contact constraints, pencil reduction, every
failed member, quartic factorization, KM arithmetic, both-conjugate map calls,
P-192 arithmetic, sparse elimination, replay, output bytes and peak RSS.
Compare promoted projected columns per independent rank with the prior
five-rational-anchor value `1536/512=3`, but preserve the result if it is worse.
No target coefficient or scalar recovery may be inferred from rank alone.
[pcc:unverified]

## Lead 2: two-place conic pencils as the matched structural control

For two distinct census places `Z_i` and `Z_j`, requiring a conic to contain
both Frobenius orbits also imposes four base-field linear conditions.  A
rank-four constraint matrix gives a projective pencil with

```text
D_N = Z_i + Z_j + R_N,       deg(R_N) = 4,
```

and fixed transported contribution `[2]Q_i+[2]Q_j`.  Use cyclic adjacent
pairs in canonical census order and the same total member cap, hash-to-field
schedule, factor filters, arithmetic checks and cost ledger as Lead 1.  Do not
search over place pairs after observing residuals.  [pcc:unverified]

This arm distinguishes a gain caused by nonrational closed-place anchors from
one caused specifically by first-order contact.  Compare accepted pattern
rates, place reuse, projected collisions, rank per promoted column and total
cost.  A contact advantage is not established unless it survives the matched
two-place arm and independent replay.  [pcc:unverified]

## Activation decision

1. Run and replay the complete 225-fiber census exactly once.
2. If `degree2_places=0`, stop both leads as inapplicable and retain the bounded
   negative.
3. If `degree2_places>0`, freeze one protocol containing both arms and their
   common deterministic schedule before factoring any conic member.
4. Admit a scientific conclusion only after separate geometry/factorization
   replay, actual quartic Jacobian checks, both-conjugate transport checks,
   P-192 subgroup/sum checks, byte-identical producer replay and a complete
   cost record.

Any later two-large-prime hypergraph stage must use actual coefficients modulo
the P-192 subgroup order and replay every cancellation in both Jacobians.
Ordinary unweighted graph cycles are not sufficient.  [pcc:unverified]
