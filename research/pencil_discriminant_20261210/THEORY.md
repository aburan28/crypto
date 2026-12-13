# Pencil-discriminant representation

## 1. Point-selected pencils in a fixed net

Let `N` be a net of plane cubics over `F_p`, written in a fixed basis as

```text
C_(a,b,c)(X,Y,Z) = a C_0 + b C_1 + c C_2.
```

For example, a net can be obtained from seven base points in general position:
the ten cubic coefficients modulo seven independent evaluation conditions leave
a three-dimensional space.  General-position and independence are checked, not
assumed.

For a point `Q = (u:v:w)`, evaluation at `Q` imposes

```text
a C_0(Q) + b C_1(Q) + c C_2(Q) = 0.
```

The solution space is a pencil `P_Q subset N`.  Choose its basis
`A_Q,B_Q` deterministically.  Every member of the pencil contains `Q`; the
pencil's base locus and its singular members are algebraic data attached to `Q`.

This construction does not require the scalar of `Q`.  It does require exact
curve/point membership and a nondegenerate net.

## 2. Discriminant representation

For the pencil member `u A_Q + v B_Q`, let

```text
D_Q(u,v) = Disc_(X,Y,Z)(u A_Q + v B_Q).
```

The discriminant of a plane cubic is homogeneous of degree 12 in its
coefficients, so `D_Q` is a homogeneous degree-12 polynomial in `(u,v)` whenever
the pencil is nondegenerate.  Its roots, with multiplicity, are the singular
members of the pencil.

If `M` changes the pencil basis, then

```text
D_(new basis) = det(M)^12 D_(old basis) composed with M^(-1).
```

Thus the projective root set is basis independent.  The protocol checks this
covariance rather than comparing raw coefficient vectors under unrelated bases.

The proposed **pencil-discriminant representation** of `Q` is the projective
polynomial `D_Q`, equivalently its singular-member multiset.  A point-to-spectrum
collision is possible and must be measured: if `D_Q = D_R` for distinct points,
the representation needs a supplementary invariant or is not point-separating.

## 3. Shared factors as candidate smoothness evidence

For targets `Q,R`, compute

```text
G_(Q,R) = gcd(D_Q, D_R).
```

A nonconstant shared factor identifies a shared singular-member type or an exact
shared singular member under the chosen pencil coordinates.  The intended
smoothness mechanism is that such a shared object may specialize to a relation
between factor-base points and the targets.

A shared factor is only a candidate.  To become a relation witness, the protocol
must produce the singular member, its base/fibre data and an exact curve relation.
If no such map exists, the shared factor is an algebraic coincidence and the
proposed route closes negatively.

The representation therefore addresses smoothness through **factorization and
gcd of singular-fibre polynomials**, not through a homomorphic point readout.
This avoids the prime-cyclic-to-torsion-free obstruction, but supplies no free
algorithm.

## 4. Relation-recovery obligation

Let `S` be a shared singular member.  A useful inverse map must recover points
`P_1,...,P_m` in the factor base and signs such that

```text
P_1 + ... + P_m = Q
```

or a declared relation involving several targets.  The map may use the pencil's
base locus and the singular member's resolution, but every step must be explicit
and charged.  A shared discriminant root without this inverse is not a relation.

The same requirement applies to a claimed smooth set: its density and the cost
of recovering `s(Q)` both matter.  A discriminant that selects points but has no
cheap inverse remains only a selector.

## 5. Obstructions

1. **Resultant cost.**  Computing `D_Q` by generic elimination may cost more than
   the relation solve it is meant to replace.
2. **Basis and coordinates.**  Raw discriminants are not comparable under
   unrelated pencil bases; covariance or a common frame is mandatory.
3. **Point collisions.**  Distinct targets can have the same singular spectrum.
   The point-fibre of `Q -> D_Q` must be measured.
4. **No relation inverse.**  Shared singular members need not imply an elliptic
   group relation.  Only an explicit recovered relation counts.
5. **Degeneracy.**  Reducible, nonreduced or singular pencil members and base
   points require explicit charts and multiplicity handling.

## 6. What would be an advance

A positive result requires a direct discriminant/shared-factor computation that
recovers exact relations, preserves the required relation rank, and costs less
than the matched enumeration/Semaev reference on growing inputs.  A valid
degree-12 discriminant or a shared factor alone is enabling geometry, not an
ECDLP algorithm.
