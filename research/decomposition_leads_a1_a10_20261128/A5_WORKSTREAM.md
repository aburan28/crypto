# A5 workstream: implicit joint oracle inside the Theorem-20 window

Status: **no qualifying oracle constructed**.  The strongest new reduction in
this workstream isolates one exact data-structure primitive whose construction
would suffice, but no implementation or theorem supplying that primitive was
found.  Every statement in this file is `[pcc:unverified]`.

**Independent-review correction and affine-collision repair.** `A5_REVIEW.md`
found that the original ordinary-evaluation determinant covered only distinct
leaves.  `a5_hermite/README.md` now supplies the missing degree-six confluent
Hermite matrix for every affine multiplicity pattern at `m=5`, and its
deterministic checker passes all eleven partitions, target/leaf collisions,
and affine two-torsion controls.  `A5_HERMITE_REVIEW.md` independently checked
the derivation, basis, finite-field descent, template count, and exponent
ledger, then exhausted all 924 affine degree-six multisets on an additional
curve over `F_7` with zero determinant/group-sum mismatches.  This repair
assumes a nonsingular short-
Weierstrass curve in characteristic `p>5`; the point at infinity and small
characteristics require separate charts.  Moreover, `q<1/2` crosses the literal
`s'+t<m-1` inequality but not the complete piecewise Theorem-20 sub-rho gate:
for the only potentially sub-rho row, `m=5`, a positive query exponent must
satisfy `q<1/4`, while `m>=6` is already on or above the second-branch
boundary at `q=0`.  Thus this workstream supplies a reviewed intermediate
reduction, not a qualifying oracle. `[pcc:unverified]`

## Sources and scope checked

- `papers/prime-field-summation-barrier/SUCCESSOR_PROGRAM.md`, especially
  Theorems 18, 20, 21--24, 26, and 28 and Propositions 19, 25, and 27.
- `papers/prime-field-summation-barrier/LITERATURE.md`, including its recorded
  Dinur--Golovnev, Chung--Larsen, and Golovnev--Guo--Horel--Park--Vaikuntanathan
  indexing references and parameter translation.
- Workspace notes
  `docs/notes/pursue-exotic-leads-20261126/lead7-thm20-statements.md` and
  `docs/notes/prime-field-ic-leads-20261126/README.md`.
- The earlier `A5_ORACLE_ATTEMPT.md` on this branch.

The research-KB wrapper was attempted on 2026-11-29 and returned
`research-kb: no executable found`; the MCP was not exposed.  This workstream
therefore uses the committed source review above and makes no literature
completeness or novelty claim. `[pcc:unverified]`

## Required interface

For a fixed factor base `F={P_1,...,P_N}` and an input target point `T`, an A5
oracle must use target-independent preprocessing `N^(s'+o(1))`, target-dependent
work `N^(t+o(1))`, and return an actual verified tuple

```text
(i_1,...,i_m) with P_(i_1)+...+P_(i_m)=T,
```

or an exact `none`.  It must charge root extraction, false positives, witness
recovery, and point-sum verification.  With the conventional sparse-linear-
algebra floor incorporated into `s'`, the requested branch has `s'>=2` and
`s'+t<m-1`. `[pcc:unverified]`

## Complete integer-window audit for `m=5..9`

All nonnegative integer pairs in the literal strict window have the compact
description shown below.  The last column removes `s'=0,1`, which are replaced
by `s'=2` when the conventional `N^(2+o(1))` linear-algebra charge is present.
The enumeration agrees with `verify_desk.py`. `[pcc:unverified]`

| `m` | all integer pairs, grouped by `s'` | count | pairs with `s'>=2` | count |
|:--:|:--|--:|:--|--:|
| 5 | `s'=0:t=0..3; 1:0..2; 2:0..1; 3:0` | 10 | `2:0..1; 3:0` | 3 |
| 6 | `s'=0:t=0..4; 1:0..3; 2:0..2; 3:0..1; 4:0` | 15 | `2:0..2; 3:0..1; 4:0` | 6 |
| 7 | `s'=0:t=0..5; 1:0..4; 2:0..3; 3:0..2; 4:0..1; 5:0` | 21 | `2:0..3; 3:0..2; 4:0..1; 5:0` | 10 |
| 8 | `s'=0:t=0..6; 1:0..5; 2:0..4; 3:0..3; 4:0..2; 5:0..1; 6:0` | 28 | `2:0..4; 3:0..3; 4:0..2; 5:0..1; 6:0` | 15 |
| 9 | `s'=0:t=0..7; 1:0..6; 2:0..5; 3:0..4; 4:0..3; 5:0..2; 6:0..1; 7:0` | 36 | `2:0..5; 3:0..4; 4:0..3; 5:0..2; 6:0..1; 7:0` | 21 |

No candidate below realizes any one of these pairs.  Merely writing down a
pair is not an oracle construction. `[pcc:unverified]`

## New reduction: Riemann--Roch evaluation to varying-form pair indexing

This is the closest construction attempt found in this workstream.  It
replaces the full `S_(m+1)` system by one exact constant-dimensional incidence
condition, but it leaves a nontrivial indexing primitive unsolved.
`[pcc:unverified]`

Let `d=m+1`, let `V=L(d*O)` (so `dim(V)=d` on an elliptic curve), fix a basis
of `V`, and write `v(P) in V*` for evaluation at an affine point `P`.  For `d`
distinct points `R_1,...,R_d`, their evaluation determinant vanishes exactly
when a nonzero function in `L(d*O)` vanishes at all of them.  Its divisor then
has those `d` zeros and pole divisor `d*O`; hence

```text
det(v(R_1),...,v(R_d)) = 0  iff  R_1+...+R_d = O.
```

Taking `R_1,...,R_m` from the factor base and `R_d=-T` turns distinct-index
decomposition into one determinant-zero query.  For `m=5`,
`a5_hermite/README.md` replaces repeated evaluation rows by the normalized
jets `(D^k/k!)v(P)` for `0<=k<e_P`, using the nonvanishing affine tangent
derivation `D=2y*d/dx+(3x^2+a)*d/dy`.  The resulting determinant is zero
exactly when the multiplicity-weighted point sum is zero, including when
`-T` equals one or more leaves.  The finite checker covers all eleven
partitions of six.  All returned tuples still require direct elliptic
point-sum verification.
`[pcc:unverified]`

Preprocess every coloured factor-base pair as a Pluecker vector

```text
a_(i,j) = v(P_i) wedge v(P_j) in Lambda^2(V*).
```

There are `M=Theta(N^2)` such records including their two leaf indices.  For a
query target and an ordered choice of `m-4` remaining leaves, form

```text
u = v(-T) wedge v(P_(k_1)) wedge ... wedge v(P_(k_(m-4)))
    in Lambda^(m-3)(V*).
```

The remaining four leaves are two stored pairs `a,b`, and the decomposition
condition is exactly

```text
u wedge a wedge b = 0.
```

For fixed `u`, this is orthogonality under the alternating bilinear form
`B_u(a,b)=u wedge a wedge b`.  Equivalently, after quotienting `V*` by the
`(m-3)`-space represented by `u`, it asks for two projected two-planes in a
four-dimensional quotient that intersect.  In the distinct template, source
indices must be disjoint.  In a Hermite template, deliberate source equalities
are allowed but carry different jet orders.  The 4,051 labelled equality/jet
templates at `m=5` are constant in `N`; their pair-jet catalogues contain at
most `O(N^2)` records in total up to a constant factor, so the multiplicity
repair preserves preprocessing exponent `s'=2`.
`[pcc:unverified]`

Define **Varying-Form Decomposable Orthogonal-Pair Indexing (VFDOPI)** as:

1. preprocess `M` decomposable bivectors, with source witnesses, in
   `M^(1+o(1))` work and space;
2. on a decomposable query form `u`, return two source-disjoint records with
   `B_u(a,b)=0`, or certify none, in `M^(q+o(1))` work; and
3. be exact or Las Vegas, charging all candidate verification.

For unrestricted `m=5` decompositions, this interface is strengthened to
**pattern-aware Hermite VFDOPI**: the query also names one of the finite
equality/jet templates, and the returned pair records must satisfy its fixed
source equalities and inequalities.  Iterating every template and enumerating
one remaining leaf preserves target exponent `t=1+2q`.  This is still a
missing data structure, not an implemented oracle. `[pcc:unverified]`

If VFDOPI existed with `q<1/2`, the construction above would have

```text
s' = 2,
t  = (m-4) + 2q,
s'+t = m-2+2q < m-1.
```

Thus one sub-square-root-in-`M` VFDOPI index would clear the literal strict
inequality for every fixed `m=5..9`.  It clears the full piecewise Theorem-20
sub-rho condition only for `m=5`, where positive `q` must satisfy `q<1/4`.
A polylogarithmic VFDOPI query (`q=0`) would
land at the concrete integer points `(s',t)=(2,m-4)`, namely `(2,1)`, `(2,2)`,
`(2,3)`, `(2,4)`, and `(2,5)`.  At `q=1/2` it is exactly on the forbidden
boundary; it must be strictly better. `[pcc:unverified]`

This is a reduction to the missing oracle, not the oracle itself.  No checked
source supplies the required VFDOPI data structure. `[pcc:unverified]`

## Attempts to realize or falsify the primitive

### Pair scan and explicit four-leaf materialization

Scanning one stored bivector and asking whether its `B_u`-hyperplane contains
another record takes `Omega(M)` outer iterations even under an optimistic
constant-time point--hyperplane query.  This is `q=1`, so
`s'+t=m`, the ordinary split-sum line.  Materializing all pair-pair records
costs `M^2=N^4`; even granting constant-time query afterwards gives
`s'=4`, `t=m-4`, again `s'+t=m`.  Neither clears any integer window.
`[pcc:unverified]`

### Low-rank Gram matrix

Writing the stored bivectors as columns of a constant-row matrix `A`, the
pair tests are the entries of `G_u=A^T L_u A`.  Its rank is bounded by the
constant ambient exterior dimension, but the question is whether **some
entry is zero**.  The determinant of `G_u` is identically zero once `M` exceeds
that dimension and carries no witness information.  Forming all entries costs
`Theta(M^2)`, and the low matrix rank by itself gives no zero-entry locator.
This is the same target-specialized-rank failure isolated in the successor
program, now in a concrete exterior representation. `[pcc:unverified]`

### Product of entries, subproduct trees, and randomized sampling

The exact zero detector `prod_(a,b) B_u(a,b)` has `Theta(M^2)` factors.
An explicit product tree therefore has `N^4` leaf provenance, while evaluating
or recovering a zero factor still needs a descent to a source pair.  Sampling
fewer factors is not one-sided complete: at balanced density the expected
number of valid tuples per target is constant, so a subconstant fraction of
the pair-pair space misses a unique witness with probability tending to one.
No compact factorization of this product with exact source recovery was
found. `[pcc:unverified]`

### Transposed multipoint evaluation

For an `a+(m-a)` split, a product polynomial for one side has `N^a` roots.
Testing it at all shifted candidates from the other side gives `B*N^(m-a)`
evaluation points across `B` targets.  Fast or transposed multipoint
evaluation changes logarithmic factors but must read those points and recover
the matching root provenance.  Its audited exponents remain `s'=a`,
`t=m-a`, hence `s'+t=m`.  Eliminating all evaluation points into a polynomial
in the target instead materializes degree `N^m`. `[pcc:unverified]`

### Exact quotient, Fourier, and tensor-rank encodings

The group-algebra identity for the equality tensor has one character term per
group element.  At the balanced factor-base boundary this is `p=Theta(N^m)`
terms, and obtaining cyclic character labels of elliptic points requires the
discrete-log coordinates the algorithm is meant to recover.  Exact global
separated/tensor encodings also inherit the support-rank result recorded in
the successor program.  Specializing to one target makes the incidence rank
small because there are only constantly many expected decompositions; it
does not locate them. `[pcc:unverified]`

### Semaev-chain DP, resultants, and algebraic root gates

Exact S3-chain states enumerate attainable partial sums before saturation;
explicit coefficient arrays, resultants, or quotient bases reproduce the
materialized `N^(m-1)`/`N^m` boundary.  A succinct high-degree correspondence
plus a genuine finite-field root gate remains outside the existing barriers,
but no root algorithm was found that both avoids degree expansion and returns
factor-base leaf witnesses with the required preprocessing/query exponents.
A compact expression without charged specialization and witness recovery is
not a construction. `[pcc:unverified]`

### Evaluation-code / scalar-label shortcut

If every factor-base point were supplied with its scalar in the prime-order
subgroup, the problem would become modular `m`SUM indexing and admit additive
fingerprints.  Computing those labels is the elliptic discrete-log problem.
Coordinate hashes are not additive; on a prime-order group an exact
compositional quotient is trivial or injective, as covered by Theorem 21.
This route is circular unless it constructs a new coordinate-only compatible
map. `[pcc:unverified]`

## Decision and sharp next lemma

No candidate in this workstream constructs an oracle in any of the enumerated
integer windows, so the protocol's `no experiment until construction` rule
continues to apply.  The Hermite repair closes the repeated-affine-leaf
determinant obligation at `m=5`; the remaining constructive question is to
build, or rule out in an explicit algebraic-RAM/cell-probe model, a linear-
preprocessing exact **pattern-aware Hermite** index for `M` pair-jet bivectors
whose varying-form orthogonal-pair query costs `M^(1/4-epsilon)` for some fixed
`epsilon>0` and returns source witnesses. `[pcc:unverified]`

The smallest discriminating next lemma is therefore:

> **Hermite-VFDOPI lemma.** For the pair-jet Pluecker records arising from
> elliptic `L(6O)` evaluations and every fixed multiplicity template, either
> construct an exact/Las-Vegas
> `P=M^(1+o(1)), Q=M^(q+o(1))` source-recovering index with `q<1/4`, or prove
> `Q=M^(1/4-o(1))` for linear-space preprocessing in a precisely stated model.

The constructive side would immediately instantiate A5 with
`s'=2, t=m-4+2q`; the lower-bound side would close this new determinant/
exterior-algebra route only, not the unrestricted Theorem-20 window.
`[pcc:unverified]`
