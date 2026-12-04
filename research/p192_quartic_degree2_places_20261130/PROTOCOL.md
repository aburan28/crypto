# P-192 tangent degree-two closed-place protocol — 30 November 2026

## Scope and prediction

This is a separate successor to the frozen 1,536-source tangent experiment.
It does not change that experiment or extend the completed fixed-base line
schedule.  It replays the same already-frozen conic-promoted source order but
changes the residual universe: an ordinary tangent whose residual quadratic
is irreducible over `F_p` is retained as one degree-two closed place.

For a source point `P`, tangent line `L_P`, irreducible monic residual `q(T)`
and the fixed rational reference line divisor `H_ref`, the admitted quartic
relation is

```text
2[P] + [q on L_P] - H_ref = 0.
```

The prediction is that retaining this second generic quadratic class creates
nonzero independently replayed relation rank at a measured cost comparable to
the split-tangent arm.  The experiment reports rank per promoted degree-two
place; it does not infer a solver or a speedup.

## Frozen inputs and schedule

- Field, plane quartic, retained degree-six map, fixed base, accepted conic
  relations and conic-promoted points are byte-identical to the accepted
  predecessors.
- Sources are flattened in stored conic-relation order and residual-slot order,
  exactly as in `../p192_quartic_stagewise_tangent_20261130/seed-manifest.json`.
- Exactly 1,536 source ordinals are classified.  No source is added, skipped or
  reordered from an observed result.
- At each smooth source, construct its unique tangent, divide its line
  restriction by the complete anchor multiplicity, and classify the remainder
  as degree drop, ordinary split, ordinary double, ordinary irreducible, flex
  linear or hyperflex.
- Admit only ordinary irreducible residual quadratics.  A repeated tangent line
  after its first occurrence is counted but not admitted.
- There is no acceptance target and no retry.  The run processes all 1,536
  sources once and stops.

The immutable schedule identity is SHA-256 over ordinal, normalized tangent
line, classification and residual coefficients.  All classifications,
including rejected split and exceptional cases, are charged.

## Canonical closed places

Normalize each irreducible quadratic to monic form in the tangent parameter.
The source-place key is the normalized rational tangent line together with the
monic quadratic.  The worker also reconstructs the two extension coordinates
`(x(T),y(T))` modulo the quadratic and verifies the quartic equation,
irreducibility and Frobenius orbit length two.

The source-place key is never replaced by its target image.  Separately, map
both conjugates through the retained rational map, including its local series
chart, and form the elliptic trace.  A finite trace is sign-canonicalized by
the smaller `y` coordinate; infinity has label `(-1,0)`.  Thus the record keeps
both:

- a quartic closed-place key, used for residual cancellation; and
- a signed P-192 trace-image key, used for transported target rows.

This separation prevents two distinct quartic places with the same target
trace from being treated as a quartic cancellation.

## Quartic and target verification

For every admitted place the producer performs an actual Khuri-Makdisi zero
test.  The degree-two support contributes two base-field evaluation constraints
by reducing all monomials modulo its irreducible quadratic.  Together with the
double tangent anchor and a disjoint doubled rational auxiliary line divisor,
this gives the same degree-12 effective-representative check used by the split
tangent arm.

For transport, evaluate `B` at one extension point and at its Frobenius
conjugate independently.  Check map/Frobenius commutation, conjugate closure,
base-field descent of the trace, the P-192 equation, order-`r` subgroup
membership, and

```text
2 B(P) + Tr(B(q on L_P)) - B(H_ref) = O.
```

The separate checker reconstructs every tangent and quadratic from the frozen
inputs with a different extension-field implementation, reevaluates both map
conjugates, checks the recorded trace with OpenSSL P-192 arithmetic, rebuilds
the source-place incidence and target matrices, and replays every dependency.
Neither executable emits a signed independent verdict.

## Relations, yield and independence

Each admitted tangent is an actual quartic relation containing one degree-two
place.  The source residual matrix has one coefficient-`+1` column for that
place.  Only a left-kernel witness of this exact matrix is a closed recombined
quartic row.  Target trace columns are kept in a separate matrix.

Report at least:

- all 1,536 classifications and the immutable candidate-stream digest;
- admitted relations, distinct/repeated place keys and distinct target traces;
- source residual rank/nullity and every cancellation witness;
- target relation rank, combined predecessor rank and rank gain;
- closed nonzero recombinations and their independent replay;
- affine/local/infinity map counts and trace-identity counts;
- factor-base construction, restriction/classification, KM, map/trace,
  elimination, checker and off-worker replay wall/CPU costs;
- peak RSS, input/output bytes, build cost, failed work and predecessor costs.

The primary component gate is a nonzero independently replayed target rank gain
with all promoted degree-two places and all setup/failed work charged.  Closed
row yield is reported separately and may be zero.  No target recovery or rho
comparison is part of this protocol.

## Controls and invalidation

Mandatory controls reject: a reducible quadratic, a repeated/inseparable
quadratic, a changed quadratic coefficient, changed line/source coordinates,
omitted conjugation, changed trace sign, changed trace point, a local-chart
flag mutation, a source-place/target-key substitution, a changed residual
coefficient, a changed kernel coefficient and an omitted source ordinal.

The run is invalid on any source-count, digest, irreducibility, quartic
incidence, smoothness, KM, map, Frobenius, descent, subgroup, relation,
rank/nullity, dependency, custody or independent-replay mismatch.  A launcher
failure before scientific entry is an infrastructure result, not a zero-yield
relation result.

## Execution and custody

The scientific run uses the repository's zero-retry isolated EKS path with a
prelaunch checkpoint, immutable source revision, exact image/toolchain pin,
budget and pool checks, incremental custody and a separate replay job.  The
current AWS role must first pass the exact immutable GitHub OIDC subject
readback documented by PRs #5843 and #5852.  Do not dispatch before that gate.

## Sources and prior work

- Claus Diem, *On the discrete logarithm problem for plane curves*, JTNB 24
  (2012), Sections 3.1--3.3, <https://doi.org/10.5802/jtnb.815>.
- Gaudry, Thériault and Thomé, *A double large prime variation for small genus
  hyperelliptic index calculus* (2004), Sections 2--3,
  <https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>.
- Generic canonical quadratic-place and mixed-column implementations merged in
  repository PRs #5376--#5379 (`plane_curve_geometry.rs`,
  `plane_curve_sparse.rs`, `plane_quadratic_ecdlp.rs`).
- Independent closed-point norm/Frobenius evaluation in
  `../nist_cover_three_tests_20261116/km_pushforward_20261126/verify.cpp`.
- Frozen predecessor protocols and evidence in
  `../p192_quartic_large_prime_20261129/` and
  `../p192_quartic_stagewise_tangent_20261130/`.

The required research-KB fallback was attempted with four mechanism/application
queries but no executable is available in this environment.  No novelty claim
is made from that absence.
