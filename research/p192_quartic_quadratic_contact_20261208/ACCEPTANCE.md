# P-192 quartic-transfer acceptance ledger

This ledger separates the retained measured nonlinear-conic result from the
new quadratic-contact continuation. It does not promote an unrun schedule to a
result.

## Retained measured baseline

The accepted nonlinear-conic run is retained under
`research/p192_quartic_conic_expansion_20261129/evidence/replay-20261129-v2`.
Its producer result and deterministic replay are byte-identical with SHA-256
`d715ce902e5bba18487610da294f1b98a5e07554e2bfd85ea43ae123c8b4f1bb`.
The separate checker result has SHA-256
`536c935946f34553193eae5965ff4356316fb140355ba026b475032d5725b7a4`.

The retained evidence records:

- 512 admitted nonsingular conics from 2,869 deterministic candidates;
- 512 actual Khuri--Makdisi zero checks in the plane-quartic Jacobian;
- 512 transported P-192 zero sums and 512 independent OpenSSL replays;
- conic rank 512, combined rank 940 and left nullity zero;
- 1,536 promoted projected columns, all private to one relation;
- replay of all 9,978 retained map images, including one local-chart and one
  infinity representation;
- four public `B F=[6]` composition companions checked independently in
  OpenSSL arithmetic.

The primary continuation cost was 276.995243977 wall seconds. Including the
mandatory deterministic producer replay gives 489.299335713 wall seconds,
486.447264 user seconds and 2.295910 system seconds, with 459,200 KiB maximum
RSS across the recorded stages. Charging the retained construction, base and
fixed-line path once gives 2,628.583335713 wall seconds through the qualified
replay.

The retained run therefore supplies actual quartic relations, actual
transported P-192 relations, an independent arithmetic replay and complete
stage costs. It does not supply a dependency or a target solve: every promoted
column is private and the combined left nullity is zero.

## Quadratic-contact continuation

The continuation changes the residual universe instead of extending the
closed fixed-base line schedule. It freezes two 4,096-member nonlinear conic
arms: first-order contact at a Frobenius-stable degree-two place and a matched
two-place noncontact control.

The producer and independent checker now cover complete candidate
reconstruction, degree-two pair-field maps, Frobenius trace descent, actual
Khuri--Makdisi checks, transported P-192 sums, reference differences,
coefficient-aware ranks, nullities, hypergraph 2-cores and the retained
exceptional/composition controls. The source-closed wrapper records strict
build, census, producer, checker and deterministic-replay costs.

This continuation remains source-qualified only. Its scientific path requires
an admitted 225-fiber census containing at least two degree-two places. The
latest no-compute GitHub OIDC probe failed before budget reads, and the
repository has no admitted census payload. No quadratic-contact yield, rank or
cost is claimed yet.

## Reproduction pointers

The retained baseline report, PDF, summary and source-closed wrapper are:

- `research/p192_quartic_conic_expansion_20261129/REPORT.md`;
- `research/p192_quartic_conic_expansion_20261129/REPORT.pdf`;
- `research/p192_quartic_conic_expansion_20261129/RESULTS.json`;
- `research/p192_quartic_conic_expansion_20261129/run.sh`.

The next admitted run is frozen by `PROTOCOL.md` and `run.sh` in this
directory. The next result must report the contact and control arms separately
and pooled, including raw yield, residual and target ranks, reference-
difference ranks, dependency count, 2-core size and every recorded stage cost.
