# P-192 cubic-bicontact acceptance ledger

This nonlinear continuation changes the residual universe from conics to
cubics. It compares double contact at two Frobenius-stable degree-two places
with simple incidence at four such places. Both arms impose eight base-field
conditions on the ten-dimensional cubic space and retain 4,096 deterministic
members.

The retained conic baseline already supplies actual quartic Jacobian
relations, transported P-192 zero sums, independent OpenSSL replay and four
public `B F = [6]` companion checks. Its source-closed evidence is under
`research/p192_quartic_conic_expansion_20261129/evidence/replay-20261129-v2`.
That evidence is not evidence for this cubic family.

This directory is accepted as source-qualified only when `build-controls.sh`
passes strict and sanitizer builds with identical control output. Those
controls read no scientific inputs and make no yield claim.

A cubic scientific result is accepted only when `run.sh` completes against the
frozen accepted construction and an independently replayed 225-fiber census
containing at least four degree-two places. The output must contain:

- 4,096 accounted members in each arm, with every rejection in exactly one
  named class;
- a complete Khuri--Makdisi zero check and transported P-192 zero check for
  every admitted quartic relation;
- independent reconstruction of every cubic, intersection, residual factor,
  sparse row and OpenSSL relation sum;
- independent replay of all census traces, exceptional map representations
  and the four public `B F = [6]` companion cases;
- byte-identical deterministic producer replay, exact source/input/binary
  manifests, per-step resource records and total cost summaries;
- arm and pooled yield, rank, nullity, dependency and coefficient-aware
  2-core measurements.

The retained `evidence/local-20261210-v1` output satisfies these arithmetic,
replay, provenance and cost requirements. It records 1,757 admitted bicontact
relations and 1,719 controls, but zero nullity and an empty 2-core in both
arms. The arithmetic result is accepted; the bicontact arm is not useful under
the frozen comparison rule. [pcc:unverified]
