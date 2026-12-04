# Resume: Dickson-basis S5 orbit norm

## Goal

Test whether ordinary-coordinate parity contraction plus exact Dickson
translation lowers the charged four-child S5 component cost against the
strongest ordinary paired baseline, without changing the state or witness
admission gates.

## Lead / hypothesis

Because `x=u+u^-1` changes sign under `u -> -u`, the sign norm can be formed in
the degree-eight ordinary S5 tensor before the `17^3` Laurent expansion. The
hypothesis is an exact component product reduction; the all-depth state factor
16 and missing zero-child selector are expected stops.

## Spec

The frozen prospective specification is `DICKSON_PROTOCOL.md`; the no-S3
custody rule is `GIT_CUSTODY_AMENDMENT_DICKSON.md`. Public fixture and exact
counts are embedded in both Rust binaries and the protocol.

## State

Candidate and independent verifier source compile and their transcript-parser
unit tests pass. No v2 producer, verifier or mutation process has executed.
Draft PR #6825 tracks the lane.

## Next steps

Freeze and publish the source hashes and binary-hash receipt; require
`git_custody_gate_dickson.sh` to emit a successful preflight; then run exactly:

```text
PPLUS_S5_CUSTODY=git_only_owner_override_20261202 \
  run_dickson_local.sh evidence-dickson
```

Inspect, independently replay, preserve, commit and push every output.

## Runs in flight

None. No producer has started.

## Stop and success conditions

Stop with the component-advantage label only if paired/fused coefficients,
independent construction, all evaluations, exact counts and corruption refusal
pass. Otherwise stop as `INDETERMINATE`. In either case state factor 16,
selector incompleteness, algorithm pass zero and `m7_admitted=0` remain bound.
