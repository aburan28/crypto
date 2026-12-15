# Protocol deviations

All entries are `[pcc:unverified]`.

## D1 — toy solver controls preceded structural rewrite scoring

The frozen protocol requires the full exact rewrite product to be scored and
retained before any solver output exists. The implementation instead ran six
toy correctness rows first: F31/4 and F127/8 under `qfff-gb`, `qfff-split` and
`qfbv-mersenne-cadical`. No F8191 query had been sent to a solver.

The toy rows exposed backend-specific runtimes and conflicts, so the original
blinding claim cannot be restored. Their exact-output correctness remains
checkable, but any later performance conclusion from this lane is exploratory
rather than a fully preregistered confirmation.

Mitigation is mechanical and deliberately conservative:

- score all 24 frozen rewrite combinations, without deleting or adding one;
- compute retention only from source-defined structural metrics;
- consume no solver result, runtime, conflict count or model in scoring;
- retain both the global Pareto front and every backend-local Pareto front;
- preserve all three backend modes even when another representation dominates
  one structurally; and
- record `solver_feedback_inputs = 0` in the score artifact.

This deviation does not authorize a cap change, retry, new fixture, altered
formula or changed advancement threshold.
