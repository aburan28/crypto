# P-192 nonlinear conic relation expansion

This directory freezes and replays the first bounded nonlinear-section run on
the retained P-192 target quartic. Five accepted points determine a conic; an
admitted section has a distinct rational three-point residual, which is
explicitly promoted and charged.

With the retained accepted input tree present, reproduce from the repository
root with:

```bash
study=research/p192_quartic_conic_expansion_20261129
"$study/run.sh" \
  research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  "$study/evidence/replay-local"
```

The wrapper verifies immutable inputs, uses one selected CPU and a 1 GiB
per-process virtual-memory cap, performs strict producer/checker builds, runs
the actual KM/back-map collector, runs the separate GMP/OpenSSL checker, and
requires a second producer execution to be byte-identical. See
`PROTOCOL.md` for the frozen decision rule and scope.
