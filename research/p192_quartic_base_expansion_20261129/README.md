# P-192 quartic factor-base expansion

This directory executes the frozen deterministic expansion from integer
abscissae `0 <= x < 10000` to `0 <= x < 20000`. It does not extend the
completed old-old secant schedule: only new-anchor secants and all tangents
are enumerated after the exact old prefix is recovered.

From the repository root, reproduce the accepted run with:

```sh
research/p192_quartic_base_expansion_20261129/run.sh \
  research/p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  research/p192_quartic_base_expansion_20261129/evidence/replay-20261129-v1
```

The wrapper refuses an existing output directory, pins all retained input
hashes, archives source and input bytes, uses one selected CPU and a 1 GiB
per-worker virtual-memory limit, and records strict-build, producer and
separate-checker resource receipts. Evidence remains `[pcc:unverified]`.

The accepted v2 run added 10,111 points and 413 independently replayed
vertical relations. Rank increased from 428 to 841. Complete incremental line
closure found zero repeated slopes and zero new nonvertical sections, so line
rank gain and dependency recovery were both zero. See `REPORT.md`,
`RESULTS.json` and the self-contained `evidence/replay-20261129-v2` directory.
