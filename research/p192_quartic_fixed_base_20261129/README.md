# Reproduction

This continuation consumes the accepted raw result from
`p192_quartic_transfer_scale_20261128`. Generate that prerequisite with its
committed `run-relations.sh`, or supply the retained accepted file whose
SHA-256 is fixed in `PROTOCOL.md`. Then run:

```bash
cd research/p192_quartic_fixed_base_20261129
bash run.sh \
  ../p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  evidence/run-YYYYMMDD
```

The wrapper refuses any other prerequisite hash, builds both implementations
under strict warnings, pins one available CPU, applies a 1 GiB virtual-memory
limit, records resource receipts and hashes every source, input, binary, and
output boundary.
