# P-192 quartic partial relations

This directory contains the precommitted protocol, native producer and
separate checker, the complete accepted 512-relation stream, cost receipts and
the bounded result report.

The accepted result is a verified null graph, not a transfer failure: 512
quartic PP relations and their transported P-192 partial sums pass, but their
1,024 residual points are all distinct.  Residual rank is 512, nullity is zero
and the closed rank stays 428.  See [REPORT.md](REPORT.md) for the result,
limits and full cost ledger, and [PROTOCOL.md](PROTOCOL.md) for the frozen
decision rule.

Reproduce with a fresh destination:

```sh
bash run.sh \
  ../p192_quartic_transfer_scale_20261128/evidence/replay-20261128-v4/relations/result.json \
  evidence/replay-<new-id>
```

The exact accepted relation stream and independent checker output are under
`evidence/run-20261129-v3/`.  The earlier `run-20261129-v2/` receipts preserve
the standalone-field initialization defect that was fixed before v3.  Results
remain unsigned `[pcc:unverified]`.
