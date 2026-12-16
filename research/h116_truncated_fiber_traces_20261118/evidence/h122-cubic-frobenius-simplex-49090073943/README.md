# H122 run 49090073943 evidence

This is the retained subset of the two connector-downloaded GitHub Actions
artifacts for qualified H122 run `49090073943`, attempt 1. `RUN.txt` binds the
run, all job IDs, both artifact IDs, sizes and matching upload/download ZIP
digests. `ORIGINAL_*_SHA256SUMS` are the exact internal manifests from those
artifacts. Both passed before any result inspection. [pcc:unverified]

`result.json`, `custody.json`, producer/verifier timing receipts, both
verifier outputs and all five mutation exits/refusals are copied byte for byte
from the artifacts. `ledger.tsv.xz` and `seed-streams.tsv.xz` are deterministic
lossless XZ encodings of the qualified primary copies; their decoded hashes
are bound by `result.json` and `DECODED_SHA256SUMS`.

`frozen-audit.json` is retrospective and nonqualified. It is reproduced by:

```text
python3 ../../h122_cubic_frobenius_simplex_frozen_audit.py . frozen-audit.recheck.json
cmp frozen-audit.json frozen-audit.recheck.json
```

It uses only the frozen ledger, frozen seed stream and preregistered statistic.
It does not alter the qualified result or fit a replacement.
