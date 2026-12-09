# Binary-factor panel repair 1 implementation

Status: source-only repair; no repaired panel command has been invoked.

The repair matches `REPAIR1_PROTOCOL.md` exactly:

- `best_shared_order` runs 64-restart MinFill and MinDegree and keeps the
  smaller `(width, log2_cost)` result, preferring MinFill on an exact tie;
- semantic normalization uses that helper with no algorithm change;
- panel candidate rebuilding uses the same helper;
- the registered raw control builder remains unchanged;
- a dedicated regression test requires configuration 0 to equal the normalized
  baseline both structurally and byte-for-byte.

All 30 scoped tests pass, including exhaustive construction and multiplication
replay for all 163 configurations and all three mutations. The first repair
test run caught an edit applied to the registered raw builder rather than the
panel builder; that unintended edit was reverted before commit, and the final
source diff contains only the helper, its two frozen call sites and the new
test.

The attempt-1 runner remains retired. A new release runner and remote
`REPAIR1_PRECALL.json` are required before any repaired outcome call.
`[pcc:unverified]`
