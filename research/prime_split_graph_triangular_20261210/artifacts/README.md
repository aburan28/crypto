# Compact artifacts

`producer/result.json` is the canonical counted-operation and exactness record.
`producer/manifest.json` binds it to the frozen protocol, source, binary and
truthful local admission. Both clean replays and the committed materialization
were byte identical. `[pcc:unverified]`

The generated 27 MiB system tree is deliberately not copied into Git. It is
fully deterministic from the already committed ladder source/spec; all nine
system hashes and exact commands are in [../RUN-RECEIPT.md](../RUN-RECEIPT.md).
No S3 object is required by this user-authorized local run.

