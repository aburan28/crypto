# Binary-factor panel attempt 1: implementation-invalid stop

Status: **INVALID_IMPLEMENTATION**. No panel score was computed.

The merged pre-call receipt was verified byte-for-byte before the first
permitted invocation. The bound runner exited with code 2 before candidate
enumeration or strict lowering. Standard output is empty; standard error is:

```text
tensor-multiplier-synth: binary-factor panel baseline rebuild
```

The frozen byte guard compared the normalized baseline with configuration 0,
which is the no-rewrite baseline rebuilt through the panel mapper. The mapper
recomputed `shared_order` with 64 MinFill restarts only. Existing semantic
normalization computes both 64-restart MinFill and MinDegree orders and keeps
the smaller `(width, log2 work)` result. The network and multiplication were
unchanged, but the serialized order differed, so the guard correctly stopped.

The failure happened before the loop over 163 configurations, before any
mutation control, before `lower_strict`, and before any winning candidate or
cost tuple existed. The old runner and receipt are retired and will not be
rerun. Raw evidence is `results/first.stdout` (0 bytes) and
`results/first.stderr` (62 bytes); hashes and the exact scope boundary are in
`results/ATTEMPT1.json`. `[pcc:unverified]`

The frozen repair is [`REPAIR1_PROTOCOL.md`](REPAIR1_PROTOCOL.md). It changes
only shared-order selection and adds a byte-equality regression test. The
163-configuration panel, semantics, mutation controls, strict scoring and stop
rules remain unchanged.
