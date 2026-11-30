# Degree311 Round72 endpoint controls

The first matrix completed72 solver arithmetic checks and48 original-point
scalar checks across six planted targets; all36 endpoint ledgers matched.
Full qualification failed because checker hash maps were incomplete. The first
record is invalid; [failure report](FIRST_ATTEMPT.md) and [PDF](FIRST_ATTEMPT.pdf)
preserve that outcome. A [supplementary native verifier](REPAIR.md) will bind the
existing original/fresh outputs and check the four unreached mutation controls.
It has not executed at this checkpoint. [Protocol](PROTOCOL.md) and
[SOURCE.pdf](SOURCE.pdf) remain the historical pre-run specification.

The implementation uses the frozen extractor arithmetic through a generated
adapter that renames only its CLI entry point; predecessor source files stay
byte-identical. This and fresh-build replay share arithmetic primitives.

Build `driver`, `bridge`, `extractor` and `timed_exec`, then copy them to
`build/frozen-*` and validate `FROZEN_INPUTS.v2.sha256` before execution. The frozen
archive and custody receipt must be published before the complete run.
`run-local.sh` preserves each command, resource receipt and per-case check;
`qualify.sh` repeats transport/solving from O2 builds and rejects four mutations.
Run scripts execute from the repository root and refuse an existing output tree.
The protocol defines the full scope and unresolved costs.

`SOURCE.pdf` is the pre-run visual report. The prior bridge evidence is in
[PR #6044](https://github.com/isogeny-labs/crypto/pull/6044); tracking PR #6046
contains no endpoint scientific result. Kernel discovery is supplied/unpriced.

The initial freeze at commit3075340dab2 was never executed: pre-call code review
found that strict whole-file float rejection also rejected legitimate timing
metadata in a legacy certificate. The v2 checkpoint limits that exception to
hash-pinned legacy containers; all mathematical coefficients remain canonical
string-parsed, and all new public inputs/results still reject floats. The initial
manifest and archive are retained as historical pre-call evidence; use the v2
manifest/archive and frozen-driver-v2 for execution.
