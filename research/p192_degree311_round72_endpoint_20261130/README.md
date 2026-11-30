# Degree311 Round72 endpoint controls

The retained endpoint matrix is now requalified: all72 solver results match
fresh O2 results,48 original-point scalar checks repeat six planted recoveries,
and all36 same-arm source/codomain stage ledgers match. Transport adds recorded
work; no reduction in counted solver work occurred at this endpoint/layout.
[Results](RESULTS.md), [results PDF](RESULTS.pdf), [run report](RUN.pdf), and
[final native receipt](publication/requalified-summary.json).

The original checker failed complete byte binding; its first record remains
invalid, with [failure report](FIRST_ATTEMPT.md) and [PDF](FIRST_ATTEMPT.pdf).
A separately published supplementary verifier bound existing outputs and all
four original mutation controls passed by rejecting their altered records.
The final receipt binds1,213 files. No positive bridge/solver outputs were
regenerated for the repair. [Protocol](PROTOCOL.md), [repair protocol](REPAIR.md)
and [SOURCE.pdf](SOURCE.pdf) preserve the pre-run specifications.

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
