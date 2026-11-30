# Post-run replay transport correction

The original prospective suites both completed successfully. The first fresh
O2 `--check small.json` invocation failed before arithmetic with `input too
large`: the reused historical reader caps files at 4 MiB, and the pretty
complete small result exceeds that limit. Its stderr and diagnostic binary
hash are retained. No source, scientific result or frozen manifest is changed.

Qualification therefore invokes the same freshly rebuilt diagnostic suites to
produce new output and compares each file byte for byte against the original.
The native evidence utility losslessly serializes the saved JSON compactly;
it first requires canonical pretty serialization to reproduce the entire
original byte string. Compact corrupted copies fit the original bounded
reader, so `--check` must reject them specifically with `full native replay
differs`, not a parsing/file-size error. The changed small scalar and changed
P192 witness are the original prescribed negative controls. Diagnostic and
transport files are retained with deterministic gzip compression after checks.

The separate native audit verifies complete finite coverage, all recovery
equations, P192 fixture membership, recomputed operation summaries, all CM
pair counts and every incremental journal row. It is a post-run evidence
check, not another scientific measurement or independent arithmetic replay.
`qualify.sh` records pre/post hashes of the diagnostic, audit executable and
audit source. Both native commands retain the original 120-second bounds.
