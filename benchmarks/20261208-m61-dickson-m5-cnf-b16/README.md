# E40 five-column ordinary-CNF B16

The [source-linked result](../../research/m61_dickson_m5_cnf_b16_20261208/RESULTS.md)
and [local PDF copy](RESULTS.pdf) report the separately frozen p8191/B16
ordinary-CNF successor to the selector-SAT G0 study. CaDiCaL returned one
checked planted SAT model. Both CryptoMiniSat rows and the CaDiCaL absent row
timed out at the unchanged 120-second cap without a verdict, so the direct
five-selector circuit is rejected at B16 and no held-field cell is admitted.

The outcome flow is retained as [editable SVG](b16-outcome-flow.svg) and a
[150-dpi PNG](b16-outcome-flow.png). The separate
[run-report PDF](RUN_REPORT.pdf) records the frozen boundary, execution order,
formula shape, exact truth controls, custody and the pre-solver launch incident.

The [successful benchmark record](../records/20261208T0244Z-m61-dickson-m5-cnf-b16.json)
binds 13 raw-count metrics and all 55 current evidence files. Its one
successful `commands` entry is only a post-run `gzip -t` custody check, not the
scientific launcher. The exact top-level scientific invocation, executable and
receipt hashes, limits, solver order and child command records are retained in
the pre-call manifest and evidence tree. The
[earlier invalid record](../records/20261208T0243Z-m61-dickson-m5-cnf-b16.json)
preserves a failed post-run indexing command that used inherited G0 paths; no
formula generator, solver or grader ran during either indexing step.

The original post-call manifest binds 51 pre-compression artifacts, including
two large CaDiCaL traces. Git custody replaces those traces with deterministic
gzip members and an explicit compression receipt; decompression reproduces the
original hashes. Git-only custody was explicitly requested, and every raw
entry remains `uploaded: false`.

Host: shared five-vCPU Intel Xeon Platinum 8573C Cloud machine. Scientific
children used one solver thread and a 2 GiB address-space cap. Wall readings
are diagnostic only. This is a scoped B16 representation result, not an
asymptotic or end-to-end ECDLP claim. `[pcc:unverified]`
