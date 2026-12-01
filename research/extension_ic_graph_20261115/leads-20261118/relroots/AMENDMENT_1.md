# relroots Amendment 1: PC1 ignores nested timing fields

Written 2026-12-01, before the run whose data this governs. [pcc:unverified]

The first launch stopped at PC1 on t0000. PC1 compared arm A's
`pipeline.summary.json` with run 1's, removing only the top-level
`pipeline_wall_ns_practicality_only`. Two fields differed, and both are
wall-clock timings:

- `pipeline_wall_ns_practicality_only`, which was already excluded;
- `rank_checks[0].native.inner_wall_ns`, a nested timing field.

Every count and phase cost was equal. PC1 was too strict as written, so it
reported a timing difference as a reproduction failure.

**Change.** PC1 now removes every key ending in `wall_ns`, at any depth, before
comparing. Nothing else changes. The IDENTITY gate (A against B) already
removes `rank_checks` and the wall field, and PC0 compares `phases` exactly.

**First launch.** It produced one target, t0000. IDENTITY passed on it before
PC1 stopped the run. Its results were not extracted or analysed, and they are
discarded. The run restarts from an empty scratch directory with the amended
`run.sh`.
