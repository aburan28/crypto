# The APS source phase is the biggest fixed-cost component

Status: measured with an existing mode, no code change; standing
[pcc:unverified]. Underlying run records: [pcc:PCC-20261214-8277e4].
Evidence: [SOURCE_PHASE_EVIDENCE_20261214.json](SOURCE_PHASE_EVIDENCE_20261214.json)
(compact: the four measured fields per case plus summary; the full panel
output with worker reports stayed in scratch). Reproduce with:

```sh
research/prime31_ic_20261115/native/target/release/examples/prime31_aps_one_relation \
  --parallel-row-panel 4 \
  < research/prime31_aps_parallel_20261125/heldout_v2_public_targets.json
```

`--parallel-row-panel` runs `parallel_row_case`, which times the exact V2
source path (`source_walk_profile_jac_joint`, profile `[384,384,16384]`,
joint mode) as `source_ns`, then the static parallel algebraic phase as
`parallel_worker_wall_ns`, with a serial parity traversal between them
(unmeasured, development-only). The example's fixed SEED is used, not the
per-case manifest APS seeds; the source walk structure is seed-independent.

## Result (48 V2 targets, 4 workers, shared unisolated host)

- Source phase: median **1.093 ms** (min 0.802, max 1.675).
- Parallel algebraic phase: median **1.255 ms** (min 0.310; the 33.8 ms max
  is a contention outlier).
- Source share of the measured total: **45.5%**.

Cross-references with the [phase accounting](PHASE_ACCOUNTING_20261214.md):

- The V2 queued-path native cold wall median is 1.82 ms; the source phase
  alone is ~60% of it, and about equal to rho's entire native solve
  (1.05 ms median).
- Process startup is ~1.8-2.0 ms for both arms (external minus native) and
  is not fixable inside the cold-call protocol.
- The equal-core gap to close is ~0.77-1.0 ms. Overlapping source generation
  with consumption has a ceiling of min(source, consumption) ≈ 1.0 ms —
  enough for parity in principle.

## Why the runbook's streaming screen does not close it by itself

The runbook screened unconditional pair-index inversion for the third
partition: 7,077,888 pairs over the 48 development calls, 3.9-4.1x the
observed pair work. At the work-phase slope (10.16 ns/pair wall, four
cores), 4x the median queued work (26,496 pairs) adds ~1.2 ms — the
inverted index costs about what the overlap saves. Naive streaming is a
wash; the levers that remain are:

1. **Conditional or lazy inversion**: prepare the inverted index only for
   partitions actually queued before consumption starts, or extend the
   lookup incrementally, so the pair-work premium scales with actual demand
   instead of the full source.
2. **Cheaper source generation**: 20,162 points cost 1.093 ms (~54 ns per
   point). A smaller source trades fixed cost against hit probability; the
   three exhausted calls (3/240) show the success margin is thin, so this
   needs the partition-size sweep priced before any admission.
3. **Both**: a smaller source plus incremental inversion changes the
   balance of the two premiums together.

## Caveats

Shared host without isolation during the panel run (the pkm job was
active); medians are the robust statistic and the source phase is
single-threaded scalar work, but the parallel-phase spread is wider than in
the admitted V2 run. The static parallel path is measured, not the queued
path V2 used; they share `prepare_parallel_s3` and the worker query logic,
but the queued path's channel/cell machinery is not in these numbers. This
is a descriptive measurement, not a performance claim and not an admission;
any tuning run needs its own protocol amendment and admission.
