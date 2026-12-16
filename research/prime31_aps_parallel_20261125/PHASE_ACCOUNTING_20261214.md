# Phase accounting of the V2 equal-core run (descriptive)

Status: derived analysis of the committed V2 records [pcc:unverified]; the
underlying run is [pcc:PCC-20261214-8277e4]. Script:
[phase_accounting.py](phase_accounting.py); saved output
[PHASE_ACCOUNTING_20261214.txt](PHASE_ACCOUNTING_20261214.txt). Read-only; no
new measurement, no solver change. Raw records restored from the artifact
store with `tools/artifacts/artifacts.py pull`.

## Method

Two-term fits `metric = intercept + slope * work` over 240 calls per arm,
work = the native counter (APS: `parallel_s3_pairs_including_speculation`;
rho: `walk_steps`). The intercept estimates per-call fixed overhead (process
spawn, point source, S3 index build, queue setup for APS; lane setup for rho),
the slope the marginal work cost. The full-sample fits are noise-dominated
(shared host, 2-4 ms calls); the robust fits drop the top decile of external
wall. External wall is the cross-arm comparable: both arms time the same
interval (spawn to verified scalar); native cold wall differs by arm by
design.

## Findings

1. **APS wall is fixed-cost dominated.** Robust external-wall fit: intercept
   3.362 ms, slope 10.16 ns per S3 pair, R^2 0.179. At the median call
   (26,496 S3 pairs) the fixed part is ~87% of the 3.855 ms median wall and
   the S3 consumption phase ~7%. The protocol's idealized N-way S3 split
   therefore has little left to win at this size on this host: the phase it
   splits is already small in the parallel run.
2. **rho is also fixed-cost dominated, but lower.** Robust fit: intercept
   2.274 ms, slope 10.28 ns per walk step, R^2 0.186; median work 48,320
   steps, work phase ~18% of the 2.863 ms median wall. The APS-vs-rho loss on
   this panel is therefore mostly a fixed-overhead difference (~1.1 ms per
   call), not an S3-throughput difference.
3. **Speculation is zero.** `parallel_s3_pairs_including_speculation` equals
   the cell-ledger sum on every call; the bounded queue cancels rather than
   speculates.
4. **The queue cancels hard after the witness.** Of 5,760 cells across 240
   calls: 3,898 cancelled_unstarted, 289 cancelled_partial, 1,315 completed,
   258 witness. A witness cell stops at median 3,072 pairs (half a full
   6,144-pair cell).
5. **Exhausted calls pay no time penalty, only a success-rate penalty.** All
   three ran the complete search (147,456 pairs, 384 rows) at 3.8-5.4 ms,
   within the success band. Expected cold wall per verified success is
   ~1.013x the per-call mean for APS; rho is 1.000x.
6. **Per-unit costs** (robust, wall, four cores): APS ~10 ns per S3 pair,
   rho ~10 ns per walk step; CPU-side slopes 18.5 ns/pair and 126.6 ns/step.
   Units are not interchangeable across arms.

## Tuning implications (leads, not results)

- The lever APS fixed overhead is the point source and index build:
  [384,384,16384] = 20,162 labelled points generated serially before queue
  consumption (the runbook's named layout). Overlapping generation with
  consumption, or a smaller/faster source with the same hit probability,
  attacks the ~87% term; the runbook's inverted-pair-index screen (~4x pair
  work) is clearly not the answer now that the work phase is ~7%.
- The 3 exhausted calls suggest the 384-row source misses a relation on
  ~1.25% of targets; a slightly larger source would trade fixed cost for
  success rate — worth one priced experiment only after the fixed-cost work.
- Any tuning run needs its own admission and protocol amendment; nothing
  here re-opens the V2 panel.

## Caveats

Shared host (pkm job + other sessions during the run); full-sample R^2
0.001-0.031, so the robust fits carry the decomposition; native-vs-external
intercept differences per arm reflect interval design, not measurement error;
240 calls per arm is the registered panel size, not a large sample.
