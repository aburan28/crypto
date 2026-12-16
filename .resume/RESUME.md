# Resume: crypto @ opencode/ic-e2e-perf-20261214

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Optimize the index-calculus tooling end to end (owner request, 2026-12-15):
iterate the standing loop in `docs/ic/perf/OPTIMIZATION_PLAN.md` against the
L3 gate — the three frozen `ic workflow` ledger rungs (`k0n31`,
`k0n41-subgroup-wide`, `k0n53-subgroup-wide`) gated by
`scripts/ic_e2e_benchmark.py` against `docs/ic/ci/ic-e2e-reference-v7.json`
— landing one measured hot-path improvement per round with every pinned
counter and every solution identical.

## Rounds landed (all recorded in the plan's §5 log, the session log, the
benchrec record `20261215T1926Z-ic-e2e-perf-loop-20261215`, and PR #8352)

- **Round 0 (measured):** knob screen — `SCAN_VFILTER` +14.3%,
  `WALK_VFILTER` +1.7%, `INV_TABLES` +0.9% instructions when disabled (all
  stay on); `KIC_FILTER_DOUBLE` is host-dependent (this host: `=0` wins
  −25% median cycles; the frozen isolated-Xeon study: doubling wins −10%
  collect) — default stays ON.
- **Round 1 (null):** `KIC_SCAN_LOOKAHEAD` 32→64 — inside the A/A spread
  over 10 paired rounds. Knob stays, default 32.
- **Round 2 (KEEP):** shared partition-disjoint filter in `fold_partitioned`
  (Top layout: each partition owns a contiguous filter-word run; one shared
  buffer, no merge passes). Instructions −1.94% (no arm overlap), minor
  faults −20/−9/−38%, both identity tests pass, gate counters identical.
- **Round 3 (KEEP):** the startup executable hash (46% of a k0n31 run!)
  moved to a worker thread with an mmap'd read-only mapping; the digest is
  pinned identical by two tests. k0n31 process wall 1.082 → 0.968 s median
  (below the baseline's whole spread).
- **Round 4 (KEEP):** the solve loop's per-target `state.json` fsync
  deferred to the stage end; `solutions.json` (the resume-critical record)
  still written per target; resume verified by a crafted mid-solve state.
  k0n31 1.618 → 0.920 s, k0n41 1.768 → 1.356 s (5/5 paired wins each).

Loop status: one null, three keeps; the stop rule (three consecutive
no-keep rounds) has not triggered.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs, THP 2 MiB allocation
  frequently failing; walls are contended-evidence only — instructions,
  minor-fault counts and paired per-round ratios are the decision metrics.
- Binaries: `baseline/ic-77b62e9b1e` (`da147db2…`),
  `candidate/ic-merged-round3` (round-3 arm for round 4), current head
  builds to `target/release/ic` (bin target only, ~1 min on the cached
  lib).

## State

- 2026-12-16T05:10Z: rounds 0–4 recorded, merged with origin/main
  (`3e1594c44e`), PR #8352 body current (draft), all committed and pushed.

## Next steps (pick up here)

1. Round 5 candidates, in rough order of expected value per risk:
   - `solutions.json` write throttling in the solve loop (the remaining
     per-target fsync). Changes the documented per-target resume
     granularity — needs a contract note in the params README and the
     workflow header comment before the change, not after.
   - The collect-unit `state.json` writes (1–6 per run; same deferral
     pattern as round 4, smaller prize).
   - The bigger kernels the n53 profile still ranks: scan admission-loop
     pipelining (overlap `fill_block`/test with the next block's keying),
     build keying (row add / row key / stream push), and
     `IndividualLogSolver::solve_impl` (10.3% — profile its children
     first; it is the descent-walk machinery inlined).
2. Re-run the gate after any change (`scripts/ic_e2e_benchmark.py
   run/check` vs v7); counters must stay identical.
3. When the loop stops: tick the ACTIVE.md line, mark PR #8352 ready
   (`gh pr edit` fails on this repo — use `gh api … -X PATCH --input`),
   enable auto-merge.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component fails here for baseline and candidate alike
  (co-tenant memory pressure; k0n31's row sits at the 0.04 noise floor).
- `cargo test --release --lib koblitz`: 9 failures, all pre-existing or
  load-flaky (one ecbench policy/registry mismatch red on main; eight
  ml_dataset time-budget tests at load 50+).
- `benchrec.py gate`: 161 inherited problems across 552 records.
- Checkpoint pushes blocked (no AWS creds/token on this host).

## Runs in flight

- None.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric or paired wall below the baseline's spread, no regression
  elsewhere (PROTOCOL.md).
- Stop: three consecutive no-keep rounds, or no candidate above noise.
