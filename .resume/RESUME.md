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

## Rounds so far

- **Round 0 (measured, recorded):** knob screen — the three November
  features earn their keep (`SCAN_VFILTER` +14.3% off, `WALK_VFILTER` +1.7%,
  `INV_TABLES` +0.9% instructions when disabled); `KIC_FILTER_DOUBLE` is
  host-dependent (this shared host: `=0` wins −25% median cycles; the frozen
  2026-11-15 isolated-Xeon study: doubling wins −10% collect) — default
  stays ON, knob documented. `research/ic_e2e_perf_20261215/knob_screen/`.
- **Round 1 (null, recorded):** `KIC_SCAN_LOOKAHEAD` 32→64 — 10 paired
  rounds, cycles median ratio 0.984, L1-d misses 1.016, inside A/A spread.
  Not kept; knob stays (default 32 = old constant).
- **Round 2 (KEEP, verified):** shared partition-disjoint filter in
  `fold_partitioned`. Both identity tests pass (`the_partitioned_fold_build_*`);
  gate: all counters + 32/32 verification identical on all three rungs;
  instructions −1.94% (no arm overlap), minor faults −20/−9/−38%, cycles
  median ratio 0.949 (noisy). The 9 failures in the broader koblitz suite
  are pre-existing on main (ecbench policy mismatch, byte-identical files)
  or load-flaky (ml_dataset time budgets at load 50–110) — none from this
  change; all `koblitz_index_calculus` tests pass.
- Branch merged `origin/main` (150 commits; no source-file overlap — every
  measurement stands on the merged tree). Merge `3e1594c44e`.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Baseline binary: `baseline/ic-77b62e9b1e` (`da147db2…`). Round-2
  candidate: `candidate/ic-shared-filter` (`dac3232c…`, pre-merge build of
  the same code; the merged tree rebuilds to a new binary).
- Host: shared Zen 5 container, 8 logical CPUs, THP 2 MiB allocation
  frequently failing; walls are contended-evidence only, instructions and
  minor-fault counts are the decision metrics.

## State

- 2026-12-16T02:20Z: merge pushed; build 4 (merged tree) running
  (`/tmp/opencode/ic-build4.log`).

## Next steps

1. Build 4 completion → copy to `candidate/ic-shared-filter-merged`,
   record SHA-256, gate smoke (all three rungs, counters identical).
2. Re-profile the merged candidate on n53 (`tools/profile.sh cpu`) to
   re-rank phases after the merge removal; pick round 3.
3. Round 3 candidates: scan admission-loop pipelining (overlap `fill_block`
   / test loop with the next block's keying), the build's keying kernels
   (row add / row key / stream push), or `IndividualLogSolver::solve_impl`
   (10.3% — profile its children first).
4. Report the pre-existing ecbench policy mismatch on PR #8352 with the
   evidence above.
5. When the loop stops (three no-keep rounds or no candidate above noise):
   tick the ACTIVE.md line, mark PR #8352 ready, enable auto-merge.

## Runs in flight

- `exp build --name ic-e2e-perf-build4 -- cargo build --release --bin ic`,
  log `/tmp/opencode/ic-build4.log`.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric below the baseline's spread, no regression elsewhere (PROTOCOL.md).
- Stop: three consecutive no-keep rounds, or no candidate above noise.

## Open questions

- Does the merge removal move the CI host's build as the local instruction
  counts imply? The PR reports local numbers and says so.
- Round-3 target choice waits on the merged candidate's fresh profile.
