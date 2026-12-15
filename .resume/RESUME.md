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
- **Round 2 (KEEP candidate, pending identity tests):** shared
  partition-disjoint filter in `fold_partitioned` — under Top layout each
  partition owns a contiguous filter-word run, so the build fills one shared
  buffer and skips the 7 sequential merge passes. Commits `f54f6c57a9`
  (+ Send fix, + absolute-index fix; binary `dac3232c…`). Measurements
  (`research/ic_e2e_perf_20261215/round2/`, record
  `20261215T1926Z-ic-e2e-perf-loop-20261215`): instructions 2.6604B →
  2.6092B (−1.94%, no arm overlap), minor faults −20% (n53), −9% (n31),
  −38% (n41); cycles median ratio 0.949 (4/6, noisy); gate: all counters +
  32/32 verification identical on all three rungs; wall-ratio component
  fails on this host exactly as baseline does (co-tenant memory pressure).

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Baseline binary: `research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e`
  (`da147db2…`). Candidate: `candidate/ic-shared-filter` (`dac3232c…`).
- Host: shared Zen 5 container, 8 logical CPUs, THP 2 MiB allocation
  frequently failing (`compact_fail` 21.2M vs `compact_success` 6.4M) —
  huge pages do not take effect here; walls are contended-evidence only,
  instructions/minor-faults are the decision metrics.

## State

- 2026-12-16T00:40Z: round-2 measurements committed and pushed; plan §5 has
  four new rows. Identity tests (`cargo test --release --lib
  the_partitioned_fold_build`, build 3c source) building in background,
  log `/tmp/opencode/ic-test.log`.

## Next steps

1. Identity-test verdict (`/tmp/opencode/ic-test.log`): the two-pass table
   identity and thread-count independence tests must pass. If they do, the
   round is a keep — no further code needed; update the PR #8352 body with
   the round results and mark the loop's status.
2. Re-profile the candidate on n53 (`tools/profile.sh cpu`) to re-rank the
   phases after the merge removal (last profile: build ~26%, scan 22.3%,
   `IndividualLogSolver::solve_impl` 10.3%).
3. Round 3 candidates, in order of the fresh profile: the keying kernels
   (row add / row key / stream push), the scan's admission loop
   (software-pipeline `fill_block` with the next block's rests/keys), or
   `solve_impl`.
4. When the loop stops (three no-keep rounds or no candidate above noise):
   tick the ACTIVE.md line, mark PR #8352 ready, enable auto-merge.

## Runs in flight

- `exp build --name ic-e2e-perf-test -- cargo test --release --lib
  the_partitioned_fold_build` in this worktree, log
  `/tmp/opencode/ic-test.log`.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric below the baseline's spread, no regression elsewhere (PROTOCOL.md).
- Stop: three consecutive no-keep rounds, or no candidate above noise.

## Open questions

- Does the merge removal move the CI host's build as the local instruction
  counts imply? The PR reports the local numbers and says so.
- `solve_impl`'s 10.3%: what is inside it (relation certification vs the
  sparse solve)? Not yet profiled by child.
