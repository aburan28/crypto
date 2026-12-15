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

## Lead / hypothesis

Lead: the plan's own 2026-09-30 profile of the n=53 rung (v6 counters)
ranks the remaining costs — collection scan 68% of instructions
(`add_many_lazy` 48% incl. `batch_inv` 28%; Frobenius canonicalisation 24%;
admitted-key lookup <2%), descent 19%, pair table 4.6%, setup ≈4% — and
lists relation yield per trial, the batch inversion and the canonical key
as the next targets, with E.1 (descent) and E.2 (selection/table build) as
the end-to-end candidates.

Hypothesis: on current `origin/main` (`77b62e9b1e`) the phase split of the
three rungs is still dominated by the collection scan and the descent walk,
so a fresh `perf` profile on this host names at least one kernel whose
constant factor can be cut without moving a counter. A profile that finds
nothing above noise is a valid recorded outcome.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md` (written before any
  timed run; A/A, interleaved A/B, contention recording, acceptance and
  stop conditions).
- Harness: `scripts/ic_e2e_benchmark.py run/check` + `ic workflow --params
  … --dir …` per rung; profiling with `tools/profile.sh cpu`.
- Baseline binary: release `ic` from `77b62e9b1e`, kept under
  `research/ic_e2e_perf_20261215/baseline/` (gitignored target path; the
  binary hash is in each run manifest).

## State

- 2026-12-15T06:10Z: worktree, branch, conductor check, ACTIVE line,
  draft PR #8352, KB review, session-log setup entry all done. Release
  build of `ic` started via `exp build --name ic-e2e-perf-build
  -- cargo build --release --bin ic`, log `/tmp/opencode/ic-build.log`.
- Nothing timed yet. No code changed yet.

## Next steps

1. Wait for the build; verify `cargo build --release --bin ic` finished
   without errors (log tail, binary at `target/release/ic`).
2. Copy the baseline binary to
   `research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e` and record its
   SHA-256.
3. Run all three rungs once (`ic_e2e_benchmark.py run --output
   research/ic_e2e_perf_20261215/runs/base-00`), `check` against v7, and
   record the per-rung phase walls.
4. A/A: five more baseline runs; compute the per-rung spread.
5. Profile: `tools/profile.sh cpu` on the n=53 rung (heaviest), then the
   n=41 rung; rank phases; pick the first candidate.
6. Round 1: one change, rebuild, gate, interleaved A/B, keep-or-revert;
   record in `docs/ic/perf/OPTIMIZATION_PLAN.md` §5 + session log + PR.

## Runs in flight

- `exp build --name ic-e2e-perf-build -- cargo build --release --bin ic`
  in this worktree (started 2026-12-15T06:12Z, log
  `/tmp/opencode/ic-build.log`; queued behind other sessions' cargo
  package-cache locks at start). Collect: `tail /tmp/opencode/ic-build.log`,
  binary `target/release/ic`.

## Stop and success conditions

- Success per round: gate passes against v7, ≥1 rung median e2e wall below
  the baseline A/A floor, no other rung regressed beyond its spread
  (PROTOCOL.md "Acceptance and stop conditions").
- Stop: three consecutive no-keep rounds, or no candidate above noise.
  A profile finding "nothing to do" is recorded as the outcome.

## Open questions

- None beyond the profile itself; the rungs and the gate are frozen.
