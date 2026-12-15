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

Round 1 (in flight): the scan's filter-test prefetch distance. The n53
profile (`research/ic_e2e_perf_20261215/profile/n53-ic-00`) puts 88% of
`witnesses_fast_scan`'s self time on the vfilter admission loop's random
`present[fwords[within]]` load, with `LOOKAHEAD=32` iterations of prefetch
lead; at the rung's 16.8 MB filter (doubled) the lead may be too short to
cover a miss under co-tenant pressure. `KIC_SCAN_LOOKAHEAD` (new knob,
default 32, range 8..=4096) makes the distance measurable: screen
32/64/128/256/512, keep the winner only if it beats the 32 A/A floor with
identical counters. Prefetch distance is work-neutral, so a win transfers
to the quiet CI host, unlike the filter width (host-dependent, see below).

Round 2 candidate: the build's page-fault footprint — `fold_partitioned`
gives every fill run its own full-size filter copy (8 × 16.8 MB at n53);
a run-count budget tied to filter size would cut kernel time on pressured
hosts. No microbench exists; measure via full rungs with page-fault events.

Recorded host-dependence: `KIC_FILTER_DOUBLE` — the 2026-11-15 study
(`research/ic_tool_program/explorations/filter-double-20261115/ab/`,
isolated Xeon 4c) found doubling wins collect −10%; on this shared Zen 5
host 6 paired rounds find `KIC_FILTER_DOUBLE=0` at 0.64–0.82× default
cycles (median 0.75), collect −60%, build −66%, counter-identical. Default
stays ON (the gate's CI host class matches the study's); knob documented.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Baseline binary: `research/ic_e2e_perf_20261215/baseline/ic-77b62e9b1e`
  (SHA-256 `da147db2…74ac82`), built from `origin/main` `77b62e9b1e`.
- Candidate binary: `target/release/ic` after build 3 (the LOOKAHEAD knob
  with the `non_snake_case` warnings fixed; build 2 produced the same
  code with warnings and is what the screen below runs on).
- Benchrec record: `benchmarks/records/20261215T1926Z-ic-e2e-perf-loop-20261215.json`.

## State

- 2026-12-15T21:40Z: knob screen done (21 runs, recorded), filter-double
  host-dependence recorded, LOOKAHEAD knob added to
  `src/cryptanalysis/koblitz_index_calculus.rs` (3 sites), session log and
  commits pushed. Build 2 (knob, with warnings) finishing; build 3
  (warning fix) must follow before the gate run.
- Nothing kept or reverted yet; no code change has passed the gate.

## Next steps

1. When build 2 finishes (`/tmp/opencode/ic-build2.log`, binary
   `target/release/ic`): run `/tmp/opencode/ab_lookahead.sh` (3 rounds ×
   5 values, n53, rho off, perf stat) and analyze paired cycles.
2. If a value beats 32 beyond the A/A spread: keep it; set the new
   constant/default; else revert to 32 (the knob may stay, documented).
3. Build 3 (`exp build --name ic-e2e-perf-build3 -- cargo build --release
   --bin ic`), then the full gate: `scripts/ic_e2e_benchmark.py run/check`
   against v7 for all three rungs (counters must be identical; the wall
   ratio fails on this host regardless — recorded, not this change's).
4. `cargo test --release --lib koblitz` for the touched module; clippy on
   the touched file.
5. Round 2: build page-fault footprint (filter run budget), same loop.
6. Record each round in `docs/ic/perf/OPTIMIZATION_PLAN.md` §5, the
   session log, and PR #8352; mark the PR ready when the loop stops.

## Runs in flight

- Build 2: `exp build --name ic-e2e-perf-build2 -- cargo build --release
  --bin ic` in this worktree, log `/tmp/opencode/ic-build2.log`
  (crypto_lib codegen under load ≈ 50–110; started 2026-12-15T19:30Z).

## Stop and success conditions

- Success per round: gate passes (counters + verification), ≥1 rung median
  e2e wall or user cycles below the baseline's spread, no other rung
  regressed beyond its spread (PROTOCOL.md).
- Stop: three consecutive no-keep rounds, or no candidate above noise.

## Open questions

- Does the LOOKAHEAD win survive a quiet-window rerun (co-tenant bursts
  move walls; cycles are the decision metric)?
- Is the build run-count budget worth a round, or is the build's user-time
  share (26% at n53) better spent on the keying kernels themselves?
