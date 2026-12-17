# Resume: crypto @ opencode/ic-e2e-perf-20261214

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Optimize the index-calculus tooling end to end (owner request, 2026-12-15),
iterating the standing loop in `docs/ic/perf/OPTIMIZATION_PLAN.md` against
the L3 gate — the three frozen `ic workflow` ledger rungs (`k0n31`,
`k0n41-subgroup-wide`, `k0n53-subgroup-wide`) gated by
`scripts/ic_e2e_benchmark.py` against `docs/ic/ci/ic-e2e-reference-v7.json`
— landing one measured hot-path improvement per round with every pinned
counter and every solution identical.

**Owner directive, 2026-12-16: keep iterating and get the gate to ρ parity
on all three rungs.** Parity is defined by the gate's own crossover metric
(`wall_of`, `scripts/ic_e2e_benchmark.py` line ~172):
`precompute + pair_table + descent < rho_total`. Current gate state
(`runs/r8-gate-00`, shipping binary `candidate/ic-merged-round8`, sha256
`d85e8b00…`, commit `e535aa2e51`):

| rung | ic_whole (s) | rho_total (s) | crossover ratio | status |
| --- | --- | --- | --- | --- |
| k0n31 | 0.00812 | 0.00475 | 0.59 | **no** — floor 0.04 cleared with margin, crossover misses by ~1.7× |
| k0n41 | 0.0323 | 0.8206 | 25.43 | yes |
| k0n53 | 0.2470 | 8.0046 | 32.41 | yes |

So only k0n31 lags: ic_whole must fall from 0.00812 s under ρ 0.00475 s
(~0.0034 s cut). r8 gate breakdown at `RAYON_NUM_THREADS=1`: precompute
0.00674 s (select 0.00265 + collect 0.00307 + logs 0.00119) + descent
0.00138 s. Round-8 timing-run levers: `select.materialize` ≈ 0.0018 s;
the collect remainder beyond pair-table build (0.00054 s) + relation units
(0.00057 s) is ~0.002 s unaccounted — re-instrument to see it.

## Rounds landed (all recorded in plan §5, the session log, the benchrec
record `20261215T1926Z-ic-e2e-perf-loop-20261215`, and PR #8352)

- **Round 0 (measured):** knob screen — `SCAN_VFILTER` +14.3%,
  `WALK_VFILTER` +1.7%, `INV_TABLES` +0.9% instructions when disabled (all
  stay on); `KIC_FILTER_DOUBLE` host-dependent, default stays ON.
- **Round 1 (null):** `KIC_SCAN_LOOKAHEAD` 32→64 inside A/A spread.
- **Round 2 (KEEP):** shared partition-disjoint filter in `fold_partitioned`.
  Instructions −1.94%, minor faults −20/−9/−38%.
- **Round 3 (KEEP):** startup executable hash (46% of a k0n31 run) moved to
  a worker thread with mmap'd read-only mapping; digest pinned by tests.
  k0n31 process wall 1.082 → 0.968 s.
- **Round 4 (KEEP):** solve-loop per-target `state.json` fsync deferred to
  stage end. k0n31 1.618 → 0.920 s, k0n41 1.768 → 1.356 s (5/5 paired).
- **Round 5 (KEEP):** `write_atomic_no_fsync` for the three artifacts a
  resumed run re-derives behind an `exists()` guard; `state.json`,
  per-target `solutions.json` and the final report kept their fsync.
- **Round 6 (KEEP, head `4e550bb8c1`):** `state.json` also renames without
  fsync (all 9 write sites; helper doc comment records the self-healing
  rationale). `targeted_tail`, per-target `solutions.json`, final report
  keep fsync. Crossover numerators −83 %/−88 %/−65 % (n31/n41/n53),
  15/15 paired timer wins, no overlap. Ride-along fix (`e191894fb6`):
  `state.solved_targets` seeded from the verified per-target record at
  solve-stage start — a pre-existing resume defect (a resumed run with
  state.json deleted reported "32 of 32 targets unsolved" while holding
  the solutions); fresh runs field-identical.
- Resume contract verified empirically on the shipping binary, three
  combinations (state deleted + artifacts present; stale state with solve
  `pending`; everything deleted ⇒ full re-run): all complete 32/32.

- **Round 7 (KEEP, head `dbc3a9532c`):** workflow rayon pool capped at
  `min(available_parallelism, 8)` unless `RAYON_NUM_THREADS` is set
  explicitly. Per-target descent wall k0n31 0.000205 → 0.0000294 s at
  1 thread; scheduling-invariant work, only priced walls move. ic_whole
  k0n31 paired ratio 0.648× (5/5). Gate `runs/r7-gate-01`: crossover
  0.45 / 33.04 / 66.60.
- **Round 8 (KEEP, head `e535aa2e51`):** the `m_can_decompose` verdict is
  memoized in `FrobeniusFactorBase.derived` — a `OnceLock<(u64,
  Arc<bool>)>` cell keyed by `classes_fingerprint(kc)·A ^ m·B`, filled via
  `derived_or_build` (key mismatch rebuilds without overwriting). The logs
  extension's second collector construction no longer re-walks the sumset
  layer (kic_timing: 0.000704 s of the 0.000741 s construction, ~97%).
  Paired A/B 5 rounds vs round-7 candidate: ic_whole k0n31 ratio 0.474,
  5/5 wins; k0n41 0.949, k0n53 1.074 (noise-dominated). Counters
  identical, 0 mismatches in 30 runs. Gate `runs/r8-gate-00` PASS 3/3 —
  wall-ratio component passed on this host for the first time in the loop;
  crossover 0.59 / 25.43 / 32.41.

Loop status: one null, seven keeps; the stop rule (three consecutive
no-keep rounds) has not triggered.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs; walls are co-tenant-noisy —
  instructions, minor-fault counts and paired per-round timer ratios are the
  decision metrics (PROTOCOL §10 interleave, ≥5 paired rounds).
- Binaries: `candidate/ic-merged-round8` = shipping
  `target/release/ic` = `d85e8b00…` (round-8 memoization). Baseline:
  `baseline/ic-77b62e9b1e` (`da147db2…`). Hashes in `SHA256SUMS`
  (`sha256sum -c` from the repo root, all seven OK).
- Toolchain: `export
  PATH=$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH`;
  builds via `exp build --name <name> -- cargo build --release --bin ic`
  (~15 s incremental on a quiet host; 91 min under swap pressure).
  Candidate binaries are gitignored; SHA256SUMS + commits are the record.
- A/B harness: `/tmp/opencode/ab_round8.py` (adapt base =
  `candidate/ic-merged-round8` for round 9; rho-off param copies at
  `/tmp/opencode/wall-k0n*-nrho.json`). Gate:
  `RAYON_NUM_THREADS=1 python3 scripts/ic_e2e_benchmark.py run --ic <bin>
  --output runs/<tag> --params <3 files>` then
  `… check --output runs/<tag> --reference docs/ic/ci/ic-e2e-reference-v7.json`.
- PR body source: `/tmp/opencode/pr8352-body-r8.md` (through round 8).
  `gh pr edit` fails on this repo — update with
  `gh api repos/isogeny-labs/crypto/pulls/8352 -X PATCH --input <payload>`;
  lint first with `tools/pcc/pcc.py lint-prose` (2 carried-over findings
  acceptable).

## State

- 2026-12-17T07:05Z: rounds 0–8 recorded, committed and pushed; PR #8352
  body current through round 8, including the pre-existing `probe_budget`
  red report and the ρ-parity goal. Worktree clean at `e535aa2e51`.
  Round-8 lib tests 218/218 pass; bin-test baseline 141 pass / 1
  pre-existing `probe_budget` fail / 1 ignored.

## Next steps (pick up here)

1. **Round 9: attack k0n31 for ρ parity (~0.0034 s to cut).** Fresh
   1-thread timing breakdown of the round-8 binary's n31 run first
   (re-add the `KIC_TIMING` instrumentation used in round 8 — session log
   entry 2026-12-17T05:10Z has the pattern — then revert). Known levers:
   `select.materialize` ≈ 0.0018 s; the collect remainder beyond
   pair-table build (0.00054 s) + relation units (0.00057 s) is ~0.002 s
   unaccounted; logs linear algebra is now small (0.00015 s). Pick the
   largest target, implement one change, A/B vs
   `candidate/ic-merged-round8` (5 paired rounds), gate `runs/r9-gate-00`,
   record (plan §5, session log, benchrec, SHA256SUMS), commit + push,
   update PR body.
2. Repeat while the change is above noise; stop rule = three consecutive
   no-keep rounds.
3. When the loop stops: tick the ACTIVE.md line, mark PR #8352 ready
   (`gh api … -X PATCH`), enable auto-merge; the PR body already reports
   the pre-existing ecbench policy mismatch and the `probe_budget` red.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component failed here for baseline and candidate alike
  through round 7 (co-tenant memory pressure); from round 8 it passes on
  this host with clean runs (`runs/r8-gate-00`). Counters + verification
  pass on every rung every round.
- `perf record` locked out post-restart (`perf_event_paranoid=4`, no
  password sudo) — profile via temporary `KIC_TIMING` instrumentation +
  report stage timers.
- Host swap saturated (88–224 KB free of 75 GB): absolute stage timers
  inflate ~6× vs a quiet host; only paired same-window ratios are
  decision-grade.
- `scripts/checkpoint.sh push` blocked (no AWS creds/token on this host);
  the branch is pushed to GitHub instead.
- `cargo test --release --bin ic`: 141 pass, 1 fail — pre-existing
  `probe_budget` red (deterministic on main and this branch; reported on
  PR #8352, fix belongs to main), 1 ignored.
- `cargo test --release --lib koblitz`: 9 pre-existing/load-flaky failures
  (one deterministic ecbench policy/registry mismatch red on main —
  reported on PR #8352; eight ml_dataset time-budget flakes at load 50+).
- `benchrec.py gate`: 163 inherited problems across 553 records (the loop
  record itself stays open until the loop stops).
- state.json status variants are `pending`/`complete`/`failed` only.

## Runs in flight

- None.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric or paired wall below the previous head's spread, no regression
  elsewhere (PROTOCOL.md).
- ρ parity: gate crossover `yes` on all three rungs (k0n31 is the laggard;
  needs ic_whole < ρ 0.00475 s, i.e. below 0.00812 s at r8).
- Stop: three consecutive no-keep rounds, or no candidate above noise.