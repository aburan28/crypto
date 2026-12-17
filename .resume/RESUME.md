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
(`runs/r6-gate-01`, shipping binary):

| rung | ic_whole (s) | rho_total (s) | crossover ratio | status |
| --- | --- | --- | --- | --- |
| k0n31 | 0.0199 | 0.0051 | 0.25 | **no** — floor 0.04 cleared, crossover misses |
| k0n41 | 0.0273 | 0.7994 | 29.27 | yes |
| k0n53 | 0.1166 | 7.9430 | 68.12 | yes |

So only k0n31 lags: its crossover numerator (0.0150 s after round 6) must
fall under ρ 0.0051 s — roughly a 4× reduction needed. n31 gate breakdown:
precompute ≈ 0.0133 s (select ≈ 0.004, collect ≈ 0.006, logs ≈ 0.004) +
descent ≈ 0.0066 s.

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

Loop status: one null, five keeps; the stop rule (three consecutive
no-keep rounds) has not triggered.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs; walls are co-tenant-noisy —
  instructions, minor-fault counts and paired per-round timer ratios are the
  decision metrics (PROTOCOL §10 interleave, ≥5 paired rounds).
- Binaries: `candidate/ic-merged-round6` = shipping
  `target/release/ic` = `c758be73…` (includes the resume fix). The A/B
  round-6 binary `fc1fde3a…` is superseded; hashes in `SHA256SUMS`
  history. Baseline: `baseline/ic-77b62e9b1e` (`da147db2…`).
- Toolchain: `export
  PATH=$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH`;
  builds via `exp build --name <name> -- cargo build --release --bin ic`
  (~15–60 s on the cached lib). Candidate binaries are gitignored;
  SHA256SUMS + commits are the record.
- A/B harness: `/tmp/opencode/ab_round6.py` (adapt base =
  `candidate/ic-merged-round6` for round 7; rho-off param copies at
  `/tmp/opencode/wall-k0n*-nrho.json`). Gate:
  `python3 scripts/ic_e2e_benchmark.py run --binary <bin> --output runs/<tag>`
  then `… check --output runs/<tag>` (the `check` subcommand requires
  `--output`).
- PR body source: `/tmp/opencode/pr8352-body-r6.md` (through round 6).
  `gh pr edit` fails on this repo — update with
  `gh api repos/isogeny-labs/crypto/pulls/8352 -X PATCH --input <payload>`.

## State

- 2026-12-17T04:30Z: rounds 0–6 recorded, committed and pushed; PR #8352
  body current through round 6 (draft), including the pre-existing
  `probe_budget` red report and the ρ-parity goal. Worktree clean at
  `4e550bb8c1`.

## Next steps (pick up here)

1. **Round 7: attack k0n31 precompute for ρ parity.** Candidates, in rough
   order of expected value per risk:
   - select-stage candidate scoring (2170 input points, ≈ 0.004 s);
   - collect units (n31 has `units: 2`, seed-independent,
     `collection_aim: None` ⇒ parallelizable without counter change;
     n41/n53 are single-unit with aim on);
   - logs-stage linear algebra (≈ 0.004 s);
   - descent walk (≈ 0.0066 s total, already parallel over targets).
   Profile first (perf is locked out — see Known conditions; use strace +
   the report's stage timers), pick the largest target, implement one
   change, A/B vs `candidate/ic-merged-round6` (5 paired rounds), gate
   `runs/r7-gate-00`, record (plan §5, session log, benchrec,
   SHA256SUMS), commit + push, update PR body.
2. Repeat while the change is above noise; stop rule = three consecutive
   no-keep rounds.
3. When the loop stops: tick the ACTIVE.md line, mark PR #8352 ready
   (`gh api … -X PATCH`), enable auto-merge; the PR body already reports
   the pre-existing ecbench policy mismatch and the `probe_budget` red.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component fails here for baseline and candidate alike
  (co-tenant memory pressure); counters + verification pass.
- `perf record` locked out post-restart (`perf_event_paranoid=4`, no
  password sudo) — profile via strace + report stage timers.
- `scripts/checkpoint.sh push` blocked (no AWS creds/token on this host);
  the branch is pushed to GitHub instead.
- `cargo test --release --bin ic`: 141 pass, 1 fail — pre-existing
  `probe_budget` red (deterministic on main and this branch; reported on
  PR #8352, fix belongs to main), 1 ignored.
- `cargo test --release --lib koblitz`: 9 pre-existing/load-flaky failures
  (one deterministic ecbench policy/registry mismatch red on main —
  reported on PR #8352; eight ml_dataset time-budget flakes at load 50+).
- `benchrec.py gate`: 161 inherited problems across 552 records.
- state.json status variants are `pending`/`complete`/`failed` only.

## Runs in flight

- None.

## Stop and success conditions

- Success per round: gate correctness/counters pass, ≥1 rung's deterministic
  metric or paired wall below the previous head's spread, no regression
  elsewhere (PROTOCOL.md).
- ρ parity: gate crossover `yes` on all three rungs (k0n31 is the laggard;
  needs ic_whole < ρ 0.0051 s).
- Stop: three consecutive no-keep rounds, or no candidate above noise.