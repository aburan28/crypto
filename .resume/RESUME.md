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
(`runs/r9-gate-00`, shipping binary `candidate/ic-merged-round9`, sha256
`c3a7c3e0…`, commit `240c4b90fc`):

| rung | ic_whole (s) | rho_total (s) | crossover ratio | status |
| --- | --- | --- | --- | --- |
| k0n31 | 0.00710 | 0.00493 | 0.694 | **no** — floor 0.04 cleared with margin, crossover misses by ~0.0022 s |
| k0n41 | 0.0302 | 0.7551 | 24.97 | yes |
| k0n53 | 0.2139 | 7.3011 | 34.13 | yes |

So only k0n31 lags: ic_whole must fall from 0.00710 s under ρ 0.00493 s
(~0.0022 s cut; ρ itself is noisy 0.005–0.0065 s across runs). Ladder:
0.08 frozen → 0.25 r6 → 0.45 r7 → 0.59 r8 → 0.69 r9. Round-10 lever sized
from round-9 timing: the first `m_can_decompose` verdict (0.0024–0.0027 s
at one thread, 97% of `collect.collector_con` 0.002686 s) — the second is
already memoized by round 8.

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
- **Round 9 (KEEP, head `240c4b90fc`):** `Pruned` over `Divisor` parents
  skip the parent materialisation — `retain_divisor_orbits_without_materializing`
  rebuilds the restricted base directly from the retained representatives'
  Frobenius x-orbits, reproducing parent metadata exactly as
  `build_frobenius_factor_base_from_divisor` does and finishing with the
  same `finish_factor_base_domain` (byte-identity by construction;
  validated by `direct_restrict_matches_recipe_rebuild` and
  `pruned_specs_round_trip_and_never_raise_expected_trials`). Divisor index
  sort/dedup/range checks, `span_f2` parent-x-set membership and per-x
  orbit-minimum checks preserved; guardrails `ell == 0 || ell > 20`,
  `kc.k != 1`, non-endomorphism fall back to the old path
  (`restrict_to_retained_abscissa_orbits`); non-Divisor parents (e.g.
  `TwoTorsionSaturated`) use the fallback. Paired A/B 5 rounds vs
  round-8 candidate: ic_whole k0n31 ratio 0.713, 4/5 wins; k0n41 0.994 /
  k0n53 0.928 neutral-within-noise (spec is `SubgroupOrbits`, untouched).
  Counters identical, 0 mismatches in 30 runs. Gate `runs/r9-gate-00`
  PASS 3/3 — crossover 0.694 / 24.97 / 34.13.

Loop status: one null, eight keeps; the stop rule (three consecutive
no-keep rounds) has not triggered.

## Spec

- Protocol: `research/ic_e2e_perf_20261215/PROTOCOL.md`.
- Host: shared Zen 5 container, 8 logical CPUs; walls are co-tenant-noisy —
  instructions, minor-fault counts and paired per-round timer ratios are the
  decision metrics (PROTOCOL §10 interleave, ≥5 paired rounds).
- Binaries: `candidate/ic-merged-round9` = shipping
  `target/release/ic` = `c3a7c3e0…` (round-9 Pruned-over-Divisor skip).
  Baseline: `baseline/ic-77b62e9b1e` (`da147db2…`). Hashes in `SHA256SUMS`
  (`sha256sum -c` from the repo root, all eight OK).
- Toolchain: `export
  PATH=$HOME/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin:$PATH`;
  builds via `exp build --name <name> -- cargo build --release --bin ic`
  (~15 s incremental on a quiet host; 91 min under swap pressure).
  Candidate binaries are gitignored; SHA256SUMS + commits are the record.
- A/B harness: `/tmp/opencode/ab_round9.py` (adapt base =
  `candidate/ic-merged-round9` for round 10; rho-off param copies at
  `/tmp/opencode/wall-k0n*-nrho.json`). Gate:
  `RAYON_NUM_THREADS=1 python3 scripts/ic_e2e_benchmark.py run --ic <bin>
  --output runs/<tag> --params <3 files>` then
  `… check --output runs/<tag> --reference docs/ic/ci/ic-e2e-reference-v7.json`.
- PR body source: `/tmp/opencode/pr8352-body.md` (through round 9).
  `gh pr edit` fails on this repo — update with
  `gh api repos/isogeny-labs/crypto/pulls/8352 -X PATCH --input <payload>`;
  lint first with `tools/pcc/pcc.py lint-prose` (2 carried-over findings
  acceptable).

## State

- 2026-12-17T09:25Z: rounds 0–9 recorded and committed; PR #8352 body
  current through round 9, including the pre-existing `probe_budget` red
  report, the ecbench policy/registry mismatch, and the classified
  koblitz_m3 deadline flakes. Worktree clean at `240c4b90fc` — **two
  commits ahead of the remote** (`54c568b41a` docs(resume) + `240c4b90fc`
  round-9); the remote branch is at `e535aa2e51` (round 8). Push pending
  (GitHub had one transient 300 s fetch timeout during round 9; retry).
  Round-9 semantic tests pass (byte-identity of the restricted base);
  `--lib koblitz` reds fully classified as pre-existing + load flakes
  (below).

## Next steps (pick up here)

1. **Push the branch** (`git push origin opencode/ic-e2e-perf-20261214`);
   retry patiently on the flaky network. Then
   **round 10: attack k0n31 for ρ parity (~0.0022 s to cut).** The lever
   is sized: the first `m_can_decompose` verdict (0.0024–0.0027 s at one
   thread, 97% of `collect.collector_con` 0.002686 s; the second is
   already memoized by round 8). Fresh 1-thread timing breakdown of the
   round-9 binary's n31 run first (re-add the `KIC_TIMING` instrumentation
   used in round 8 — session log entry 2026-12-17T05:10Z has the pattern —
   then revert) to confirm the breakdown, then implement one change (e.g.
   cheaper verdict derivation or input sharing across the two collector
   constructions), semantic checks, A/B vs
   `candidate/ic-merged-round9` (5 paired rounds, 0 counter mismatches),
   gate `runs/r10-gate-00`, record (plan §5, session log, benchrec,
   SHA256SUMS), commit + push, update PR body.
2. Repeat while the change is above noise; stop rule = three consecutive
   no-keep rounds.
3. When the loop stops: tick the ACTIVE.md line, mark PR #8352 ready
   (`gh api … -X PATCH`), enable auto-merge; the PR body already reports
   the pre-existing ecbench policy mismatch and the `probe_budget` red.

## Known host conditions (recorded, not this branch's)

- Gate wall-ratio component failed here for baseline and candidate alike
  through round 7 (co-tenant memory pressure); from round 8 it passes on
  this host with clean runs (`runs/r8-gate-00`, `runs/r9-gate-00`).
  Counters + verification pass on every rung every round.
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
- `cargo test --release --lib koblitz`: reds fully classified after
  round 9 — one deterministic ecbench policy/registry mismatch red on main
  (reported on PR #8352) + 14 `ml_dataset::solvers::koblitz_m3::*`
  deadline-family load flakes (zero code dependency on the loop's changes:
  no `FactorBaseSpec`/`koblitz_factor_base_search`/`koblitz_index_calculus`
  reference in `koblitz_m3.rs`; 6 reproduce on the stashed round-8
  baseline, 7 pass recheck, 2 pass 3/3 sequential `--test-threads=1`).
  Recorded on PR #8352, not patched.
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
  needs ic_whole < ρ ≈0.00493 s, i.e. below 0.00710 s at r9; ~0.0022 s
  short, ρ noisy 0.005–0.0065 s across gate runs).
- Stop: three consecutive no-keep rounds, or no candidate above noise.