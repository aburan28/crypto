# Resume: crypto @ opencode/aps-scale-56-64-20261217

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Extend the Amadori (APS) single-relation technique for prime-field ECDLP so it
is usable at scale (owner request, 2026-12-17). Goal 3 of the ledger
(`docs/ACTIVE.md` line 72): scale extension of the merged hybrid/join/native
single-relation solver. **Outcome so far: the 56-bit panel completed, K-B
fired and the 56-bit frontier is declared** — 60-bit (128.9 GB projection vs
the 42.95 GB `experiments.slice` cap) and 64-bit (≈ 516 GB) hybrid/join are
blocked pending a space-reduced/streaming table implementation (separate
future goal). PR **#8537** (draft, branch
`opencode/aps-scale-56-64-20261217`, worktree
`/home/adamburan/work/wt-goal3-scale-20261217`).

## Lead / hypothesis

The hybrid/join pair-table memory scales as s²/4 insertions (s ≈ (3r)^{1/4},
doubling every 4 bits). The two-point empirical fit RSS(s) = F + B·s²/4 through
the 48-bit calibration (s = 5,392; peak 2.03 GB, bit-identical rerun of the
merged `rh-20261216` A3-48 rep0) and the 52-bit probe (s = 10,784; peak 8.08 GB)
gives **B = 277.5 B/entry, F ≈ 9.1 MiB**. The 56-bit panel measured peak RSS
32.26 / 32.19 / 32.26 GB per replicate — inside the frozen [26, 40] GB sanity
band and within 0.25% of the 32.25 GB projection. The fit holds; the frontier
is memory-bound, not model-bound.

## Spec

`research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-SCALE-PROTOCOL.md`
— frozen protocol (commit `778edf60eb`) + amendment 1 (commit `8c9b150955`,
driver reality) + amendment 2 (commit `e1a04a7642`, K-D recomputation: measured
memory model, fitted B/F, gate outcome, 60-bit blocked declaration, record-
storage scheme). Frozen rules: preserve frozen text (declare deviations, don't
rewrite); no PCC/leaderboard/speed claims without repo gates; every number
`[pcc:unverified]`; no deployed-curve attack; no M31 evidence; inventory
signature is a seal, not custody.

## State

- **Goal 1+2 merged** (PRs #8406, #8511, #8512, #8534): native solver
  12/12 cells + 9/9 rungs; receipts + hybrid enumeration; episode
  `E-9b6989a0492b`. Goal 3 step 1 (independent replay of the merged 36-record
  `runs/rh-20261216` panel) PASSED earlier (job `g3-replay-20261217`).
- **52-bit probe + 48-bit calibration COMPLETE** (`runs/scale-20261217/probe/`
  + `probe48/`; probe records committed as `.xz`, calibration loose; both
  replay tests PASS).
- **56-bit panel COMPLETE** (durable job `g3-scale-20261217`, exited 0, "PANEL
  DONE" 2026-12-17T22:18:32Z, 6 h 47 m; rep0 15:31:33→17:32:39Z, rep1
  17:32:39→19:07:17Z, rep2 19:07:17→22:18:32Z — all exit 0 under the 6 h cap):
  9 arm records + seals + `run-summary.json` in `runs/scale-20261217/panel/rep{0,1,2}/`
  (fixture A3-56, p = 72057594037927931, r = 72057594202405003, s = 21,564).
  Hybrid found=true all reps (14/8/22 attempts); join found=true all reps;
  native censored all reps. Per-attempt hybrid 7.8470 s constant (P2 holds).
  Peak RSS (`time -v`, KiB): 31,499,216 / 31,438,664 / 31,502,592.
- **K-rule evaluation DONE**: F1 holds; K-A does not fire; **K-B fires → the
  56-bit frontier is declared** (60-bit gate closed; 64-bit hard-blocked).
  Band check PASSES (within 0.25% of projection). Join-vs-hybrid parity ≤ 1.6 µs
  (descriptive).
- **Run report + visual record**: `runs/scale-20261217/RUN_REPORT.md` (§6 replay
  subsection is the only `*(pending)*`), `RUN_VISUAL.svg`, `RUN_VISUAL.png`
  (2344×1219, true 150 dpi, `make_run_visuals.py`), `RUN_REPORT.pdf` (report +
  graph via `render_report.py` glue; precedent `runs/run_20261214/`).
- **Benchmarks entry + bench record**: `benchmarks/20261217-aps-scale-56bit-panel/`
  (byte-identical copies of the report PDF, graph SVG and PNG; entry README) +
  paragraph in `benchmarks/README.md` above the h124 entry (newest first,
  "outside admitted performance results", `[pcc:unverified]`). Bench record
  `benchmarks/records/20261218T0137Z-aps-scale-56bit-panel.json` CLOSED
  measured (three per-replicate invocations pinned from the durable-job log;
  4 metrics; 6 raw files with `uploaded: false` — no S3 creds, declared
  deviation; progress report regenerated; `benchrec.py gate` shows 0 problems
  for this record — the 161 inherited failures are pre-existing Dec-record
  debt, reported in the PR).
- **Record compression**: all 9 panel records (~231 MB loose each) → ~45.7 MB
  `.xz` blobs (≈ 5.05×), verified against `RECORDS.sha256` by decompression +
  sha256; staged in `/tmp/opencode/g3/xz-staging/` OUTSIDE the rep dirs for
  the whole replay phase (see Errors in the session log). **All 9 verified and
  staged** (rep2 watcher `xz-stage-rep2.sh` finished rc=0 at 2026-12-18T01:43:46Z);
  rep dirs confirmed clean of `.xz`, loose records in place for replay.
- **Checkpoint**: S3 unavailable on this box (no AWS creds). Git transport:
  `CHECKPOINT_TRANSPORT=git /home/adamburan/work/wt-ecdlp-l12-20261215/scripts/checkpoint.sh
  push` (+ `gate`). Latest pushed: `20261217T155104Z-1f79f5ffa579` (pre-panel);
  push a fresh one with the final commit.
- **Git**: branch merged `origin/main` twice (`3dc06f5589` = 8b1d69dc82 PR
  #8566; then d8da0beeac PR #8570, clean). Merge commits are local, NOT
  pushed. Uncommitted: session-log entry (appended, newest-first), ACTIVE.md
  G3 line (updated to completed-with-frontier, still `[ ]` until PR merge),
  this RESUME.md, plus all untracked run/benchmarks/record files listed in
  "Next steps".

## Next steps

1. ~~Confirm rep2 compression~~ DONE 2026-12-18T01:47Z: all 9 blobs verified
   against their reps' `RECORDS.sha256` and staged in
   `/tmp/opencode/g3/xz-staging/`; rep dirs clean of `.xz` (loose `.json`
   records in place for the replay phase).
2. **Replay phase** (durable job `g3-replay-panel-20261217`, started
   2026-12-18T01:08:52Z; script `/tmp/opencode/g3/replay-panel.sh`; logs
   `/tmp/opencode/g3/replay-panel.log` + per-dir `replay-rep{0,1,2}.log` +
   `replay-hydrate-test.log`): replays `panel/rep0` → `rep1` → `rep2` →
   `/tmp/opencode/g3/hydrate-test/` (hydrated `.xz` form of rep0) sequentially,
   stop-on-failure. Each dir must end `INVENTORY.json: OK` + `RESULT: PASS
   (3 verified, 0 skipped, 0 failed)`. Check at check-in cadence
   (`exp status g3-replay-panel-20261217`), no polling. If a dir FAILS,
   diagnose before rerunning. After all four PASS: fill RUN_REPORT.md §6.
3. **Final commit** (after replay passes): move the 9 `.xz` blobs from staging
   back into the rep dirs, DELETE the loose `.json` arm records (keep seals,
   `RECORDS.sha256`, `INVENTORY.json`, `inventory.key`, `run-summary.json`),
   add the 3 `panel-rep{N}-rss-time-v.txt` logs, `RUN_REPORT.md` + `.pdf` +
   `.svg` + `.png` + `make_run_visuals.py`, `benchmarks/20261217-aps-scale-56bit-panel/`
   + `benchmarks/README.md` + `benchmarks/records/20261218T0137Z-*.json` +
   `benchmarks/progress/` regeneration, session log, ACTIVE.md, RESUME.md.
   Do NOT commit the probe/ loose `.json` originals (amendment 2 §5). No Rust
   files touched → no rustfmt obligation; the pre-push hook is the PCC
   research gate (`.githooks/pre-push` → `tools/prepush_research_gate.py`).
   Push branch + fresh checkpoint + gate.
4. **PR #8537**: update body with panel results + K-B frontier declaration +
   replay results + benchmarks entry + declared deviations (lint via
   `python3 tools/pcc/pcc.py lint-prose --stdin`, then
   `gh api repos/isogeny-labs/crypto/pulls/8537 -X PATCH -F body=@<file>`);
   add `large-file-ok` label via REST (`gh pr edit --add-label` fails on the
   Projects-classic deprecation error); mark ready;
   `gh pr merge 8537 --auto --merge`.
5. **After merge**: record the episode (`tools/autonomy_report.py add-episode`
   + one `add-intervention` per human message after the first prompt, classed
   by the rules in `benchmarks/agent-autonomy/README.md`); then G3.3 (PCC
   promotion — the APS solver needs a coordinate-only evaluator before any
   `PCC-*` id) and optional G3.4 (corpus-pin refresh; pre-existing red on
   main — report, don't patch).

## Runs in flight

- **Replay phase**: durable job `g3-replay-panel-20261217` (active; rep0 pair-
  table rebuild in progress at the time of writing, RSS ~16.7 GB; hours ETA —
  pair-table rebuild dominates, ~17.5 GB RSS per record). Collect: per-dir logs
  above; expect 4 × `RESULT: PASS (3 verified, 0 skipped, 0 failed)`.
- ~~rep2 xz + staging~~ COMPLETE 2026-12-18T01:43:46Z (all 9 blobs verified +
  staged; watcher rc=0).
- Panel job `g3-scale-20261217`: exited 0 (complete). Calibration/probe/replay
  jobs: all finished earlier.

## Stop and success conditions

- **Stop**: if a replay dir FAILS, diagnose before rerunning (do not blindly
  rerun); if any `.xz` verification fails, rebuild it with `xz -9 -k` and
  re-verify. If a job OOMs: reduce footprint, never raise caps (ask the user
  before changing limits).
- **Success**: all 4 replay dirs PASS; RUN_REPORT.md §6 filled; final commit
  pushed with checkpoint; PR #8537 ready + auto-merge + merged; episode
  recorded; ACTIVE.md line ticked at closeout.
- 60-bit and 64-bit hybrid/join are **blocked** pending a space-reduced /
  streaming table implementation (separate future goal) — not a cap raise.

## Constraints (frozen, carry forward)

- No new smaller-field trials for M31; preserve old schedules/seed manifest
  (blob `028c3a55d2b5241a80a81c6351d89923fd837400`); no new comparison claims
  until receipt gaps close; preserve frozen protocol text (declare deviations,
  don't rewrite).
- Every touched file rustfmt-clean; draft PR first, auto-merge when ready
  (`gh pr merge <n> --auto --merge`); direct pushes to main declined.
- Session-log entry appended after every finished piece (fetch origin/main
  first, keep other sessions' entries in time order; the 2026-12-18 file is
  newest-first per its current convention).
- Long runs via `exp` wrapper; durable jobs `--durable --name`; resume
  checkpoint pushed before any run (git transport on this box); if a job OOMs,
  reduce footprint, not caps (ask user before changing limits).
- Records: panel records committed as `.xz` over GitHub's 100 MB limit
  (amendment 2 §5; probe precedent), seals + run-summary + RSS logs always
  plain, `large-file-ok` label on the PR; S3 `tools/artifacts` unavailable
  (no creds) — declared deviation, `uploaded: false` on benchrec raw files.
- Non-claims: no PCC claim, leaderboard row or speed claim without gates;
  every number `[pcc:unverified]`; no deployed-curve attack; no M31 evidence;
  inventory signature is a seal, not custody.

## Key paths

- Worktree: `/home/adamburan/work/wt-goal3-scale-20261217` (branch
  `opencode/aps-scale-56-64-20261217`; always `git fetch origin main` before
  branching/log work).
- Protocol: `research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-SCALE-PROTOCOL.md`
- Runs: `research/prime_field_amadori_leads_20261214/runs/scale-20261217/`
  (probe/ + probe48/ + panel/rep{0,1,2}/ + RUN_REPORT.md + visuals +
  make_run_visuals.py + sibling RSS logs)
- Panel launcher: `/tmp/opencode/g3/panel-run.sh` (all reps skipped on rerun —
  resume-skip on run-summary.json)
- Replay scripts/logs: `/tmp/opencode/g3/replay-panel.sh`,
  `replay-panel.log`, `replay-rep{0,1,2}.log`, `replay-hydrate-test.log`
- xz staging: `/tmp/opencode/g3/xz-staging/` + watcher
  `/tmp/opencode/g3/xz-stage-rep2.sh` (+ `.log`/`.out`)
- Durable-job log (benchrec command source): `/tmp/opencode/g3/scale.log`
- Replay tool: `src/bin/aps_receipt_replay.rs` (plain `*.json` only; verifies
  RECORDS.sha256 + signed inventory; `verify_inventory` at
  `src/cryptanalysis/aps_receipts.rs:285` rejects unrecorded files at END of
  each dir — hence staging outside rep dirs)
- Benchmarks entry: `benchmarks/20261217-aps-scale-56bit-panel/`; bench record
  `benchmarks/records/20261218T0137Z-aps-scale-56bit-panel.json`
- Ledger: `docs/ACTIVE.md` (G3 line 72); session log:
  `docs/session-logs/2026-12-18.md` (newest-first)
- PR body draft: `/tmp/opencode/g3/pr-body.md` (#8537 — needs panel-results
  + K-B + replay + benchmarks update)
- Checkpoint script with git transport:
  `/home/adamburan/work/wt-ecdlp-l12-20261215/scripts/checkpoint.sh`

## Repo state

- Branch at merge commit d8da0beeac-merge (local, NOT pushed); earlier local
  merge `3dc06f5589`. Uncommitted: session log, ACTIVE.md, RESUME.md, and all
  untracked run/benchmarks/record files (see Next steps 3).
- PR #8537 open (draft) — needs body update + `large-file-ok` label + ready +
  auto-merge.
- Release build complete; binaries at
  `target/release/examples/aps_pair_root_join_check` and
  `target/release/aps_receipt_replay` (rebuilt on the merged tree).
- Conductor: `conductor_check_conflicts` returned `allow_with_warning` for the
  commit scope on 2026-12-17 (advisory overlap with other repos'
  `docs/ACTIVE.md` leases; not this repo) — proceed.