# Resume: crypto @ opencode/pkm-l1-gap-20261219

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone. -->

## Goal

Goal 5 of the APS-at-scale ledger: the **PKM sparse relation-finder panel**
(lead `LEAD-ICP-pkm-tower-algebraic-oracle.yaml`, `revisit_when` trigger 2;
owner request 2026-12-19: "extend the amadori technique … usable at scale,
recursively setting goals"). The prerequisite L1 closure source recovery
returned **UNRECOVERABLE**; the panel therefore runs on an independently
checked **native replacement**. Worktree:
`/home/adamburan/work/wt-goal5-pkm-20261219`, branch
`opencode/pkm-l1-gap-20261219`, **draft PR #8635**.

## Lead / hypothesis

Does actual positive sparse PKM work — including witness extraction and every
downstream charge — scale below `B^3.5` (optimistic all-output reading) at
arity m=8? (`CONTINUATION_PROTOCOL.md` A1.) Load-bearing quantity: complete
charged work `c(B) = B^(gamma + o(1))` of one sparse solver invocation.

## Spec / protocol (frozen)

- `research/prime_leads_chase_20261113/L1-pkm/L1-CLOSURE-RECOVERY.md`
  (commit `fbe9416274`): verdict UNRECOVERABLE; §5 native replacement spec,
  §5.3 validation obligations, §7 re-import rule (pins `d045562b…` /
  `181ccc86…`).
- `research/prime_leads_chase_20261113/L1-pkm/EXP-PKM-PANEL-PROTOCOL.md`
  (commit `6042dab37e`): Phase 0 native closure crate
  (`L1-pkm/native-closure/`, binary `pc_closure`, serde+serde_json only,
  `indep_closure.py` `mulv` loop to RREF fixpoint, sparse rows frozen, exact
  committed record contract); Phase 1 = eight §5.3 controls (entry ticket);
  Phase 2 = Panel A per A2/A3 (m=8, `2^t | p−1`, ratios bracketing 7/8/9,
  tuning t∈{3,4}, held-out t∈{5,6}); D(8,3) level-9 diagnostic
  (parallel-only). Resource model: local only, `exp compute`, 40 GB cap,
  6 h / 3 h wall caps, censoring never cap raises, sequential runs.
- `research/prime_leads_chase_20261113/CONTINUATION_PROTOCOL.md` A1–A3;
  `research/prime_norm_rank_20261112/cost-floor-report/NEXT_TEST.md`
  (replacement authorization + budget: isolab exhausted, no paid jobs).

## Current state

- PR #8635 (draft): recovery record + protocol + session-log entries; body
  linted (0 findings); MERGEABLE; checks not yet run (draft-gated jobs).
- Conductor: **T-789** claimed (protocol + session-log scope); **T-787**
  (recovery file) finished → `verifying`, scope reserved until #8635 merges;
  **T-764** holds `docs/ACTIVE.md` (open PR #8629) — ACTIVE.md Goal 4/5 lines
  deferred. T-781 done (Goal 4 protocol merged via #8634 at 07:21:20Z).
- Session log: `docs/session-logs/2026-12-19.md` entries 07:26Z and 07:3xZ.
- Nothing has run: no closure crate, no controls, no panel cells.

## Next steps (exact commands)

1. Check #8635: `gh pr view 8635 --json statusCheckRollup`; fix any red the
   change caused; when green it auto-merges (armed with
   `gh pr merge 8635 --auto --merge`).
2. After merge: `conductor task done T-787`; episode record
   (`python3 tools/autonomy_report.py add-episode` + interventions per
   `benchmarks/agent-autonomy/README.md`).
3. ACTIVE.md Goal 4 + Goal 5 task lines: after #8629 (T-764) merges, add in
   follow-up commits (fetch origin/main first; keep other sessions' lines).
4. **Phase 0 implementation** (next conductor task + draft PR): new crate
   `research/prime_leads_chase_20261113/L1-pkm/native-closure/` per the
   protocol; then Phase 1 control suite; commit the suite output as the
   Panel A entry ticket.
5. Then fixture manifest commit (`L1-pkm/panel/fixtures/panel-a.json`, cell
   list + column budgets + seed manifest) before any Panel A run.

## Runs in flight

None. (No experiment started; this PR is docs-only.)

## Stop / success conditions

- Stop: any §5.3 control fails after a fix attempt → panel BLOCKED, report
  the exact failing control; never skip a control to continue.
- Success of this PR: #8635 merged (recovery record + protocol on main),
  T-787 done, episode recorded.
- Success of Phase 1: all eight controls pass and are committed.

## Resources / constraints

- `experiments.slice` memory.max measured 42,949,672,960 B (42.95 GB);
  machine 136 GiB RAM. `exp compute` for long runs; durable jobs with
  `--durable --name`; checkpoints via `CHECKPOINT_TRANSPORT=git` (no S3
  creds on this box).
- No paid jobs (isolab budget exhausted). No PCC claims without a
  coordinate-only evaluator. Stopped m≥8 cells stay stopped.
