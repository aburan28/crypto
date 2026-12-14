# Resume: crypto @ opencode/aps-equal-core-20261214

<!-- Written for a fresh session with none of this conversation. A reader must
     be able to continue the work from this file and the checkpoint alone.
     Replace every placeholder line below; keep it current as the work moves. -->

## Goal

Execute the same-target equal-core APS versus rho comparison protocol
(crypto#5176, research/aps_parallel_equal_core_20261124/PROTOCOL.md) on the
31-bit prime-field one-relation APS implementation. The protocol was specified
and merged on 2026-11-24/25 together with a registered V2 held-out panel
(research/prime31_aps_parallel_20261125/HELDOUT_V2_REGISTRATION.md); the
implementation, A/B development panels and runners were built in the same
window. What remains open (ACTIVE.md line "Execute the equal-core APS versus
rho protocol ... PR #8268") is the admitted same-host A/A control, the host
isolation evidence, the 720-call held-out run, and the frozen analysis.

## Lead / hypothesis

Lead: prime31 APS one-relation method (Amadori–Pintore–Sala FFA 2018 style,
m=3 S3 pair search, generic MITM-equivalent per the example's own header) run
on 4 physical cores against 4-core folded negation rho on the same public
target, at equal core budget and equal 2 GiB memory ceiling.

Hypothesis under test: queued APS cold wall is below folded shared-DP rho cold
wall on the registered 48-target V2 panel, with the paired geometric-mean
rho/APS wall ratio above 1 (95% cluster bootstrap over the 48 cases). The
archived development baseline (protocol PROTOCOL.md) says the S3 query phase
is 57.65% of serial cold time, so a perfect N-way split gives an idealized
floor; the measured run decides whether real overheads leave a win. A loss or
unresolved ordering is a valid recorded outcome.

## Spec

- Protocol: research/aps_parallel_equal_core_20261124/PROTOCOL.md (design
  draft; this host is an amendment: 32 physical cores Threadripper PRO 9975WX,
  local dedicated window instead of EKS).
- Runbook: research/prime31_aps_parallel_20261125/HELDOUT_V2_RUNBOOK.md
  (frozen commands, SHA-256 pins of runner/analyzer/A-A scripts, verified
  equal to this worktree at cba4ef10e1).
- Frozen inputs: heldout_v2_seed_manifest.json (sha256 b9d5cb5d...), 48 public
  Q, 240 streams (5 replicates x 48 cases x arms queued_aps/folded_rho/
  unfolded_rho), caller answers in heldout_v2_caller_answers.json.
- Binary: research/prime31_ic_20261115/native/examples/prime31_aps_one_relation.rs
  (source sha256 255c29f7... matching the runbook pin), built with
  `cargo build --locked --release --example prime31_aps_one_relation` in
  research/prime31_ic_20261115/native (cargo 1.100.1, stable).
- Curve: p=2147483647, n=2147446831, generator (625037715,2100627251).

## State

Done (2026-12-14, this worktree):
- Task record: docs/ACTIVE.md line + draft PR #8268; branch pushed.
- All five runbook SHA-256 pins verified equal to the worktree files.
- Native example builds clean (9.2 s release; 3 warnings, none blocking).
- test_run_heldout_v2_linux.py: 2 tests OK (wait4 accounting, watchdog kill).
- Host evidence: HOST_EVIDENCE_20261214.jsonl (cores 12-15/44-47 reserved;
  pkm job moved off; samples contended=false). Batch CPU pool per machine
  rules: 4-31,36-63.
- A/A control admitted and reviewed: 30/30 calls recovered dev Q0, answers
  stable A/B, noise geometric means within 7% of 1 (queued_aps wall max|log|
  0.302, the loosest); AA_ADMISSION_20261214.json (admitted=false) kept for
  the checker; AA_RAW_20261214.jsonl sha256 c8b23621c66c63c3...
- V2_ADMISSION_20261214.json (admitted=true) built; held-out preflight
  passed: 720 calls.
- Dev-Q0 medians (4 cores): queued_aps 3.68 ms wall, folded_rho 2.72 ms,
  unfolded_rho 3.15 ms - single-target observation only, not the comparison.
- In flight: the 720-call held-out run (shell sh_275ca7b94001l2xhTtG9iEfbRl),
  raw records moved to the artifact store (clyde-frog) under
research/prime31_aps_parallel_20261125/.artifacts.json; isolation record
V2_ISOLATION_20261214.jsonl.

Nothing has been measured yet on V2 targets; no V2 Q has entered either solver
(the registration says so; keep it true until the admitted run).

## Next steps (DONE 2026-12-14; retained for the record)

The full sequence below was executed; see docs/session-logs/2026-12-14.md and
PR #8268. Remaining follow-ups: PR check-in after CI (auto-merge is enabled),
N=1,2,8 scaling diagnostics if the owner wants them, and the S3 token for
future runs.

1. Write the dedicated-host evidence: under
   `exp compute -- python3 tools/isolated_bench.py reserve --cpus 12-15,44-47
   --out <evidence>.jsonl --label aps-eqcore-hostcheck -- python3 -c "import
   time; time.sleep(30)"` (a quiet-machine sample; refuse-on-load is the point).
2. Build AA_ADMISSION.json from heldout_v2_admission.template.json with
   admitted=false, binary path/sha256 (target/release/examples/
   prime31_aps_one_relation), source_commit cba4ef10e1 (+branch), compiler
   flags (none beyond --locked --release), physical_cpu_ids [12,13,14,15],
   memory 2147483648, timeout 30, dedicated-host evidence path+sha256, A/A
   evidence left empty.
3. A/A control, under the same isolated reserve:
   `python3 run_aa_control_v2.py --admission AA_ADMISSION.json --output
   AA_RAW.jsonl` (preflight), then `--execute`. Review
   `python3 check_aa_control_v2.py --admission AA_ADMISSION.json --records
   AA_RAW.jsonl`.
4. Build V2_ADMISSION.json with admitted=true and the AA_RAW.jsonl
   path+sha256. Preflight: `python3 run_heldout_v2.py --admission
   V2_ADMISSION.json --output V2_RAW.jsonl`.
5. Held-out run under reserve: `python3 run_heldout_v2.py --admission
   V2_ADMISSION.json --output V2_RAW.jsonl --execute` (720 calls; resumable
   with --resume; never edit a raw record).
6. `python3 analyze_heldout_v2.py --admission V2_ADMISSION.json --records
   V2_RAW.jsonl`; then `sage -python verify_heldout_v2_outcomes.sage
   --admission V2_ADMISSION.json --records V2_RAW.jsonl` (sage on PATH via
   miniforge env or record a blocker).
7. Commit evidence + analysis + session log to the branch; update PR #8268;
   benchrec gate before push (aws credentials are ABSENT in this environment -
   if the record requires S3, record the blocker instead of skipping).

All commands run in /home/adamburan/work/crypto-aps-eqcore/research/
prime31_aps_parallel_20261125 unless stated otherwise.

## Runs in flight

none - the 720-call run completed and was analyzed, sage-replayed and claimed
(PCC-20261214-8277e4). Original record:

720-call held-out run: `exp compute -- python3 ../../tools/isolated_bench.py
reserve --cpus 12-15,44-47 --out V2_ISOLATION_20261214.jsonl --label
aps-eqcore-v2-heldout --settle 15 --max-other-cpu 40 --max-psi 12 -- python3
run_heldout_v2.py --admission V2_ADMISSION_20261214.json --output
V2_RAW_20261214.jsonl --execute` in
research/prime31_aps_parallel_20261125 (OpenCode background shell
sh_275ca7b94001l2xhTtG9iEfbRl, PID 2507639). Progress lines on stderr
(N/720). Expected finish: minutes. On exit, check V2_RAW_20261214.jsonl has
1440 lines (720 started + 720 outcomes) before analyzing.

## Stop and success conditions

Budget: local host only; each call capped at 30 s wall and 2 GiB address
space; no cloud spend. Stop rule: any preflight failure stops before V2
targets are used; a censored/failed held-out call is retained, never replaced.
Success = admitted run completes all 720 scheduled calls with verified answers
and the analyzer reports its paired statistic; failure/blocker = any missing
evidence, S3/benchrec wall, or unresolved ordering (all recorded honestly).

## Open questions

- Is the S3 artifact path needed for the raw JSONL (benchrec rule) or may the
  committed-in-git JSONL stand (development-panel precedent committed 172-550
  KB JSON files)? aws CLI exists but has no credentials here.
- Does the parallel session working on g14 in ~/work/aps-prime-field-goals
  generate load that disturbs the 12-15 window? isolated_bench settle sample
  answers this at run time.

<!-- checkpoint: complete -->
