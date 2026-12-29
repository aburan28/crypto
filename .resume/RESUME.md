# Resume: crypto @ claude/rho-audit-reruns-20261229 (draft PR #29)

## Goal
Owner (2026-11-21, "1-2"; resumed 2026-12-29): run the three rerun plans of
research/rho_reference_audit_20261121/AUDIT.md step 5 against a strong rho.
Plan A row 32 (multi-target), Plan B row 5 (genus-3 fast group law), Plan C rows 16/28
(GHS-weak batched negation rho).

## Spec
AUDIT.md step 5 is the plan text. Each study freezes PROTOCOL.md + a seed manifest
(docs/experiment-seeds.md) with FROZEN.sha256 before data, runs through its bench record
(benchmarks/records/20261127T0609Z-rho-audit-rerun-*.json), and leaves RESULTS.md, a figure
and REPORT.pdf. Studies: research/rho_audit_rerun_{A,B,C}_20261229/.

## State
2026-11-27 attempt: Plan A ran (verdict SURVIVES on the counted metric at I=10M) but the
container was replaced before its study dir was committed, so its protocol, seeds and 3,600 raw
rows are LOST and nothing from it is citable; B and C never ran (usage limit). Branch and PR
#5273 are gone from the remote; only the three open bench records reached main.
Lesson applied: commit each study directory as soon as its protocol freezes and again when data lands.

## Next
Freeze and run A, B, C; commit after each freeze and each result; reports; PR #29 ready.

# Resume: crypto @ codex/ghs-high-top-durable-resume-20261208 (draft PR #7328)

## Goal
Complete the two missing q=2,097,091 and q=4,194,271 cells of the frozen
restricted-GHS `E0/F_{q^3}` matched IC/strong-rho grid. Preserve every raw
outcome and determine whether the family-specific IC exception remains below
matched optimized rho. This continuation is L0 diagnostic only and cannot
replace the required EKS L2 result or enter the leaderboard.

## Lead / hypothesis
The frozen strong-rho protocol and retained low/mid results leave the
restricted GHS-weak family as the only observed IC-led exception. H1 survives
only if every measured size passes correctness, exact-census, source, rho-step
and clustered-interval gates. Missing or excluded sizes keep the verdict
limited; no extrapolation is allowed.

## Spec
Parent protocol:
`research/quartic_ghs_strong_rho_20261114/PROTOCOL.md`.
Original high/top freeze:
`research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130/PLAN_HIGH_TOP.json`.
Pre-outcome durability/isolation amendment:
`research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130/PLAN_HIGH_TOP_RESUME_20261208.json`.
It retains q=2,097,091/4,194,271, seeds 1/2/3, indices 0..2,
`ic-repeat`, `strong-b8-mul5-walker-table`, deadlines 7,200/10,800 seconds,
fixed weights 0/0.1/1, the [0.75,1.15] rho-step gate and 10,000 SplitMix64
seed-cluster bootstraps.

## State
Branch `codex/ghs-high-top-durable-resume-20261208`, draft PR #7328 (successor
to auto-merged tracking PR #7321). No resumed scientific cell has run. The
previous executor disappeared before retaining a
complete high/top cell; its one chat-visible q=2,097,091 seed-1 walk is not
evidence because its raw cell was lost. The durable grid therefore still ends
at q=1,048,507, which is step-gate-excluded; q=2,097,091 and q=4,194,271 are
missing.

The exact six source files at revision
`1132a0eb649ad49894eb2390a7cfc063af84004b` were rebuilt with rustc 1.100.1
and `GHS_SOURCE_REVISION` bound. The retained ignored runner has SHA-256
`8d22ab667eb76d55bd6e7133ecb969319d61c72a2e2f1acbf64bedf4fd5e4e57`
and passes `SELFTEST OK`. The superseded ignored binary (`97f18e35...`) was
lost and did not reproduce byte-for-byte from its retained receipt; the new
hash was frozen before resumed outcomes without changing science.

Native `ghs-local-cell-check` and the isolated one-cell/campaign launchers are
implemented. Its two unit tests and strict Clippy pass. The local checker
binary SHA-256 is
`578956df21e8738ac3687325eff267851343e400a905d672747518c1a3490e86`.

Launch remains blocked before measurement: this executor has no
`CHECKPOINT_UPLOAD_TOKEN`, token file, AWS credential binding, outbound
identity or AWS CLI. `scripts/checkpoint.sh list` reports
`scripts/checkpoint.sh: line 73: aws: command not found`.

## Next steps
1. Supply an authorized checkpoint upload token plus an artifact-store upload
   route and AWS CLI, without changing the local-compute route.
2. If either ignored binary is absent, run
   `research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130/build_high_top_resume.sh`.
3. From `/workspace/crypto-results`, run
   `scripts/checkpoint.sh push --force && scripts/checkpoint.sh gate`.
4. Confirm benchmark record
   `benchmarks/records/20261208T0633Z-restricted-ghs-high-top-resume-20261208.json`
   is open, committed and pushed on PR #7328.
5. Run
   `research/ghs_frontier_3_7_20261119/ws5_matched_ghs/local_bypass_20261130/resume_high_top.sh "$BENCHREC"`.
   It runs one isolated cell at a time, uploads every extant raw file and
   checkpoint-pushes before advancing.
6. After six cells, run the native repricer/reducer, independent validation,
   render SVG/PNG/PDF, close the benchmark record and update the bounded
   frontier report. Never promote local wall time or this L0 route.

## Runs in flight
None.

## Stop and success conditions
Zero automatic retries. Stop on correctness/native-validation failure, source
or binary mismatch, timeout, artifact-upload failure, checkpoint failure or
resource exhaustion. Success requires exactly one instance row, one
600-triple calibration row and three verified authoritative rho rows at every
cell, then the frozen full-grid statistical gates. A missing/excluded cell
cannot support an IC-over-rho conclusion.

## Open questions
Whether the two high/top sizes pass the rho-step gate and retain an IC/rho
95% upper interval below one at all weights is unmeasured. The AWS-independent
compute request is preserved; only durability/artifact storage is blocked.
