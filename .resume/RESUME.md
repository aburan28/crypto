# Resume: crypto @ codex/prime31-selector-sat-time-runtime-20261129 — Prime31 selector-SAT Git-only continuation

## Goal

Execute the frozen B4/B6/B8 weighted selector-SAT discriminator locally and
test native CNF/XNF work growth against the generic `(2B)^4` half-table
frontier, while preserving all correctness, replay, resource and stop gates.

## Lead / hypothesis

The candidate is merged PR #4692's exact eight-slot signed-point Boolean
circuit. It advances beyond B8 only if every selected frozen label agrees,
every SAT witness independently replays, all forbidden counters are zero, all
planned rows complete, and a solver-native work measure grows below `B^4`.
Failure rejects only this encoding/backend combination.

## Spec

- Original protocol and machine contract:
  `research/prime31_shared_coefficient_membership_20261118/PROTOCOL_SELECTOR_SAT_20261120.md`
  and `protocol-selector-sat-v1.json`.
- Owner override: `GIT_CUSTODY_AMENDMENT_20261129.md`, receipt
  `toolchain/git-custody-receipt-20261129.json`, mode
  `PRIME31_SELECTOR_CUSTODY=git_only_owner_override_20261129`.
- Rungs B4/B6/B8; planted index 00 plus the lowest grader-labelled negative;
  native CNF priority then native XNF priority; 900 seconds, 16 GiB, one
  thread, conflict budget 1,000,000,000.
- Every override row is `registered=false` and `checkpoint_s3_admitted=false`.

## State

PRs #5606, #5611, and #5613 merged. The exact candidate, grader and native
solver binaries still match the 2026-11-28 receipt. The Git gate and
raw-artifact packager are implemented; missing-mode and dirty-tree controls
fail closed, and a synthetic 95,000,000-byte pack/reconstruct control passed.
The first B4 grader invocation stopped before artifact-directory creation or
panel access because `/usr/bin/time` is absent. GNU Time 1.9 is now built under
`/workspace/.prime31-tools`, exact-hash bound by the amended gate, and recorded
in row summaries. No grader or solver row has run in this continuation. S3 is
intentionally unused per the owner's 2026-11-29 instruction, “Ignore s3 for
now.”

## Next steps

1. Commit and push the hash-bound GNU Time runtime amendment and current resume.
2. On a clean published HEAD with `PRIME31_TIME_BINARY` set, run the gate
   positively, then the B4 isolated
   grader. Commit and push its complete output before any candidate input.
3. Freeze the B4 selected-negative receipt and deterministic natural/planted
   relation JSON; commit and push.
4. Run B4 native-CNF planted, native-CNF negative, native-XNF planted, then
   native-XNF negative. Pack files above 90 MiB, commit every row, and push
   before the next row.
5. Apply the frozen stop/growth gates before repeating at B6 and B8. Do not run
   B12/B16/B31 or the complete B8 panel unless every prior gate passes.

## Runs in flight

None.

## Stop and success conditions

Wrong decoded answers, planted UNSAT, arithmetic disagreement, or failed EC
replay are implementation failures. Timeout/OOM/UNKNOWN and unchecked UNSAT
are inconclusive. Stop an arm after two consecutive rung timeouts or one OOM.
Success is a complete Git-custody B4/B6/B8 smoke matrix with an evidence-bound
verdict, not a registered-row or ECDLP-speedup claim.

## Open questions

- Whether B4 formula generation or native solving reaches the resource cap.
- Which common solver-native counter supports the frozen CNF/XNF growth test.

---

# Historical resume entries retained below

# Resume: crypto @ claude/optimistic-pascal-ah2680 (draft PR #5603) — open leads of the prime-field IC p^(2/5) study

## Goal

Owner request (2026-11-29): "Make pr but also keep trying to do the open leads" of
`research/fp_ic_p25_20261129/report/REPORT.md` (merged in #5593): prime-field ECDLP index
calculus toward an O(p^(2/5)) exponent, reported as distance remaining, never pass/fail.

## Lead / hypothesis

(a) The isogeny tower (non-degenerate at infinity) keeps the F4 solving degree flat as
N = m·t grows while the Kummer tower's rises; X2 measured equal degrees at N = 8, 12 and
was killed by memory at N = 16. (b) FLINT's fast root finding gives a constant factor
over the schoolbook routine. (c) The Prime31 graph crate's pinned ranges are unchanged.
(d) A non-generic decomposition engine faster than k-SUM by r^(1/5) per residual.

## Spec

- Protocol: `research/fp_ic_p25_20261129/leads/LEADS_PROTOCOL.md` (frozen before any lead run).
- (a) runner `research/fp_ic_p25_20261129/leads/a_f4_n16/run_a.sh`: binary
  `target/release/examples/pkm_tower_pilot` (sha256 prefix 3fd954f332c18670), seeds of the
  X2 N = 16 cells, cap 14.5 GiB, 3 h per cell, Kummer then isogeny, never concurrent.
- (b) `leads/b_flint/`, (c) `leads/c_prime31_pins/`, (d) `leads/d_engine/` (each its own RESULTS.md).

## Runs in flight

- (a) `leads/a_f4_n16/run_a.sh` (background, about 1 to 3 h per cell; log `leads/a_f4_n16/run.log`,
  per-cell `*.meta.json` with wall, peak RSS and exit status). Restart: rerun the script; it
  overwrites nothing outside `leads/a_f4_n16/`.
- (b) and (c) run as Sonnet subagents writing only into their lead directories.

## Stop and success conditions

- (a) stops when both cells exit or hit the 3 h or 14.5 GiB cap; success = both cells finish,
  giving D at N = 16 per tower; a killed cell is reported INCONCLUSIVE with the memory reached.
- (b) success = FLINT installs and both arms agree on every root set; otherwise blocked, stated.
- (c) success = an extracted-range diff for both pinned files and, only if identical, a
  scratch build reproducing 10,987,751 additions; pins are never moved without that diff.
- (d) stops after one round of three proposals and two refuters each.
- No exponent or speed claim from any lead; every number [pcc:unverified].

## State

Branch at `3862263f05` (ACTIVE line only), draft PR #5603. Lead protocol written; (a)
runner and wrapper written, not yet started; (b) and (c) subagents started.

## Next steps

1. Start (a) through the checkpoint gate; start (d) idea round (Sonnet only).
2. Collect (a)–(d) RESULTS.md; update `research/fp_ic_p25_20261129/report/REPORT.md` with a
   dated "open leads" section; session log; ACTIVE tick; PR ready.

## Failed approaches

- X2 at N = 16 with a 12 GiB cap on a shared host: both cells killed by memory.
- A parallel study (`research/m61_p25_ic_20261129/`, PR #5556) derives that any oracle generic
  in the group law costs at least about p^(1/5) per query; lead (d) must start from it.
