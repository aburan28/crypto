# Resume: crypto @ research/prime-correlated-la-spectral-20261213 (Lead E, SUBEXP-3 closure: correlated-target relation-matrix statistics)

<!-- Written for a fresh session with none of this conversation. The previous content of this file belonged to another
     branch (agy/akg-barycentric-...); it was replaced because this worktree's lead is different.
     Merge of origin/main 2026-12-14: this single-slot checkpoint is per-worktree and is replaced per branch
     (see git log .resume/RESUME.md); the eds-height note from main is preserved in history at commit afea16a5c4. -->

## Goal
Test at toy sizes (14-20 bit prime-field curves) whether correlated relation-target streams (ap_chain, doubling,
low_x) change the relation matrix (2-core, exact Markowitz SGE muls over F_n, singular values, co-occurrence
Fiedler gap) relative to iid targets and a matched Erdos-Renyi null, with planted block/star/pendant matrices as
positive controls. Expected decision: negative-for-this-protocol (closure of SUBEXP-3). No PCC id is minted;
every number is `[pcc:unverified]`. Draft PR https://github.com/isogeny-labs/crypto/pull/8148 (do not open another).

## Spec
- `research/prime_correlated_la_spectral_20261213/PROTOCOL.md` (frozen) and `SEEDS.json` (experiment-seeds/v1,
  root 0x20261213E0C0FFEE, A/A root 0x20261214A0A0A0A0, primary reps 0-9, confirm reps 10-19).
- Rust crate (zero deps): `research/prime_correlated_la_spectral_20261213/native/correlated-la/`
  (`cargo test --release`: 17 tests; `cargo clippy --all-targets --release -- -D warnings`).
- Run: `taskset -c 20 ./target/release/correlated-la --manifest ../../SEEDS.json --out ../../results-summary.json --replay-check [--panel confirm]`
- Lean obligation: `research/prime_correlated_la_spectral_20261213/lean/RelationMatrix.lean` (v4.35.0, no Mathlib).
- Related, not duplicated: PR #8125 (research/prime-ic-novel-leads-20261213).

## State
(updated 2026-12-14T03:30Z)
- Measurement, controls, post-hoc diagnostic, Lean (proof-gate PASS), REPORT.md and bench record are DONE and in the worktree; PR body/ready/auto-merge/tracking remain.
- Decision: inconclusive for full H0 (m=2 Fiedler channel no power); frozen falsifier negative; replicated adverse ap_chain m=2 rank/connectivity deviation.
- Conductor task T-703 (claimed); link-pr refused (project not linked to a repository).
- S3 checkpoint upload impossible here (no AWS profile / CHECKPOINT_UPLOAD_TOKEN); CHECKPOINT_SKIP not used; origin branch is the checkpoint.

## Runs in flight
None. Primary and confirm panels finished and replay-verified.

## Stop and success conditions
Done when: results-summary.json + cells.jsonl + replay.json + SVGs in the research dir, REPORT.md (with decision word),
Lean file builds with 0 sorry and an axiom audit, session log appended, ACTIVE.md line ticked, PR body updated and
lint-prose clean, PR marked ready, auto-merge enabled, PR merged or tracked.

## Lead / hypothesis
SUBEXP-3: correlated target schedules (ap_chain, doubling, low_x) leave the relation matrix statistically identical to iid and Erdos-Renyi nulls; falsifier = |d|>=3 vs both nulls on core_rows or sge_muls at two sizes; planted matrices are the power control.

## Open questions
- S3 checkpoint upload credentials are absent in this session (see State); a human must supply CHECKPOINT_UPLOAD_TOKEN if an S3 copy is required.

## Next steps
1. Run primary panel + replay check; read results-summary.json (falsifier, positive_control_power, calibration).
2. Run confirm panel; write REPORT.md; Lean file; commit; push; lint PR body; ready; auto-merge; track.
