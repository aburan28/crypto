# Resume: crypto @ research/prime-correlated-la-followup-20261214 (is the ap_chain m=2 relation-matrix deviation an artifact?)

<!-- Written for a fresh session holding none of this conversation. This single-slot checkpoint is per-worktree and is
     replaced per branch (see git log .resume/RESUME.md); the previous content belonged to
     research/prime-correlated-la-spectral-20261213 (PR #8148, merged 73e3f263d9) and stays in history there.
     S3 is not to be relied on (owner, 2026-12-14): the pushed origin branch IS this checkpoint, and raw bytes over
     the policy threshold go to the private Git store isogeny-labs/artifacts. -->

## Goal
Decide whether the `ap_chain` m = 2 relation-matrix deviation reported (outside its frozen falsifier) by
isogeny-labs/crypto#8148 — lower rank over `F_r` than both nulls and a much smaller giant component of the signed
relation graph, with no mechanism given — is an artifact of target ORDER, DUPLICATE targets, the AP CODE PATH,
the STEP `T`, or factor-base COVERAGE, or survives all five controls. Draft PR
https://github.com/isogeny-labs/crypto/pull/8170 is already open: extend it, never open another.
No `PCC-*` id is minted (no coordinate-input evaluator); every number is `[pcc:unverified]`.

## Spec
- Frozen before any measurement: `research/prime_correlated_la_ap_followup_20261214/PROTOCOL.md`
  (sha256 9ccbbd3e4b7e10e6a75c875d527316f345ef8de482bde12059605fe82ffc9aa0) and `SEEDS.json`
  (sha256 7581274dece93ae61fa0c74991bb984fb1c0b7a2cacfd27fdd264c68c42f3109; experiment-seeds/v1,
  root 0x20261214AFC0DE01, A/A root 0x20261214AFC0DE0A, primary reps 0-9, confirm reps 10-19, density reps 0-4).
- Instances: the four 14-20 bit curves of #8148, independently recomputed and asserted by the crate, plus a new
  22-bit rung p = 4194301, b = 13, r = 4196809, G = (2, 6144).
- Rust crate (zero dependencies): `research/prime_correlated_la_ap_followup_20261214/native/apctl/`.
  `cargo test --release`; `cargo clippy --all-targets --release -- -D warnings`.
- Arms: iid, iid_AA, er_null, ap_chain, ap_shuffled, ap_dedup, ap_nonconsec, ap_step_g, ap_step_2g, ap_step_fb,
  planted_block. m = 2 only.
- Key identity under test (identity I, char != 2): for weight-2 signed rows,
  `rank = (# non-isolated columns) - (# balanced components containing an edge)`. The crate computes it two ways
  (union-find + balance, and exact Gaussian elimination over `F_r`) and a mismatch VOIDS the cell.
- Lean obligation: `research/prime_correlated_la_ap_followup_20261214/lean/` (v4.35.0, core only, 0 sorry),
  closing the "iterated peeling to a fixpoint" gap #8148 recorded.

## Run
    cd research/prime_correlated_la_ap_followup_20261214/native/apctl
    CHECKPOINT_SKIP="<reason>" BENCHREC_SKIP="<reason>" exp compute -- taskset -c 20 \
      ./target/release/apctl run --manifest ../../SEEDS.json --panel primary --out ../../results/primary --replay-check
    # then --panel confirm, then --panel density

## State
(updated 2026-12-15T17:55Z, after a second usage-limit stop at about 04:30Z on 2026-12-15)
- Protocol and seeds FROZEN and pushed (`8a7353d641`), byte-identical since. Post-freeze additions are in
  `PROTOCOL_ADDENDUM.md` (§1-6 written before the panels ran; §7 to be added for the post-hoc diagnostics).
- Harness complete: all 14 arms, signed-graph statistics, Markowitz SGE, `consec_overlap`, exact `F_r` rank,
  plain and negation-map rho, and `native/apctl/src/diag.rs` (post-hoc diagnostics, `apctl diag`).
  `cargo test --release`: 38 pass. `cargo clippy --all-targets --release -- -D warnings`: clean.
- ALL THREE PANELS RE-RUN with the committed code and `--replay-check` (2026-12-15T04:26-04:40Z):
  `results/{primary,confirm,density}/` hold results-summary.json, cells.jsonl, the replay receipt and the
  SVGs. Replay byte-identical; cells sha256 reproduce the store pointers exactly across the code revision
  (primary 1fbd1d17..., confirm 1c59312a..., density 12b64ce5...). Receipts pin sources_sha256
  05e86fd10e730729e6cf33fe11d4528635786f4709eb6de4c4557980e50e3a8d.
- Decisions (primary): R replicated 4/4; A1 order is not the cause (ap_reorder), consecutiveness needed
  (frozen text on ap_shuffled reads "order is the cause"); A2 exact form NOT met on primary (1 cell of 50 with
  126 duplicate +-class probes), every duplicate-free cell deviates, ap_dedup matrices byte-identical to
  ap_chain (statistical form vacuous); confirm panel: exact form met (0 duplicates); A3 clean 0/75; A4
  step-independent; A5 not explained by coverage; frozen power rule met, addendum star rule not met (floor
  effect on `components`). `decisions.overall.decision` = "survives the controls" on primary AND confirm.
- Brief reading: the brief's falsifier statistics (2-core rows, SGE muls) show NO deviation (|d| <= 1.3);
  the deviation lives on giant/components/rank. Mechanism (post hoc, `results/addendum/posthoc.json`):
  rows come in complete bipartite blocks between step-orbit clusters of the factor base; 55-57% of
  ap_chain rows are implied by another row via a weight-2 relation of [k]T (wrong-step control 0%).
- Lean: `lean/SignedRelationGraph.lean` PASS, 23 theorems, 0 trusted, 0 sorry, `lean/lean-toolchain`
  added (v4.35.0); receipt regenerated 2026-12-15.
- NOT yet done: PROTOCOL_ADDENDUM.md §7, REPORT.md, README status line, session-log entry, docs/ACTIVE.md
  tick, bench record close, PR body + ready + auto-merge + track.

## Blockers (do not silently work around)
- The S3 resume-checkpoint hook cannot upload on this host: no AWS profile `ecc-challenges-new`, no
  `CHECKPOINT_UPLOAD_TOKEN`, no `/home/adamburan/.config/checkpoint/upload-token`. Same blocker the #8148 session
  recorded. The pushed origin branch is the checkpoint; experiment launchers are run with an explicit
  `CHECKPOINT_SKIP=<reason>` that names this, never with a silent bypass.
- The repository-wide `bench-records` gate fails on ~161 older records not belonging to this branch (#8148's
  session log); expect to need `BENCHREC_SKIP` on pushes for the same reason, and say so on the PR.
- research-kb has no shared catalog at /home/adamburan/work/research-kb/data in this session.

## Stop and success conditions
Done when: `results/{primary,confirm,density}/` hold results-summary.json, per-matrix cells.jsonl, the replay
receipt and the SVGs; REPORT.md states one of the frozen decision words with the controls' verdicts and the
matched negation-map rho reference with the §5a band; the Lean file builds with 0 sorry and an axiom receipt;
raw files over the policy threshold are pointed at the isogeny-labs/artifacts store; a bench.record/v1 record is
closed; the session log is appended; `docs/ACTIVE.md` line 62 is ticked; the PR body is lint-prose clean, the PR
is ready with auto-merge, and it is tracked to merge.

## Lead / hypothesis
H_artifact: the #8148 ap_chain m = 2 fragmentation is produced by one of order / duplicates / code path / step /
coverage, and vanishes under the matching control. H_structure: it survives all five. Pre-registered decision
rules for R and A1-A5 are in PROTOCOL.md and must not be rewritten after outcomes are seen.

## Open questions
- Mechanism: #8148 guessed "a fixed difference T makes every pair of consecutive AP targets satisfy a 4-term
  relation among factor-base points" but did not test it. Identity I says the rank deficit IS the fragmentation,
  so the mechanism question reduces to: what makes the AP window's harvested edges concentrate?

## Next steps
1. PROTOCOL_ADDENDUM.md §7 (post-hoc additions, decide nothing), REPORT.md with the decision word
   "reproduced adverse effect (open lead)" (= PROTOCOL.md "survives the controls"), SVG figures exist.
2. Session log (docs/session-logs/2026-12-15.md, four headings), `docs/ACTIVE.md` line 62 tick
   (`conductor check --scope path:docs/ACTIVE.md` first), bench record close, PR body (lint-prose),
   `gh pr ready 8170`, `gh pr merge 8170 --auto --merge`, track to merge, `conductor task done T-738`.

## Lead / hypothesis
H_artifact: the #8148 ap_chain m = 2 fragmentation is produced by one of order / duplicates / code path / step /
coverage, and vanishes under the matching control. H_structure: it survives all five. Pre-registered decision
rules for R and A1-A5 are in PROTOCOL.md and must not be rewritten after outcomes are seen.

## Open questions
- Mechanism: #8148 guessed "a fixed difference T makes every pair of consecutive AP targets satisfy a 4-term
  relation among factor-base points" but did not test it. Identity I says the rank deficit IS the fragmentation,
  so the mechanism question reduces to: what makes the AP window's harvested edges concentrate?

## Next steps
1. Run primary (with `--replay-check`), then confirm, then density. Keep every failure and censored cell.
   If a cell is too slow on the shared host, re-run with `--max-p` and let the receipt record the censoring.
2. REPORT.md with one of the frozen decision words; figures (SVG, then PNG/PDF via `rsvg-convert`;
   `typst` is NOT installed here, so there is no combined PDF).
3. Bench record (`tools/benchrec.py`), artifacts study for the two over-threshold cells.jsonl files,
   session log, PR body + lint-prose + ready + auto-merge, track to merge, `conductor task done T-738`.
