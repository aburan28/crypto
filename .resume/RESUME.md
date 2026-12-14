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
(updated 2026-12-14T16:30Z, after the previous session was stopped by a usage limit at about 06:33Z)
- Protocol and seeds FROZEN and pushed (`8a7353d641`), byte-identical since. Post-freeze additions required
  by the lead brief are recorded in `PROTOCOL_ADDENDUM.md`; no frozen rule, seed or instance changed.
- Harness complete and committed (`2026b458b7` WIP + follow-ups): all 13 arms, signed-graph statistics,
  Markowitz SGE (`sge_muls`, `peak_nnz`), `consec_overlap`, exact `F_r` rank, plain and negation-map rho.
- Lean complete: `lean/SignedRelationGraph.lean`, proof-gate PASS, 0 sorry, axioms propext/Classical.choice/
  Quot.sound only, plus the brief's row-operation and AP-support-bound obligations. Receipt committed.
- Obstruction recorded: the brief's "small multiplicative order of T" arm is impossible here (prime `r`
  means every `T != O` has order exactly `r`); the `ap_cycle` arm is the constructed analogue and is
  reported descriptively because it is short by construction.
- Known fixed defect: the first negation-map rho stalled in fruitless 2-cycles (176M adds against 13.8k
  for plain rho). The escape is now a look-ahead that depends on the current point ALONE, so colliding
  walks still agree.
- NOT yet done: the panel runs (primary, confirm, density), REPORT.md, figures, bench record, artifacts
  study, PR body/ready/auto-merge.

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
1. Run primary (with `--replay-check`), then confirm, then density. Keep every failure and censored cell.
   If a cell is too slow on the shared host, re-run with `--max-p` and let the receipt record the censoring.
2. REPORT.md with one of the frozen decision words; figures (SVG, then PNG/PDF via `rsvg-convert`;
   `typst` is NOT installed here, so there is no combined PDF).
3. Bench record (`tools/benchrec.py`), artifacts study for the two over-threshold cells.jsonl files,
   session log, PR body + lint-prose + ready + auto-merge, track to merge, `conductor task done T-738`.
