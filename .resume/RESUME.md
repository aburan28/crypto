# Resume: crypto @ research/prime-eds-height-formal-group-20261213 (exact mod-p^7 check of Ward's EDS quasi-quadratic height + formal-group lead L6)

## Goal
Close two atlas leads on public toy curves: IDEA-20261109-65e19e (Ward EDS quasi-quadratic p-adic height, exact laws P1', P2' mod p^7) and L6 (formal-group discrepancy delta(P) interval/KS test plus an S_3 mutual-information check). Deliverable: draft PR #8147 (isogeny-labs/crypto), research dir `research/prime_eds_height_formal_group_20261213/`. No attack, no sub-rho claim, no PCC id; every number is `[pcc:unverified]`.

## Lead / hypothesis
Lead brief: Lead D of the five-lead prime-field IC dispatch (orchestrator briefs in /home/adamburan/work/prime-field-ic-resumption-20261213/briefs/LEAD_D_EDS.md and COMMON_RULES.md). Hypotheses H0..H5 (periodicity, parallelogram law P1', scaling law with defect P2', lift dependence, L6 KS uniformity, S_3 MI vs permutation null) are stated in PROTOCOL.md. Prototype: prime-field-ic-resumption-20261213/track4_padic_eds (log track4b.log).

## Spec
- Frozen protocol: `research/prime_eds_height_formal_group_20261213/PROTOCOL.md`; seeds `SEEDS.json` (root e2468e52...31c0, splitmix64 v1, streams pairs_random / p2_points / check_points / s3_null_permutations).
- Implementation: standalone Rust crate `research/prime_eds_height_formal_group_20261213/native/eds-height/` (9 unit tests, clippy clean).
- Lean (to write): `research/prime_eds_height_formal_group_20261213/lean/EdsHeight.lean`.

## State
(updated 2026-12-14T02:55Z) Protocol, seeds and crate committed and pushed before the run; unit tests pass. The frozen panel has NOT been run yet. Conductor task T-699 (claimed, linked to PR #8147).

## Runs in flight
None yet. Launch (1 thread, pinned, <4 GB): `cd research/prime_eds_height_formal_group_20261213/native/eds-height && cargo build --release -j1 && taskset -c 13 ./target/release/eds-height --manifest ../../SEEDS.json --out ../../results-summary.json --replay-check > ../../run.log 2>&1`. Output: results-summary.json, results-summary-cells.jsonl, results-summary-timing.txt, results-summary-replay-receipt.json in the research dir.

## Next steps
1. Run the panel as above; inspect results; if a law fails, diagnose and record (never edit thresholds).
2. Write REPORT.md with SVG/PDF, Lean file with axiom audit, benchmark/progress records if required by hooks, update PR body (run `python3 tools/pcc/pcc.py lint-prose --stdin`), `gh pr ready 8147`, `gh pr merge 8147 --auto --merge`, `conductor task done T-699` after merge; tick the docs/ACTIVE.md line.

## Stop and success conditions
Done when the frozen panel has run with a byte-identical replay, REPORT.md states the decision word, the Lean file builds with 0 sorry, the PR is ready with auto-merge enabled and CI is green and merged.
