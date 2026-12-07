# Resume: crypto @ aburan28/gallant-ptolemy-3yd9uu

## Goal
PDP-gate 1 of the workspace goal "clear the cold no-preprocessing PDP admission gate" (workspace#333; ecdlp-ic subproblem fb.materialization.implicit-kummer-labels): run the cold pkm-semaev Kummer path with no base list (tower equations for membership, O(t^2) exponent labels for columns) and audit every remaining Theta(B) step. Tracking PR crypto#6719. [pcc:unverified]

## Lead / hypothesis
An implicit Kummer decoder (research/pdp_implicit_kummer_20261129) can replace the explicit base build, base check, V list and V rank map of a cold attempt; only the grid/scan fallback needs the list. Prediction: implicit arm parity with the explicit arm on every F4-decided attempt, set-up products with no 2^t term.

## Spec
research/pdp_implicit_base_cold_20261203/PROTOCOL.md (frozen, commit 8a9a3e8fef). Code: base=implicit in src/cryptanalysis/ic_framework/pkm_semaev.rs; harness native_cold.rs (example pdp_implicit_base_cold), checker check.rs (example pdp_implicit_base_check), runner run.sh.

## State
Implementation written, release build of the two examples in progress. No panel run yet.

## Next steps
1. cargo build --release --example pdp_implicit_base_cold --example pdp_implicit_base_check
2. research/pdp_implicit_base_cold_20261203/run.sh target/release/examples/pdp_implicit_base_cold research/pdp_implicit_base_cold_20261203/runs/run-<UTC>
3. target/release/examples/pdp_implicit_base_check <run dir> > <run dir>/summary.json
4. RESULTS.md, report with graph and PDF, session log, workspace results-index record.

## Runs in flight
None. run-20261204T0013Z finished (650 processes, 2 engine-limit errors at p = 65537 t = 16 in both arms); results in RESULTS.md: A2 and A3 pass, frozen A1 fails only on a checker misclassification, labelled amendment A1' passes. Remaining for PDP-gate 1: session log, workspace results-index record and model outcome, PR updates.

## Stop and success conditions
Accept: A1 parity, A2 truth, A3 no list or map entries and no 2^t term in implicit set-up. Kill: a cold step other than the grid fallback needs the base list, or a non-censoring parity exception.

## Open questions
PDP-gate 2 (bounded complete charted solver) remains: m=4, t=3 F4 censoring is unchanged by the base representation.
