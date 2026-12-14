# exact mod-p^7 check of Ward's EDS quasi-quadratic height (closes IDEA-20261109-65e19e) and of the formal-group interval lead L6

Status: finished and checked (decision: closure, negative for the attack, positive as exact mathematics). See `REPORT.md`; frozen `PROTOCOL.md` and `SEEDS.json`; crate `native/eds-height`; Lean `lean/EdsHeight.lean`; raw receipts `results-summary*.json*`. All numbers `[pcc:unverified]`.

## Question
Do Ward's elliptic-divisibility-sequence periodicity height and the prime-to-p formal-group lift discrepancy, computed exactly in Z/p^7Z on prime-order curves, satisfy the quasi-quadratic laws, and does either carry any dependence on the discrete log or on three-term smoothness?

## Mechanism
See the lead brief reproduced in `PROTOCOL.md` (hypothesis, exact instances, reference arms, success and stop conditions, falsifier, cost boundary). `SEEDS.json` freezes every seed before any measurement.

## Standing
Public synthetic toy instances only (ordinary non-special curves unless a CM control is named). Every number in this directory is an unverified assertion tagged `[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted unless the commit carries a coordinate-input evaluator. No sub-rho, ECDLP-breakthrough or NIST-size claim is made or implied.
