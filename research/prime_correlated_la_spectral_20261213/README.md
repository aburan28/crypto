# correlated target streams leave the relation matrix statistically identical to iid and Erdos-Renyi nulls (closes SUBEXP-3)

Status: complete (decision: inconclusive for the full H0; negative on the pre-registered falsifier; one replicated adverse `ap_chain` m = 2 rank/connectivity deviation; see `REPORT.md`). The draft PR was opened as the task's first step (owner rule, 2026-11-16). Every number is `[pcc:unverified]`.

## Question
Do arithmetic-progression, doubling-chain or low-x target streams for prime-field index-calculus relation collection change the 2-core, the Markowitz elimination cost, the singular-value profile or the co-occurrence spectral gap of the relation matrix relative to iid targets and matched random matrices, with planted structured matrices as positive controls?

## Mechanism
See the lead brief reproduced in `PROTOCOL.md` (hypothesis, exact instances, reference arms, success and stop conditions, falsifier, cost boundary). `SEEDS.json` freezes every seed before any measurement.

## Standing
Public synthetic toy instances only (ordinary non-special curves unless a CM control is named). Every number in this directory is an unverified assertion tagged `[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted unless the commit carries a coordinate-input evaluator. No sub-rho, ECDLP-breakthrough or NIST-size claim is made or implied.

## Contents
- `PROTOCOL.md`, `SEEDS.json` — frozen before any measurement (commit `361a34ffd1`).
- `native/correlated-la/` — zero-dependency Rust instrument (`cargo test --release`: 19 tests; clippy `-D warnings`). Run:
  `taskset -c 20 native/correlated-la/target/release/correlated-la --manifest SEEDS.json --out results/primary/results-summary.json --panel primary --replay-check`.
- `results/primary/`, `results/confirm/` — summaries, per-matrix `cells.jsonl`, replay receipts, figures; `results/addendum/` — post-hoc component diagnostic.
- `lean/RelationMatrix.lean` — peeling lemma and Markowitz first-step identity (0 sorry, proof-gate PASS).
- `REPORT.md` — results, controls, decision, next tests.
