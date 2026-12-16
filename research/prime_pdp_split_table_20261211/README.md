# PDP split-state table construction

Task T-218, 2026-12-12. PR #7887. Follow-up of PR #7876.

Batch decomposition table built as two half-depth DP state tables with exact
witnesses: construction states 404+404 vs the DP builder's 3966 saturated
states on the p=4093 prime-order fixture (construction additions 1680 vs
94080), found set equal to the DP table's on every measured fixture, all
witnesses verified by group law, and matched total-workload wins at every
measured target count N <= 2048 (ratios 0.023-0.728). No full-rank cell, so
the table stays a relation diagnostic, not a solver-ready source.

- `REPORT.md` — mechanism, declared falsification target, panels, decision.
- `native/` — Rust crate; `cargo test --release` 14/14, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values toy tier, group-addition units, `[pcc:unverified]`.