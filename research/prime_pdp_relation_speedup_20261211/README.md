# Prime-field PDP relation-finding cost reduction

Task T-201, 2026-12-11. PR #7876.

Direct search for a drastic cost reduction in prime-field point-decomposition relation finding,
excluding external asymptotic papers. The study measures dilation/shift box selection, cheap
coordinate-only predictors, and a precomputed batch decomposition table, all with first-hit search
and exact group-law checks.

- `REPORT.md` — mechanisms, matched measurements, falsification, and the remaining gap.
- `native/` — Rust crate; `cargo test --release` 11/11, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON and complete console output.
- `pipeline.svg` — visual summary.

Result: no drastic single-target reduction found. Box selection changes coverage but selection cost
or overfitting dominates; centered predictors give only small inconsistent first-hit changes. The
batch table wins some small m=3 panels and loses others; per-entry setup averages are not treated as
gains. Toy tier only; `[pcc:unverified]`.
