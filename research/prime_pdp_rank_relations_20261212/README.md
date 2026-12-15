# PDP rank-preserving relation generation

Task T-223, 2026-12-12. PR #7889. Follow-up of PR #7887 and PR #7876.

The prior studies' missing full-rank cell was a subgroup-size bottleneck,
not a table defect: on the p=4093 prime-order fixture (whole group is the
prime subgroup, n=3967), subgroup-targeted split-table queries decompose
3966/3966 targets and the relation matrix reaches rank 30/30 over the
factor-base columns, with every witness re-checked by exact group law.
Counted cost: 1680 construction additions, 50614 query additions, 46648
lookups. On the small batch curves full rank is structurally out of reach
(rows < cols, or dependent exponent vectors); both failure modes measured.

- `REPORT.md` — hypothesis, declared falsification target, panels, decision.
- `native/` — Rust crate; `cargo test --release` 15/15, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values toy tier, group-addition units, `[pcc:unverified]`.