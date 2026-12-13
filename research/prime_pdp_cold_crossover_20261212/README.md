# Cold-mechanism crossover map

Task T-269, 2026-12-12. PR #7899. Cold lane: PR #7898 -> this.

Four-mechanism winner grid over box size and target density on the p=4093
prime-order fixture (m=4, b in {8..30}, 200 matched targets per cell):
full split table wins below the crossover (b<=20, density <=0.295), both-lazy
bounded wins above it (b>=25, density >=0.960); on-demand is dominated
throughout. The two-point prediction (lazy wins for density > ~0.39) is
confirmed on 6/6 cells, 0 refuted. m=2 boundary: full and right-lazy tie,
both-lazy loses. All witnesses re-checked by exact group law.

- `REPORT.md` — design, declared falsification target, grid, decision.
- `native/` — Rust crate; `cargo test --release` 20/20, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values toy tier, group-addition units, `[pcc:unverified]`.