# Cold single-target PDP decomposition cost

Task T-253, 2026-12-12. PR #7898. Lane: PR #7876 -> #7887 -> #7889 -> #7896 -> this.

Lazy split search (left half precomputed, right-half 2-sums generated on
demand, stop at the first verified hit) cuts the cold single-target PDP
decomposition cost from 1689 to 865 group additions on the p=4093 prime-order
fixture at density 1 (1.94x lower), on 200/200 matched targets, every
witness re-checked by exact group law. Follow-up: two table-free mechanisms
push below that -- on-demand 2+1+1 reaches 378 and both-lazy bounded reaches
303 (2.85x below right-lazy, 5.6x below the full split table); the miss case
still favors the full table. Direct first-hit k-SUM is dominated 29x.

- `REPORT.md` — mechanism, declared falsification target, panels, decision.
- `native/` — Rust crate; `cargo test --release` 19/19, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values toy tier, group-addition units, `[pcc:unverified]`.