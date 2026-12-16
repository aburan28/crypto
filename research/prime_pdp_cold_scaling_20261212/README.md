# Scale the PDP cold mechanisms to larger prime fields

Task T-285, 2026-12-12. PR #7910. Cold lane: PR #7898 -> #7899 -> this.

Scaling ladder p in {2^16..2^22} with coverage-regime boxes: the split
table's below-DP property holds on every rung (31x..222x fewer states,
77x..1127x cheaper construction than the DP builder); the cold-mechanism
winner map transfers to scale at density 1.00 (both-lazy wins, 5218 vs
29377), but the map's 0.39 density threshold is box-size-specific — at
densities 0.46..0.50 the full table still wins. The coverage assumption
"b ~ n^{1/4} gives density ~1" was tested and falsified (measured 0.32..0.50).
All witnesses re-checked by exact group law.

- `REPORT.md` — design, declared falsification target, rung table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values group-addition units, `[pcc:unverified]`.