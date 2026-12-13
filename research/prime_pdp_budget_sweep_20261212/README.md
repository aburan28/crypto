# Cap-insensitive both-lazy via phase-1 budget selection

Task T-664, 2026-12-13. PR #8059. Cold lane: #7898 -> #7899 -> #7910 -> #7923 -> #8022 -> this.

**Breakthrough: the 1M-step phase-1 budget makes both-lazy the uniform cold
winner across 2^24..2^40.** It recovers the rung-2 win the 300k feasibility
budget had flipped (1,844,204 vs right-lazy 4,669,129 -- 2.5x under), keeps
the rung-3 worst case bounded (3202s vs 5213s uncapped), and leaves rung 1
unchanged. The 2M budget degrades rung 2 again -- the budget-cost curve is
not monotone; 1M is the measured sweet spot.

- `REPORT.md` — design, declared falsification target, sweep table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20, `PHASE1_BUDGET=1000000 cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic at the 1M budget).
- `pipeline.svg` — visual summary.

All values group-addition units, `[pcc:unverified]`. Next measurement: the
`r_seen` hash-set optimization (wall-time only; counted additions unchanged).