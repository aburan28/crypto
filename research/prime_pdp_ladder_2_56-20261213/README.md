# Extend the no-order-counting ladder to 2^56

Task T-673, 2026-12-13. PR #8090. Cold lane: ... -> #8089 -> this.

The frontier moves to 2^56 (p=72057594037928017, b=65536) and stops at the
machine's safe-memory operating point: **density 0.10 at the 200M budget**
(1/10 found, every witness re-checked by exact group law). The 500M budget
is characterized as blocked under shared-machine load (machine at 74GB used
/ 16GB available): both the growth history (~29GB peak) and the pre-
reserved one-table history (~15GB peak) were killed by the system-level
OOM; the cgroup cap (44GB) was never binding. Named gaps: table arms
(~1.9G-state left space), phase-2 rebuild (~1.9G states), 500M budget
(load-conditional), on-demand scan budget.

- `REPORT.md` — design, declared falsification target, measurements, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — raw JSON at the safe operating point.

All values group-addition units, `[pcc:unverified]`. The mechanism ladder
ends here for this machine; the next substantive gap is the rank closure at
2^32.
