# Close the 2^52 density at the full 400M budget

Task T-672, 2026-12-13. PR #8089. Cold lane: ... -> #8088 -> this.

2^52 density closed at **1.00** (10/10 targets, every witness re-checked by
exact group law) with per-target fresh processes at the 400M-step budget.
All nine phase-1 targets bit-identical to the 200M run (budget moved only
the missed target, as declared); target 6 found at 717223835 adds, matching
the isolated measurement of PR #8088. 20/20 tests; deterministic.

- `REPORT.md` — design, declared verification, per-target table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — raw-result-lean.json + per-target JSONL.

All values group-addition units, `[pcc:unverified]`. Next frontier: 2^56.
