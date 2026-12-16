# Extend the no-order-counting ladder to 2^52

Task T-671, 2026-12-13. PR #8088. Cold lane: ... -> #8083 -> #8087 -> this.

The frontier moves to 2^52 (p=4503599627370517, box b=32764):

- **Density 0.90 at the 200M-step budget**, every found witness re-checked
  by exact group law; the deviation is reported per the declared
  falsification target.
- **Budget frontier**: the missed target (6) is found in isolation at a
  400M-step budget (717M adds, ~239M steps) -- density 1.00 is reachable
  at 2^52 with 400M.
- **Lean scanned-right history**: one HashMap<Pt, u64> with packed indices
  (~48B/entry vs ~136B) kept the 200M-budget history near ~10GB; the first
  attempt was killed by the system-level OOM under shared load. Semantics
  unchanged (same history, same complement check, same counted adds).
- Named gaps: table arms (~472M-state left space), phase-2 rebuild
  (~38-45GB even lean), on-demand scan budget.

- `REPORT.md` — design, declared falsification target, per-target table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — raw JSON (deterministic at fixed budget).

All values group-addition units, `[pcc:unverified]`. Next: close the 2^52
density at the full 400M budget.