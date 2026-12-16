# Extend the no-order-counting ladder to 2^44/2^48

Task T-669, 2026-12-13. PR #8083. Cold lane: ... -> #8059 -> #8082 -> this.

With the 191x wall drop removing the runtime bottleneck, the ladder reaches
2^44 and 2^48 (no order counting, density-1 Hasse-bound boxes):

- **2^44 (b=8188, 10 targets, all verified): right-lazy wins** -- 68,184,263
  cold vs both-lazy 71,183,767 vs full 132,529,221. This refines the
  uniform-winner framing of PR #8059: both-lazy is the uniform winner among
  *feasible* arms; right-lazy beats it once the table is constructible in
  memory.
- **2^48 (b=16380, 10 targets, all witnesses verified): both-lazy density
  0.90** at the 50M-step phase-1 budget with phase 2 skipped (the
  ~118M-state rebuild peaks ~30GB and the system-level OOM killer got it
  under shared load). The deviation from density 1.00 is reported per the
  declared falsification target; the missed target needs the memory-bound
  phase 2. Lean phase 2 (index tuples) plus a fresh process per target is
  the follow-up that closes it.
- Per-rung processes keep the allocator from carrying one rung's table
  memory into the next; the 60M/150M phase-2 caps bound the rebuild.

- `REPORT.md` — design, declared falsification target, measurements, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — per-rung raw JSON (deterministic at fixed budget/cap).

All values group-addition units, `[pcc:unverified]`.