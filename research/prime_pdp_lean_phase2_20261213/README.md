# Lean phase 2 + per-target processes: 2^48 density gap closed

Task T-670, 2026-12-13. Cold lane: ... -> #8083 -> this.

The 2^48 rung of PR #8083 reported density 0.90: the missed target needed
the phase-2 rebuild (~30GB peak with witness Vecs), which the system-level
OOM killer took under shared load. This closes the gap:

- **Lean phase 2**: index tuples instead of witness Vecs (~half the
  footprint, no per-state heap allocation); witnesses reconstructed on hit;
  rule chain and exact verification unchanged.
- **Per-target fresh processes** (LADDER_TARGET + LADDER_MERGE): each target
  in its own process, so no allocator accumulation across rebuilds.

Result: **2^48 density 1.00**, every witness re-checked by exact group law;
the phase-2 target (429M adds, ~13GB peak) ran safely in its own process;
targets 0/1/2/9 bit-identical to the phase-1-only run (path untouched).
20/20 tests; deterministic.

- `REPORT.md` — design, declared verification, per-target table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — raw-result-lean.json + per-target JSONL.

All values group-addition units, `[pcc:unverified]`. Frontier next: 2^52.