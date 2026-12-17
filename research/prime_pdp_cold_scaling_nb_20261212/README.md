# Scale the PDP cold mechanisms to 2^32..2^40 without order counting

Task T-545, 2026-12-12. PR #8022. Cold lane: #7898 -> #7899 -> #7910 -> #7923 -> this.

The exact O(p) prime-order enumeration stopped the previous ladders. This
study drops the order-counting requirement (the cold-mechanism cost claims do
not need a prime-order group; the rank and rho claims did): arbitrary
non-singular curves, Hasse-bound boxes, density-1 regime.

Results: the ladder reaches 2^40 with density 1.00 at every rung. The
winner is not uniform: both-lazy at 2^32 (398653 vs full 1867644) and at
2^40 (18564759, table arms behind the memory guard), right-lazy at 2^36
(4669129 vs both-lazy 5533421) -- the rung-2 flip is cap-sensitive and
recorded as a measurement. A 300k-step phase-1 budget with the complete
phase-2 fallback bounds the both-lazy worst case that exceeded the run
budget uncapped (one 2^40 target at 5213s). Budget-aware target counts
(50/10/5) and named scan/memory gaps for the dominated or infeasible arms.

- `REPORT.md` — design, declared falsification target, rung table, decision.
- `native/` — Rust crate; `cargo test --release` 20/20, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values group-addition units, `[pcc:unverified]`.