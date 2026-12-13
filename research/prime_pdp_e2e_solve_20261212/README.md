# End-to-end prime-field PDP solve

Task T-246, 2026-12-12. PR #7896. Lane: PR #7876 -> PR #7887 -> PR #7889 -> this.

The full-rank split-table relation source is now an end-to-end solve
component: 200 relations at rank 30/30, then 3766 held-out targets recovered
and verified two ways (all of them), priced against a matched rho reference
on the same targets: e2e total 56060 group additions vs rho 400325, ratio
0.140 (warm). Cold single target favors rho (~106 adds vs ~4391 one-time).

- `REPORT.md` — design, declared falsification target, ledger, decision.
- `native/` — Rust crate; `cargo test --release` 17/17, `cargo run --release` all hard checks pass.
- `native/runs/` — raw JSON (deterministic across runs).
- `pipeline.svg` — visual summary.

All values toy tier, group-addition units, `[pcc:unverified]`.