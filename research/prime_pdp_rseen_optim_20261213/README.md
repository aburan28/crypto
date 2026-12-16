# r_seen hash-set optimization

Task T-668, 2026-12-13. PR #8082. Cold lane: ... -> #8059 -> this.

The linear `r_seen` scan in both-lazy phase 1 replaced with a hash index:
wall-time only, verified by byte-identical raw-result.json at the 1M budget
(sha256 177df365...). The rung-3 worst-case target dropped 191x (3202s ->
16.8s); the overall worst target 3202s -> 63.1s. 20/20 tests.

- `REPORT.md` — change, declared verification, decision.
- `native/` — Rust crate; `cargo test --release` 20/20.
- `native/runs/` — raw JSON (byte-identical to PR #8059's 1M run).

All values group-addition units, `[pcc:unverified]`.