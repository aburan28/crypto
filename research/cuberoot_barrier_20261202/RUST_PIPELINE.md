# Rust-only active pipeline

The active checks for the review correction and the `tw >= b/2` proof are Rust
binaries in `crates/hashed-ecdl-tensor/src/bin/`:

| check | binary | output |
|---|---|---|
| S4 / collinearity M31 control | `semantic-control` | `semantic_control_rust.log` |
| fixed-bipartition ranks | `rank-check` | `rank_check_rust.log` |
| b=8/12 separator audit | `separator-audit` | `separator_audit_b8_rust.log`, `separator_audit_b12_rust.log` |

Run them with:

```
cargo run --release --bin semantic-control
cargo run --release --bin rank-check
cargo run --release --bin separator-audit -- results/seps/rows_b8.json
```

The Lean audits (`Lopsided.lean` + `audit.lean`) are unchanged and separate
from the Rust pipeline.

## Historical scripts

`torsion3_check.sage` and `theta_mobius_check.py` (with their `.log` files)
are the initial sanity checks for the 3-torsion/3-isogeny and theta closures.
They are retained as historical outputs only; the closures are theorem-level
arguments, and the active pipeline does not call Python or Sage. No new
Python/Sage scripts are added.
