# Committed subset of the prime-field cube-root threshold study

This directory is the committed core of the local study tree
`research/prime_cube_threshold_20261207` (2026-12-07 to 2026-12-09). The
local working tree is about 31 GB: it contains Lean toolchains, the pinned
`con-leche` checker checkout, compiled `.olean` and `.export` files, upstream
vendor trees, and raw run logs. Those are not part of this branch.

## What is committed

- The primary report, `README.md`, and the audits it links to:
  `ROUND_COST_AUDIT.md`, `SINGULAR_PATH_REPAIR.md`,
  `V2_COUNTING_STATEMENT_AUDIT.md`, `FIXED_COVERAGE_AUDIT.md`,
  `GENERATION_BOUND_AUDIT.md`, `UPSTREAM_CI_AUDIT.md`, and
  `LEAD_ASSESSMENT.md`.
- The row-sum obstruction and pinned `multRow` link:
  `row_sum_obstruction.lean`, `row_multiplicity_link.lean`, and their
  receipts and axiom logs.
- The flagged comparison-dispatch bridge:
  `a0_isolated_replay_20261209/flagged_compare_dispatch.lean`, its guard
  scripts, final and axiom receipts, the SHA-256 manifest, and the small
  run logs.
- The native bounded singular-round detector:
  `singular_path_native/Cargo.toml`, `singular_path_native/Cargo.lock`,
  `singular_path_native/src/main.rs`, `singular_path_native_receipt.json`,
  and `singular_path_native_run_0.log`.
- The earlier Python controls and their receipts, retained as historical
  provenance: `singular_path_control.py`, `singular_path_control.json`,
  `singular_path_control_initial.json`, `singular_path_capped_control.py`,
  `singular_path_capped_control.json`.
- The small receipts, manifests and logs referenced by the committed
  audits. Every committed evidence file is below 64 KiB.

## Omitted heavy artifacts

The following raw artifacts remain in the local working tree and are not
committed, because each exceeds the repository's 64 KiB data-file limit.
The digests let a local copy be checked:

| path | bytes | SHA-256 |
|:--|--:|:--|
| `v2_counting_leaf_guard_0.log` | 576,979 | `3459477aea7fd5a7cb2f9a3e91b37ff9fb93ac5a4ad1ed0bb3cf71a8a223a3ac` |
| `lean_comparator_rss_2.log` | 576,936 | `ac2a773ec4b60476451b1f6ba348c92d85235d5dee2f2de86bfb3b9a5683817d` |
| `lean_l104_resume.log` | 575,742 | `de0028f53674ca38c443211b3f0f4e2a2580c045b4a7c80b13f7ca7ed1454a4e` |
| `v2_counting_guard_0.log` | 574,159 | `78325e9d8d4391fd1b421dad416ae994bb31912458dcf60f354c09fb70ba0793` |
| `kaarelson_v2.txt` | 278,131 | `8426cb1f6edbf0ca011e490f1aa4c804404538ad13e436a182140738864c0973` |
| `kaarelson_v2.pdf` | 791,782 | `eacf5acb66cedbd7eb656580322c9770d72f47ad6d95412e3d4e5c87309f696d` |

`kaarelson_v2.pdf` is the pinned upstream preprint
(`kaarelkaarelson/fast-ecdlp` at
`d1deb5abe008e981206ed58cbd83012b6afc3740`); `kaarelson_v2.txt` is an
extracted-text convenience copy. Cite the upstream PDF for the paper's
statements.

One small sibling link target is also absent because it belongs to another
untracked study: `../prime_field_leads_20261207/README.md`. The other
cross-study links in the audits resolve to files already tracked on
`main`.

Nested checkouts and toolchain sources are likewise absent:
`a0_isolated_replay_20261209/conleche_official_e43/**` (the pinned official
checker at `e43b32ccf03c6528d4cb4802bbd9f340377692e4`),
`a0_isolated_replay_20261209/research/**` (the nested tensor/boolean study
tree), `upstream_fast_ecdlp/**` (the pinned preprint Lean project), and
`lean-4.35.0-linux/**` / `lean-4.36.0-linux/**` (the toolchains). The
committed guard receipts record the exact commands and resource limits used
with those checkouts.

## Reproduce the native control

```sh
cd research/prime_cube_threshold_20261207
CARGO_TARGET_DIR=/tmp/singular_target cargo test --release \
  --manifest-path singular_path_native/Cargo.toml
CARGO_TARGET_DIR=/tmp/singular_target cargo run --release --quiet \
  --manifest-path singular_path_native/Cargo.toml \
  > singular_path_native_receipt.json 2> singular_path_native_run_0.log
```

The receipt is deterministic (SplitMix64, master seed 7). The Lean checks
use the pinned `con-leche` checkout
`e43b32ccf03c6528d4cb4802bbd9f340377692e4` and Lean 4.36.0; the guard
scripts in `a0_isolated_replay_20261209/` record the exact command,
resource limits and peak RSS.

## Scope

The report is conditional and partly negative. The dispatch bridge is
kernel-checked under the observed exit-0 run; the row-sum obstruction is
kernel-checked; the native detector is a small abstract control over
`F_7057`, not a curve transcript and not a proof of the paper's `W″`
probability bound. The paper's expected-cost composition and finite
crossover remain open as described in `README.md` and
`ROUND_COST_AUDIT.md`.
