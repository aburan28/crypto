# Lane runbook (dual-language)

Seventy-sixth m=6-lane artifact.  Refresh of RUNBOOK.md from
its v16 vintage to the current v62 / post-v66-v74 reality:
9 steps (not 8), 8 internal rust_runner gates (not 5),
audit-db refreshed implicitly, --locked enforcement on
build/test, MSRV 1.87 declared, Cargo.lock tracked, all the
post-v23 parity fixes preserved.

This artifact extends the documentation-only side of the lane
without touching `src/run_runbook.py` (which is the canonical
source of truth).

## Usage

```bash
python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
```

The script also reads its own working directory from
`os.path.dirname(__file__)` (post-v69 path-fix), so it works
in any clone vendor, not the original developer's `/Volumes/...`.

## What it does (post-v66-v74, 9 steps in deterministic order)

1. `factor_base_scaling` -- `run_scaling.py`  
   Per-row B<->|V| sweep at p <= 53.
2. `toy_catalog_small_B` -- `run_toy_catalog.py`  
   Toy index calculus on each catalog row (small B=10).
3. `toy_catalog_uniform_B` -- `run_toy_catalog_uniform.py`  
   Toy index calculus on each catalog row (uniform-min B).
4. `per_curve_dashboard` -- `run_per_curve_dashboard.py`  
   Per-curve cost dashboard aggregator.
5. `cost_envelope` -- `run_cost_envelope.py`  
   Campaign-scale cost envelope projection.
6. `decoder_baby_giant` -- `run_decoder_baby_giant.py`  
   Decomposition-engine candidate (baby-giant on 2-tuples;
   measured negative in v11 + v50; kept as honest-negative
   experiment).
7. **`python_unit_tests`** (post-v45) -- pytest against `tests/`.  
   25 tests across 4 files (`test_python_core.py` v44,
   `test_catalog_fixture.py` v46, `test_catalog_convention.py`
   v49, `test_aggregate_schema.py` v56).
8. **`rust_runner`** -- Rust port.  
   The step internally runs **8 sequential gates**:
     - (1) `cargo build --release --locked`
     - (2) `cargo test --release --locked`
              (14 lib + 8 bin + 5 agg + 7 fixture + 3 conv
              + 12 public_api_smk + 9 external_consume = 58 tests)
     - (3) `cargo clippy --release --no-deps --all-targets
              --locked -- -D warnings`
     - (4) `cargo fmt --check`
     - (5) `cargo bench --no-run`
     - (6) `cargo doc --release --no-deps`
     - (7) `cargo audit` (no --no-fetch; no --fetch; uses
              implicit fetch on first use; falls back to
              `audit_skipped: True` if cargo-audit not on PATH)
     - (8) `./target/release/run_toy_catalog`
              (writes per-row JSONs to
              `research/cuberoot_fp_m6_20261206_rust/runs/`)
   All 8 must pass for the step to declare `ok`.  When any of
   the 8 inner gates flap non-zero, the `rust_runner` step
   returns `status=partial` and `failing_gate=<gate_name>`
   (post-v72) surfaces the offending subprocess.
9. `python_vs_rust_comparison` -- cross-language.  
   `cmp_python.py` reads both runners' outputs and writes
   `python_vs_rust_comparison.json` (byte-field parity check
   post-v22 + post-v23 shadowing-bug fix).

Each step is verified [pcc:unverified]: script returns 0,
expected outputs exist, JSONs parse.  Total wall clock:
~1 s on a hot build cache; ~5 min on cold cache (CI).

## Runbook script exit code (post-v67)

After v67, the script propagates failure:  `sys.exit(0)` if
`summary.all_steps_ok and rust_runner_step.run.status == 'ok'`,
`sys.exit(1)` otherwise.  This makes the upstream
`8 sequential gates (runbook)` workflow step fail first
when an inner gate flaps.  Before v67, the script always
exited 0 and the workflow's downstream
`assert rust_runner.run.all gates pass` step caught
the discrepancy.

## Output (post-v68/v72)

`runs/runbook_verification.json` with:

- `summary`: counts (steps_run, all_steps_ok, etc.).
- `rust_runner_step`: structured result of step 8, including
  `failing_gate` (post-v72), `failing_gate_returncode`,
  `failing_gate_stderr_tail` (post-v72).
- `comparison_step`: structured result of step 9.
- `results`: per-step `{step, kind, description, run, outputs}`.

## Outcome (last run on the lane branch, post-v74)

```
$ python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
[runbook] running factor_base_scaling (python)...
[runbook] running toy_catalog_small_B (python)...
[runbook] running toy_catalog_uniform_B (python)...
[runbook] running per_curve_dashboard (python)...
[runbook] running cost_envelope (python)...
[runbook] running decoder_baby_giant (python)...
[runbook] running python_unit_tests (python_unit_tests)...
[runbook] running rust_runner (rust_runner)...
[runbook] running python_vs_rust_comparison (python_vs_rust_comparison)...
wrote .../runs/runbook_verification.json
{
  "steps_run": 9,
  "all_steps_ok": true,
  "all_outputs_present": true,
  "all_outputs_json_ok": true
}
exit_code 0
```

All 9 steps pass locally.  All 9 steps + 8 internal rust
gates pass in CI on a fresh checkout
(see PR #7285 eight-gate-runbook pass @ 4m57s, post-v74).
The Rust port reaches verified_eq [pcc:unverified] on 7 / 7
rows; the cross-language comparison returns
`n_match_verdict: 7 / 7` [pcc:unverified].

## CI integration

`.github/workflows/m6-lane-8-gate-runbook.yml` re-runs the
9-step runbook's 8 internal gates on every lane PR.  Post-v66-
v74, the workflow runs clean (auto-merge succeeds without
admin override on both push and PR triggers).

## Benchmark regression check (post-v82+v86)

CI runs an additional step AFTER the 8 sequential gates:

```
- name: bench regression check (post-v82)
  shell: bash
  working-directory: ${{ github.workspace }}/research/cuberoot_fp_m6_20261206
  run: |
    set -euo pipefail
    python3 src/run_bench_compare.py
```

The script (`research/cuberoot_fp_m6_20261206/src/run_bench_compare.py`):

- Reads `runs/bench_baseline.json` (post-v86, baseline values are
  `max(local-Apple-silicon, CI-gh-hosted-ubuntu)` per bench,
  rounded up to nearest whole nanosecond; documented in the
  JSON's `_comment` field).
- Runs `cargo bench --bench cuberoot_fp_m6` (chronometrically
  measures the 8 Criterion benches).
- Parses `target/criterion/<bench>/new/estimates.json` for each.
- Computes `diff_pct = (actual - baseline) / baseline * 100`.
- Exits 1 if any bench has `diff_pct > +75` (2x slowdown is
  `+100%`; ±75% absorbs shared-tenant gh-hosted-CI noise while
  still flagging real per-PR regressions).

Performance gains (negative `diff_pct`) NEVER fail.  The
check is applied AFTER `cargo bench --no-run`'s compile-validity
step inside the rust_runner gate, so compilation-failure fast-
paths still work; the regression check only measures time.

### How to update the baseline

When a bench legitimately changes (LLVM upgrade that constant-
folds a loop, intentional algorithmic change, host-architecture
pivot), update `runs/bench_baseline.json` and re-run locally:

```
$ python3 src/run_bench_compare.py
... bench comparison ...
regression check: OK
```

If the regression check is gating too often on CI noise, bump
`TOLERANCE_PCT` in `run_bench_compare.py` (current: `75`).

## Hardware / tools required

- Python 3.x (with pytest >= 7 -- installed in CI by the
  workflow post-v69).
- rustc with `cargo`, MSRV `1.87` declared in `Cargo.toml`,
  rustup components `rustfmt` + `clippy` pinned in
  `rust-toolchain.toml`.
- cargo-audit `^0.23` (post-v74; pinned in workflow).
- Network access (cargo-audit fetches the RustSec advisory-db
  implicitly on first invocation).

## Cross-toolchain compatibility (post-v35)

The lane passes all 9 runbook steps under both Homebrew
rustc 1.93.1 and rustup-stable rustc 1.100.0.

## Honest scope

- This artifact is a **harness**, not an experimental
  contribution.  Lane's m=6 decomposition-engine target
  stays OPEN.
- Runner does the SAME Python and Rust scripts; no new
  algorithm is exposed.  The value is single-command
  reproducibility across both implementation languages.

## Pointer index (post-v66-v74)

- `LANE_DONE.md` -- engineering-arc summary, refreshed v64.
- `LANE_STATE.md` -- chronological stack, refreshed v63.
- `CHANGELOG.md` -- chronological reference index (rust port),
  refreshed v61.
- `STATUS.md` -- single source-of-truth status (rust port),
  refreshed v62.
- `docs/session-logs/2026-12-07.md` -- session log, refreshed
  v75.
- `research/cuberoot_fp_m6_20261206_rust/CHANGELOG.md` --
  Rust port chronological reference (mirror of repo file).
