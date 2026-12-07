# Lane runbook (dual-language)

Sixteenth m=6-lane artifact.  The runbook script (`src/run_runbook.py`)
is the campaign tracker's reproducibility entry point: a single command
that re-runs every artifact's script and verifies [pcc:unverified] expected outputs.

This artifact extends the runbook from a **Python-only** harness to a
**Python + Rust + cross-language comparison** harness.  When the lane
branch was reset, this runbook script (committed in PR #7084) was
missing; we restore it from `origin/main` and update it here.

## Usage

```bash
python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
```

## What it does

Eight steps in deterministic order:

1. `factor_base_scaling` — `run_scaling.py`  
   Per-row B↔|V| sweep at p ≤ 53.
2. `toy_catalog_small_B` — `run_toy_catalog.py`  
   Toy index calculus on each catalog row (small B=10).
3. `toy_catalog_uniform_B` — `run_toy_catalog_uniform.py`  
   Toy index calculus on each catalog row (uniform-min B).
4. `per_curve_dashboard` — `run_per_curve_dashboard.py`  
   Per-curve cost dashboard aggregator.
5. `cost_envelope` — `run_cost_envelope.py`  
   Campaign-scale cost envelope projection.
6. `decoder_baby_giant` — `run_decoder_baby_giant.py`  
   Decomposition-engine candidate (baby-giant on 2-tuples).
7. `rust_runner` — Rust port.  
   The step internally runs five sequential gates:
     - `cargo build --release`
     - `cargo test --release` (14 lib + 8 bin + 1 doc-test)
     - `cargo clippy --no-deps --all-targets -- -D warnings`
     - `cargo fmt --check`
     - `./target/release/run_toy_catalog` (writes
       per-row JSONs to `research/cuberoot_fp_m6_20261206_rust/runs/`)
   All five must pass for the step to declare `ok`.
8. `python_vs_rust_comparison` — cross-language.  
   `cmp_python.py` reads both runners' outputs and writes
   `python_vs_rust_comparison.json` (byte-field parity check post-v22).

Each step is verified [pcc:unverified]: script returns 0, expected outputs exist,
JSONs parse.  Total wall clock: ~1 s with the runbook gate stack
cargo-build/test/clippy/fmt/run [pcc:unverified].

## Output

`runs/runbook_verification.json` with:

- `summary`: counts (steps_run, all_steps_ok, all_outputs_present, all_outputs_json_ok).
- `rust_runner_step`: structured result of step 7.
- `comparison_step`: structured result of step 8.
- `results`: per-step `{step, kind, description, run, outputs}`.

## Outcome (last run on the lane branch)

```
{
  "steps_run": 8,
  "all_steps_ok": true,
  "all_outputs_present": true,
  "all_outputs_json_ok": true
}
```

All 8 steps pass.  The Rust port reaches `verified: 7 / 7` [pcc:unverified] rows; the
cross-language comparison returns `n_match_verdict: 7 / 7` [pcc:unverified].

## Honest scope

- This artifact is a **harness**, not an experimental contribution.
- Lane's m=6 decomposition-engine target stays OPEN.
- Runner does the SAME Python and Rust scripts; no new algorithm
  is exposed.  The value is single-command reproducibility across
  both implementation languages.
