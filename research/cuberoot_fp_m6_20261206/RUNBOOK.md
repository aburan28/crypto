# Lane runbook

Tenth m=6-lane artifact.  A single Python script (`src/run_runbook.py`)
that reproduces the m=6 lane end-to-end and writes a verification
JSON.  This is the campaign tracker's reproducibility entry point.

## Usage

```bash
python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py
```

Output: `runs/runbook_verification.json` with step-by-step pass/fail.

## What it runs

| step | script | what it does |
|---|---|---|
| 1. factor_base_scaling | `run_scaling.py` | per-row `B ↔ |V|` sweep |
| 2. toy_catalog_small_B | `run_toy_catalog.py` | toy on each row, fixed `B = 10` |
| 3. toy_catalog_uniform_B | `run_toy_catalog_uniform.py` | toy on each row, uniform-min `B ≤ p` |
| 4. per_curve_dashboard | `run_per_curve_dashboard.py` | dashboard aggregator |
| 5. cost_envelope | `run_cost_envelope.py` | campaign projection at `p = 2^128` |
| 6. decoder_baby_giant | `run_decoder_baby_giant.py` | baby-giant 2-tuple decomposition engine attempt |

Each step is checked: the script returns 0 + the expected JSON
output files exist + they parse cleanly.

## Verification JSON

`runs/runbook_verification.json`:

```
{
  "summary": {
    "steps_run": 5,
    "all_steps_ok": <bool>,
    "all_outputs_present": <bool>,
    "all_outputs_json_ok": <bool>
  },
  "results": [
    {
      "step": "factor_base_scaling",
      "description": "...",
      "run":     {"status": "ok", "returncode": 0, "elapsed_seconds": 0.023, ...},
      "outputs": [<files>]
    },
    ...
  ]
}
```

## Current state

`all_steps_ok: true`, `all_outputs_present: true`, `all_outputs_json_ok: true`.

Total reproducer wall clock: ≈ 0.13 s.

## Honest scope

This artifact is a **reproducibility harness**, not an experimental
contribution.  It runs the lane's existing scripts in order.  It
does not advance the cube-root decomposition engine, which remains
unimplemented (see `OPEN_TARGET.md`, `RFC.md`).
