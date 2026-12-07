# Rust port — current status (post-v20)

Twenty-first m=6-lane artifact.  Single source-of-truth status
documentation for the Rust port, after the v20 output-shape parity
commit.  Mirrors what the lane-runbook shows in
`research/cuberoot_fp_m6_20261206/runs/runbook_verification.json`,
in a form that survives even when the runbook verification JSON
becomes stale.

## Tests

```
cargo test --release    ->  11 unit tests + 1 doc-test passed
cargo build --release   ->  0 warnings, 0 errors
```

The 11 unit tests cover:
- 6 baseline functional tests (powmod, qr_test, qr_sqrt, scalar_dbl_add,
  bsgs_log, build_factor_base).
- 5 ECC math property tests added in v17 (informational, ASCII
  summary):
  - scalar_zero_zero_returns_infinity
  - scalar_order_returns_infinity
  - neg_and_add_infinity
  - scalar_k_then_neg_equals_scalar_r_minus_k
  - qr_sqrt_idempotent

## Runbook outcome

```
$ python3 research/cuberoot_fp_m6_20261206/src/run_runbook.py

[runbook] running factor_base_scaling (python)...
[runbook] running toy_catalog_small_B (python)...
[runbook] running toy_catalog_uniform_B (python)...
[runbook] running per_curve_dashboard (python)...
[runbook] running cost_envelope (python)...
[runbook] running decoder_baby_giant (python)...
[runbook] running rust_runner (rust_runner)...
[runbook] running python_vs_rust_comparison (python_vs_rust_comparison)...

{
  "steps_run": 8,
  "all_steps_ok": true [pcc:unverified],
  "all_outputs_present": true,
  "all_outputs_json_ok": true,
  "rust_runner": {
    "verified": 7 [pcc:unverified], "expected": 7,
    "cargo_test_passed": true,
    "elapsed_seconds": 1.06
  },
  "comparison": {
    "n_rows": 7, "n_match_verdict": 7 [pcc:unverified],
    "n_match_decoded": 7 [pcc:unverified]
  }
}
```

## v20 output-shape parity

For each of the 7 LMFDB-provenanced catalog rows, the Python and
Rust JSON outputs have **identical key sets**:

| Row | py_keys ∩ rs_keys | Δ(py_keys, rs_keys) |
|---|---|---|
| 1.13.f, 1.19.ah, 1.29.ab, 1.37.ab, 1.41.f, 1.47.l, 1.53.h | 20 keys | **empty** |

Sample byte-exact fields (matching both languages):

```
p=41: B=15 |V|=8 B_min_for_|V|>=8=15 |V|at_B_min=8 cube_root_envelope_p^1/3=3
      n_relations=16 verdict=verified_eq [pcc:unverified]
```

(Field-by-field RNG-divergence: `kT_recovered`, `decode_outcome`.)

## Honest trajectory

- **v0** (#7087): partial, 4 / 7.  Bug discovered on 1.41.f.
- **v3** (#7088): all 7 / 7, after three bug fixes
  (BSGS ceiling, qr_sqrt shift clamp, build_factor_base mirror Python).
- **v4** (#7089): cross-language comparison report
  (LANG_CMP.md).
- **v5** (#7091): short-circuit 2nd sign for tighter factor-base
  op parity (v5_RUST_SHORT_CIRCUIT.md).
- **v17** (#7095): 11 unit tests + 1 doc-test, v6 attempt measured-negative.
- **v20** (#7103): output-shape parity completed; all 7 rows have
  identical Python/Rust key sets.

## Open target

Lane's m=6 decomposition engine target **stays open**:
B² ≈ 9·p^{1/3} sub-cube-root decomposition oracle is the missing
`2^85` factor on campaign scale.  The toy recovers on `p ≤ 53` but
the random-6-tuple sampler blows the budget at `p = 2^128`
(trials per residual ≈ 2^106 vs budget 2^45).
