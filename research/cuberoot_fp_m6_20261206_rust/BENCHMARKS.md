# Criterion micro-benchmarks (m=6 lane)

The Rust port (`research/cuberoot_fp_m6_20261206_rust/`) ships a
Criterion 0.8 benchmark suite at `benches/cuberoot_fp_m6.rs`.
Run with:

```bash
cd research/cuberoot_fp_m6_20261206_rust
cargo bench --release --bench cuberoot_fp_m6
```

The runbook's `rust_runner` step (`cargo bench --no-run`) verifies
[pcc:unverified] that the harness compiles (gate 5) but does NOT
execute Criterion's ~80 s measurement loop, which would dominate
the runbook wall clock.

## Empirical measurements

(Apple silicon, rustc 1.93.1, `opt-level = 3`, sample size 100
each with 3 s warm-up):

| Bench                         | Time / iter        |
|-------------------------------|--------------------|
| `bsgs_log_F19`                | ~     2 ns         |
| `cube_root_envelope_F47`      | ~     5 ns         |
| `qr_sqrt_F47`                 | ~    28 ns         |
| `qr_sqrt_F53`                 | ~    73 ns         |
| `add_F19`                     | ~    53 ns         |
| `scalar_F19`                  | ~   257 ns         |
| `cbrt_u64_u64MAX`             | ~    64 ns         |
| `build_factor_base_F53`       | ~ 11,733 ns (~ 12 us) |

## Notes

- These are toy-scale (p <= 53). The relative ordering is the
  cost-model signal; absolute numbers are sub-microsecond.
- `bsgs_log_F19` is table lookup-driven (the baby-step table is
  populated once); the 2 ns number is its asymptotic-lookup cost.
- `build_factor_base_F53` is the dominant cost at p=53 because
  it iterates `[2, p)` and runs Tonelli-Shanks for each; the cost
  is roughly linear in p.
- The bench harness compiles under both Homebrew rustc 1.93.1
  and rustup-stable rustc 1.100.0.

## Honest scope

- Toy-scale only; not a campaign-scale benchmark.
- Numbers are point estimates without statistical significance
  bounds printed inline; run `cargo bench -- --output-format
  bencher` for the full bencher-format output.
- Lane's m=6 decomposition-engine target stays OPEN.
