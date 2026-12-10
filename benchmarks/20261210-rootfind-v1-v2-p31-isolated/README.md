# Prime-field rootfinder v1 vs v2, frozen p31 control — isolated (2026-12-10)

The formal paired A/B of the custom prime-field rootfinder's production
pipeline on the frozen p31 control (p = 2^31−1, y² = x³−3x+21,
r = 2147487637, factor base A = 640, incremental-gauss, seed 20261126,
one target per repeat):

- arm v1 = `rootfind-floor-batch-v1:m=3` + `walk-prime-batch-8` (incumbent)
- arm v2 = `rootfind-floor-batch-v2:m=3,threads=8` + `walk-prime-batch-256`

Run under `tools/isolated_bench.py run --cpus 2-11,34-43 --max-other-cpu 4
--settle 5` on the shared Threadripper PRO 9975WX at host load 3.0; the
conditions record marks the run `contended: false`. Interleaved ABAB
rounds, 5 repeats per arm per round. Every run recovered and verified
scalar 20261127 in both arms.

Full-method wall medians: v1 43.03 ms, v2 22.98 ms → **1.87x**; relations
26.81 → 8.36 ms (3.21x); prepare 12.02 → 10.44 ms. Charged `S` per target
unchanged; the trial stream differs (256 vs 8 walk lanes), as documented
for the identity.

`chart.svg` / `chart.png` / `chart.pdf` render `chart-data.csv` with the
Cairo generator in `research/rootfind_runtime_reduce_20261210/chart.rs`.

Source of truth: `research/rootfind_runtime_reduce_20261210/` (working
log, study README, raw run records). Classification: engineering
throughput on the generic-decomposition track. `[pcc:unverified]`
