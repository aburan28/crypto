# Prime-field rootfinder v1 vs v2, frozen p31 control (2026-12-10)

Pinned, contended paired A/B of the custom prime-field rootfinder's
production pipeline on the frozen p31 control (p = 2^31−1,
y² = x³−3x+21, r = 2147487637, factor base A = 640, incremental-gauss,
seed 20261126, one target per repeat):

- arm v1 = `rootfind-floor-batch-v1:m=3` + `walk-prime-batch-8` (incumbent)
- arm v2 = `rootfind-floor-batch-v2:m=3,threads=8` + `walk-prime-batch-256`

Host: AMD Ryzen Threadripper PRO 9975WX (Zen 5, AVX-512+IFMA), shared with
other sessions (load ≈ 65 during the run; the run is marked contended).
Pinned `taskset -c 2-11`. Interleaved ABAB rounds, 5 repeats per arm per
round. Every run recovered and verified scalar 20261127 in both arms.

`chart.svg` / `chart.png` / `chart.pdf` render `chart-data.csv` (phase wall
medians and per-round full-method walls) with the Cairo generator in
`research/rootfind_runtime_reduce_20261210/chart.rs`.

The isolated paired A/B (`tools/isolated_bench.py`, other-CPU ≤ 4) follows
in the same branch and gets its own record and entry.

Source of truth: `research/rootfind_runtime_reduce_20261210/` (working log,
study README, raw run records). Classification: engineering throughput on
the generic-decomposition track; charged `S` unchanged per target.
[pcc:unverified]
