# H124 cyclic cubic Miller-cover diagnostic (2026-12-13)

This browse record retains component timing and memory diagnostics for the
frozen five-curve H124 experiment. It is outside admitted performance and
leaderboard results: there is no before/after comparison, speedup claim,
matched ECDLP baseline or scaling claim. `[pcc:unverified]`

The source-gated coordinate-only run evaluated 606 toy targets. First-pass
component readings on the shared five-vCPU AMD EPYC container were 27.758 ms
producer wall, 526.193 ms independent-verifier wall and 154.262 ms scorer
wall; the wrapper reported 8,704 KiB peak child RSS. These one-shot component
readings describe this executor only. `[pcc:unverified]`

- [Run report](RUN_REPORT.pdf)
- [Result report](RESULTS.pdf)
- [Editable figure](figure.svg) and [PNG render](figure.png)
- [Study and raw evidence](../../research/h124_cyclic_cubic_miller_prym_20261213/)
- Benchmark record:
  `../records/20261213T1518Z-h124-cyclic-cubic-miller-prym.json`
