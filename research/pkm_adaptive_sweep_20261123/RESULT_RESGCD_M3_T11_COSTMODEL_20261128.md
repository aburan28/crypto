# resgcd m = 3 at t = 11 under the NTT cost model — result

Follows `RESULT_RESGCD_NTT_COSTMODEL_20261128.md` (t = 3…10). Every claim is
[pcc:unverified]. Claude Code, local 4-vCPU container, one thread per arm,
16-bit curve `icv1-fp16-t351-d433f24e`, CLI seed 20261400, binary `c5220353`
(the merged cost-model code), 10 trials per arm, |V| = 2048.

## Runs and censoring

- First attempt (driver default 900 s per bench call): every resgcd arm was
  killed (exit 124); only the grid finished. Those rows are kept as
  `t11_m3_costmodel_part_{a,b,c,d}_timeout900.jsonl`; grid:
  `t11_m3_costmodel_part_grid.jsonl`.
- Amendment: the driver takes `TIMEOUT` (seconds, applied to both `timeout`
  and `--solver-budget-seconds`). The four resgcd arms were rerun in parallel
  with `TIMEOUT=3600`. Classical, NTT and half + NTT finished; half on
  Karatsuba was killed at 3600 s again (kept as
  `t11_m3_costmodel_part_b_timeout3600.jsonl`) and rerun alone with
  `TIMEOUT=10800`: it finished in 3681 s, just past the earlier limit.
- Same targets, seeds and trial count in every arm; nothing else changed.

## Per-call F_p operations (an inversion counts 32)

| arm | relations | ops / call | tree / call | gcd / call | / classical |
|---|--:|--:|--:|--:|--:|
| classical (Karatsuba, Euclid) | 10/10 | 49,410,999,116 | 10,494,471,282 | 38,761,057,994 | 1 |
| NTT, classical gcd | 10/10 | 46,929,330,655 | 8,012,802,821 | 38,761,057,994 | 0.950 |
| half on Karatsuba | 10/10 | 47,986,249,702 | 10,494,471,282 | 37,336,308,580 | 0.971 |
| half + NTT | 10/10 | 26,777,914,202 | 8,012,802,821 | 18,609,641,541 | 0.542 |
| grid | 10/10 | 11,482,630,144 | | | |

Relation counts equal across arms. Best resgcd / grid = 2.33.

## Against t = 10

| | t = 10 | t = 11 | step |
|---|--:|--:|--:|
| classical | 6.632G | 49.411G | 7.45× |
| half + NTT | 5.323G | 26.778G | 5.03× |
| grid | 1.439G | 11.483G | 7.98× |
| half + NTT / classical | 0.803 | 0.542 | |
| best resgcd / grid | 3.70 | 2.33 | 0.63× |

The gcd phase drives both trends: classical Euclid gcd grows 7.97× per step
(|V| gcds of degree 4|V| against F_V of degree |V|, so |V|^3 per target),
half + NTT 4.99× (|V|^{2+o(1)}). The grid also grows ~8× (|V|^3 per target).
The product tree on NTT is 0.76× Karatsuba at t = 11 (0.90× at t = 10).

## Reading

- Within the m = 3 oracle the gap to the grid keeps closing: 5.6, 5.0, 3.7,
  2.33 at t = 8…11. If the per-step ratios hold (≈5× against ≈8×), half + NTT
  resgcd would undercut the grid at t ≈ 12–13. That is an extrapolation from
  two points, not a measurement.
- It does not change the lead's verdict. Even at the asymptotic rate the
  per-target cost is |V|^{2+o(1)} = p^{2/3+o(1)} at |V| ≈ p^{1/3}, above rho's
  p^{1/2} for the whole problem; a faster oracle only moves the constant
  between two arms that are both above rho.
- Wall times (parallel arms sharing 4 vCPU, host-dependent): classical
  2522 s, NTT 2108 s, half + NTT 1360 s, grid 424 s; half on Karatsuba 3681 s alone.
- Half-GCD on Karatsuba now wins slightly (0.963× classical gcd), against
  1.10× at t = 10. That is earlier than the random-pair microbenchmark
  (1.17× at degree 2048) predicts; a plausible cause is Newton division on
  the first reduction of the degree-8192 R_w by F_V, which the counters do
  not separate (untested).

Data: `t11_m3_costmodel_part_{a,b,c,d,grid}.jsonl`, censored attempts kept
beside them.
