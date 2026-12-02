# X2 results: F4 solving degree against N on the tower, m = 4, p = 2013265921

Status: development check on the shared 4 vCPU / 15 GiB container (walls contended by builds and other agents), not an admitted run. Every number below is `[pcc:unverified]`. Frozen protocol: `../PROTOCOLS_TONIGHT.md` section X2.

Instrument: `target/release/examples/pkm_tower_pilot` (invoked directly), `--engine tower --controls tower --planted 1 --random 0 --ladder-t none --budget 5400 --p 2013265921`, one process per cell under `prlimit --as=12884901888 timeout 5400`. Seed per cell = first 64 bits of SHA-256("fp_ic_p25:X2:0:<kind>-m<m>-t<t>") (k = 0, integer in each `raw/<cell>.meta.json`). Wall and peak RSS are external (python `wait4`; no `/usr/bin/time` on the host). Full command lines are in `raw/*.meta.json`; per-cell rows in `raw/*.jsonl`; the pilot prints its per-cell line to stderr (`raw/*.stderr`). All raw files are far below 200 KB, none truncated.

D = `solving_degree_max` of the row (the number that matches the recorded D = 6, 7 for Kummer N = 8, 12). The pilot also prints `degree_reached` (= D + 1, the degree at which the stop was confirmed). Exactness line: every completed row has `planted_ok: true`, `inconsistent: false`, `zero_dim: true`, `timed_out: false`, and the run's own `planted_violations: 0`.

## Table

| kind | m | t | N | D | max cols | mult-adds | wall (s) | peak RSS (GiB) | status |
|---|---|---|---|---|---|---|---|---|---|
| kummer | 4 | 2 | 8 | 6 | 1523 | 58,043,587 | 0.25 | 0.014 | exit 0, planted_ok |
| isogeny | 4 | 2 | 8 | 6 | 1550 | 64,483,790 | 0.27 | 0.014 | exit 0, planted_ok |
| kummer | 4 | 3 | 12 | 7 | 16461 | 86,892,972,849 | 15.1 | 0.23 | exit 0, planted_ok |
| isogeny | 4 | 3 | 12 | 7 | 16113 | 90,490,641,034 | 17.3 | 0.23 | exit 0, planted_ok |
| kummer | 4 | 4 | 16 | KILLED | n/a | n/a | 1421 | 6.99 | KILLED: SIGKILL (exit -9) from the host out-of-memory killer, below the 12 GiB cap; no row written |
| isogeny | 4 | 4 | 16 | KILLED | n/a | n/a | 4791 | 11.80 | KILLED: SIGABRT (exit -6), "memory allocation of 47464 bytes failed" at the 12 GiB address-space cap; no row written |
| kummer (positive control) | 2 | 4 | 8 | 4 (degree_reached 5) | 152 | 522,733 | 0.03 | 0.014 | exit 0, planted_ok |

Isogeny cells used auxiliary curves found by the pilot's search with the documented `--aux-order mestre` option (see Deviations); tower data (aux curve, order, V) are in each isogeny row.

## A/A check (Kummer m = 4, t = 2, same seed 2911054720644678891, three runs: main, aa1, aa2)

Identical D = 6, max cols = 1523, cols to solution = 1049, mult-adds = 58,043,587 in all three runs: **yes**. Only wall differs (0.243, 0.228, 0.236 s in the pilot's own timer).

## Positive control (Kummer m = 2, t = 4)

Recorded D = 5. Measured `solving_degree_max` = 4, `degree_reached` = 5. The control matches the recorded 5 only under the `degree_reached` reading; under the reading that matches the recorded m = 4 values (`solving_degree_max`) it is 4, one lower. The recorded convention for m = 2 was not re-derived here, so this control is ambiguous, not cleanly passed. Note also that the recorded m = 2 value may have been taken at the other recorded prime (786433); this control ran at p = 2013265921 as the protocol's prime line states.

## Decision (protocol's fixed wording)

INCONCLUSIVE: the isogeny cell at N = 16 was KILLED (memory, SIGABRT at the 12 GiB cap after 4791 s), so "isogeny D at N = 16 is below / equal to / above Kummer's by k" cannot be stated; the Kummer N = 16 baseline cell was also KILLED (host OOM kill at 6.99 GiB peak, 1421 s). On the two completed points, isogeny D(N) = 6, 7 at N = 8, 12 equals Kummer's 6, 7 (isogeny columns and mult-adds are within about 4 to 11 percent of Kummer's at each point: 1550 vs 1523 and 16113 vs 16461 columns; 1.11x and 1.04x mult-adds); no flat-or-rising statement is made for the three-point curve because N = 16 is missing, and no slope is fitted.

## Deviations and notes

- No flag the protocol needs was missing (`--engine tower`, `--kinds`, `--m`, `--t-min/--max-t/--max-t-m4`, `--p`, `--planted/--random`, `--seed`, `--out` all exist). The pilot has no multi-arm interleaving flag, so arms were interleaved as separate processes in the order kummer t2, isogeny t2, (control, A/A), kummer t3, isogeny t3, kummer t4, isogeny t4 (control and A/A placed after the first pair; the first Kummer t2 run was done before the first isogeny attempt).
- Isogeny aux-order method: a first isogeny m = 4 t = 2 run with the default `--aux-order naive` (exact point count at p near 2^31, about 4 minutes per curve on 4 threads per the R4 amendment notes) ran single-threaded for 11 minutes without finishing the auxiliary-curve search and was stopped by me; its empty files are in `aborted/`. All isogeny cells were then run with the documented `--aux-order mestre` (exact same order, O(p^(1/4)) method; the repository's test `mestre_and_naive_build_the_same_isogeny_tower` asserts equivalence, not re-checked here). This changes only how the auxiliary curve order is counted, not the system measured.
- The Kummer N = 16 kill came from the shared container's memory limit (all processes on the host share it), not from the cell's own cap; its peak RSS 6.99 GiB is below the 12 GiB cap. The recorded table's 8.1 GiB for this cell suggests it would have fit alone. It was not re-run (no runs beyond the listed cells).
- Walls are contended; counted multiply-adds and D are the primary metrics.
- Source files untouched, nothing committed.
