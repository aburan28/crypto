# msolve 0.9.4 rerun of `chain_m4_n13_l5` with a two-hour limit

Follow-up to PR #8277 for the one system that reached the 30-minute limit
there: `chain_m4_n13_l5`, the chained Weil-descent system of the registered
`m = 4, ell = 5` cell at `n = 13` (46 variables). Date 2026-12-14, branch
`opencode/msolve-chain-m4-n13-l5-rerun-20261214`, PR #8291, Conductor `T-815`.
Protocol: [`PROTOCOL.md`](PROTOCOL.md), committed before the run. Run record:
[`run-20261214T2017Z/`](run-20261214T2017Z/).

Every number is from this session's own run and is `[pcc:unverified]`. Wall
time is a practicality note only; no speed-up or algorithmic consequence is
claimed.

## Outcome

**The system did not finish within two hours.** msolve 0.9.4
(`msolve 0.9.4-2 amd64`), run as `msolve -f chain_m4_n13_l5.ms -o
chain_m4_n13_l5.msolve_t1.out -v 2 -t 1` with one thread, was ended by the
7200-second limit (exit status 124, 7201 s of wall time;
`run-20261214T2017Z/status.tsv`). It printed no basis, no overall timing and no
answer: the output file is empty (`chain_m4_n13_l5.msolve_t1.out`, 0 bytes) and
the log ends inside the F4 round table (`chain_m4_n13_l5.msolve_t1.log`,
3,725 bytes). This is outcome 3 of the protocol, so the cell has no msolve
answer.

- **Solving degree reported:** none, because the computation did not end.
- **Highest degree step completed:** 4. msolve completed 22 F4 rounds; every
  one was at degree 2, 3 or 4, and no round above degree 4 was selected.
- **What was in progress at the limit:** a 23rd round at degree 4, with a
  matrix of `231185 x 175355` (60,115 pairs selected). The 22 completed
  rounds report 3650 s of real time in total, so this open round ran for
  roughly the remaining 3550 s before the limit.

## Degree steps reported before the end

From the verbose log (`deg` is the degree of the pairs selected in the round;
`mat` is the matrix in rows x columns; the last row has no time because the
round was still running).

| Round | deg | pairs selected | matrix | new basis elements | zero reductions | real s |
|--:|--:|--:|:--|--:|--:|--:|
| 1 | 2 | 10 | 13 x 84 | 10 | 0 | 0.00 |
| 2 | 2 | 3 | 33 x 116 | 2 | 1 | 0.00 |
| 3 | 3 | 81 | 587 x 2622 | 71 | 10 | 0.01 |
| 4 | 3 | 95 | 709 x 1119 | 95 | 0 | 0.01 |
| 5 | 4 | 1541 | 13427 x 36656 | 781 | 760 | 0.53 |
| 6 | 3 | 1836 | 2991 x 1150 | 0 | 1866 | 0.01 |
| 7 | 4 | 1570 | 68612 x 118959 | 748 | 822 | 2.49 |
| 8 | 2 | 18 | 136 x 243 | 0 | 18 | 0.00 |
| 9 | 3 | 355 | 3411 x 6026 | 66 | 289 | 0.17 |
| 10 | 4 | 6032 | 92672 x 142147 | 2011 | 4053 | 13.74 |
| 11 | 4 | 5274 | 78317 x 125650 | 2361 | 2937 | 72.29 |
| 12 | 3 | 75 | 4264 x 7038 | 56 | 19 | 2.39 |
| 13 | 3 | 156 | 4407 x 6936 | 126 | 30 | 3.82 |
| 14 | 4 | 6892 | 107684 x 147990 | 3268 | 3729 | 194.28 |
| 15 | 4 | 11539 | 117015 x 150841 | 3501 | 8149 | 346.06 |
| 16 | 4 | 55653 | 187388 x 154177 | 1089 | 55913 | 342.11 |
| 17 | 4 | 6782 | 102616 x 110163 | 725 | 6064 | 329.94 |
| 18 | 4 | 10303 | 155646 x 165514 | 918 | 9445 | 241.69 |
| 19 | 2 | 35 | 90 x 602 | 0 | 35 | 0.23 |
| 20 | 3 | 932 | 9566 x 13060 | 54 | 878 | 15.95 |
| 21 | 3 | 291 | 6541 x 8966 | 181 | 110 | 23.32 |
| 22 | 4 | 9347 | 158344 x 158147 | 4352 | 5014 | 2061.14 |
| 23 | 4 | 60115 | 231185 x 175355 | 4356 (so far) | 55928 (so far) | not finished |

The final reduction of the basis and the step that decides the solutions come
after the last F4 round; neither was reached.

![F4 rounds before the two-hour limit](rounds.svg)

The same figure as PDF: [`rounds.pdf`](rounds.pdf) (made with `rsvg-convert
-f pdf` from the SVG; this host has no typesetting toolchain, so the PDF holds
the figure and its caption, not this report's text).

## Comparison with the 30-minute run in PR #8277

The 30-minute run ended inside its round with matrix `158344 x 158147`, the
22nd round here. With two hours that round completed (2061 s) and one more
degree-4 round began, with a larger matrix and many more zero reductions. In
the first 21 rounds both logs show the same degrees, pairs, matrices, new
elements and zero reductions; only the times differ. The CPU times in this run
are far below the real times in the later rounds (for example 491 s of CPU
against 2061 s real in round 22), which is the shared host, not the algorithm.
[pcc:unverified]

## Input

`inputs/chain_m4_n13_l5.ms` is copied unchanged from PR #8277
(`research/koblitz_msolve_crosscheck_20261214/run-20261214T1128Z/inputs/`,
branch `opencode/koblitz-msolve-crosscheck-20261214`).

| Item | Value |
|:--|:--|
| SHA-256 of the input | `49cf074c770308013261b63d4eb1ed09887fc1976c01de910dcba4aa921f0f1e` |
| Same as recorded in PR #8277 | yes |
| Hash of the copy msolve ran on | the same (`run-20261214T2017Z/input.sha256`) |
| Draw | `ic_next10_06_chain_export --m 4 --n 13 --ell 5 --seed 20261006 --unsat-index 0` (draw 3) |
| Variables, generators | 46; 39 cubic generators and 46 field equations `x_i^2 + x_i` |
| Exact solution count of the draw (exporter, PR #8277) | 0 |
| msolve binary | `d4ac03756d92fb45b446ae78aad48079a9e46739e6c7a85060398eda8e58d249` (`msolve_binary.sha256`) |

The reference answer for this draw is the exporter's exact solution count, 0.
Because msolve did not finish, this run neither agrees nor disagrees with it.

## Files

- `run-20261214T2017Z/chain_m4_n13_l5.msolve_t1.log`: the verbose output, cut
  off by the limit and kept as it ended.
- `run-20261214T2017Z/chain_m4_n13_l5.msolve_t1.out`: empty, because no basis
  was reached.
- `run-20261214T2017Z/status.tsv`, `versions.txt`, `input.sha256`,
  `msolve_binary.sha256`, `HOST.txt`: exit status, timing, tool and host.
- `run.sh`: the command used; `exp compute -- bash
  research/koblitz_msolve_chain_m4_n13_l5_20261214/run.sh <outdir> 7200`
  repeats the run.

The host was shared and not isolated (AMD Threadripper PRO 9975WX, Linux
7.0.0-48-generic).

## Seeds policy

No new random input and no new seed: the input is the frozen public fixture
from PR #8277.

## Still open

- The registered `m = 4, ell = 5` cell has no msolve answer after two hours on
  one thread. A longer limit, more threads, or msolve options that change the
  linear algebra are new runs and need their own protocol.
- The repository's own closure study of this cell
  (`research/dreg_closure_m4_20261018/RESULTS.md`) measured other draws (seed
  20261016) with a different method, so it is not a like-for-like comparison
  for this draw.
