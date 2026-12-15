# Protocol: msolve 0.9.4 rerun of `chain_m4_n13_l5` with a two-hour limit

Written and committed before the run (2026-12-14, branch
`opencode/msolve-chain-m4-n13-l5-rerun-20261214`, PR #8291, Conductor `T-815`).
Follow-up to PR #8277, where this system reached the 30-minute limit while
msolve was still working at degree 4. Descriptive run: the result is what msolve
answers and which degree steps it completes. Wall time is a practicality note
only; no comparison of speed and no algorithmic consequence is claimed.

## System

One input, the chained Weil-descent system of the registered `m = 4, ell = 5`
cell at `n = 13` (46 variables, characteristic 2, cubic generators with field
equations), drawn by `examples/ic_next10_06_chain_export.rs` with seed
`20261006`, unsatisfiable draw index 0 (draw 3). The file is copied unchanged
from PR #8277:

- source: `research/koblitz_msolve_crosscheck_20261214/run-20261214T1128Z/inputs/chain_m4_n13_l5.ms`
  on branch `opencode/koblitz-msolve-crosscheck-20261214`;
- SHA-256: `49cf074c770308013261b63d4eb1ed09887fc1976c01de910dcba4aa921f0f1e`,
  the value recorded in PR #8277;
- copy in this directory: `inputs/chain_m4_n13_l5.ms`. The run script hashes
  the copy it runs on and writes `input.sha256`; a different value invalidates
  the run.

The exporter's exact solution count for this draw is 0 (PR #8277,
`run-20261214T1128Z/chain_exports.jsonl`). It is the reference the answer is
compared with.

## Command and limits

- `msolve` 0.9.4 (`msolve 0.9.4-2 amd64`), one thread, verbose level 2:
  `exp compute -- bash research/koblitz_msolve_chain_m4_n13_l5_20261214/run.sh <outdir> 7200`,
  which runs `timeout 7200 msolve -f <input> -o <output> -v 2 -t 1`.
- Time limit: 7200 seconds of wall time. Nothing else heavy runs in parallel.
- The verbose log (`<system>.msolve_t1.log`) and the output file are kept
  whatever the outcome, including when the limit cuts the run off.
- The host is shared and not isolated; wall time is not compared with anything.

## What each outcome means

1. **Finishes with "no solution" at some degree.** msolve exits with status 0,
   prints `[-1]` and "Grobner basis has a single element / No solution". The
   system has no solution, which agrees with the exact solution count 0. The
   solving degree is the largest degree in the verbose table of F4 rounds.
2. **Finishes with solutions.** msolve exits with status 0 and prints a
   non-trivial basis or a parametrisation. That disagrees with the exact
   solution count 0 and is reported as a disagreement, with both outputs kept.
3. **Does not finish within two hours.** `timeout` ends the run (exit status
   124). No answer is obtained. The report states exactly which degree steps
   completed (each finished row of the F4 round table, with its matrix size)
   and which step was in progress, and gives the highest degree completed.
4. **Any other exit** (for example a crash) is reported with its status and
   the end of the log; it is not read as an answer.

## Seeds policy

No new random input and no new seed: the input is the frozen public fixture
from PR #8277. Policy `isogeny-labs/experiment-seeds/v1` needs no manifest
here.

## Stop condition

The run is complete when msolve has exited, by finishing, by the limit or by
an error, and its log and status are committed. A limit hit is not rerun with a
longer limit inside this protocol.

## Sources checked (KB)

Revision `d47bbc4827ae4884b5df841f6110b2f2`, refreshed 2026-11-20 (status
checked in the PR #8277 session; not re-queried, since this run changes no
method and asks no prior-art question). The record this run extends:
`research/dreg_closure_m4_20261018/RESULTS.md` (the repository's closure study
of this cell on other draws, seed 20261016, which reports degree 4 on its four
unsatisfiable draws).
