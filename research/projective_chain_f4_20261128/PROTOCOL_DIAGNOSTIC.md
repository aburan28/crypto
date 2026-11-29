# Post-extension F4 stop-flag diagnostic

Frozen 2026-11-29 after `RESULTS_EXTENSION.md`; this is an adaptive diagnostic,
not a new performance panel. [pcc:unverified]

Question: why did all `t=3,m=4` calls remain solver-censored at degree 12?
Competing explanations are a residual degree bound (`pairs_above_bound>0`),
the solver time budget (`timed_out`), and a matrix size guard (`oversize`).
Expose the existing native `f4_report` flags via the oracle's trace snapshot;
do not change the solver or fallback. A flag explains the native stop reason,
not the mathematical minimum degree.

Run four `p=769,t=3,m=4,degree=12` cases: both projective and affine-chain
arms, each with cancellation and fixed-scalar targets. Run the matching
`t=2,degree=8` projective cancellation case as an uncensored control. Use one
fresh process per case, one CPU, 4 GiB address space and a 30-second deadline.
Retain exact source and binary hashes, stdout, stderr, exit codes, wall time,
peak RSS where available, and SHA-256 checksums. Report flags and exactness
for every case, including any timeout or trace failure. Trace-only timings and
memory must not be compared to the non-trace cost panel. No rerolls.

## Stopped-step follow-up, frozen after the first five cases

The first diagnostic found `oversize=true` in all four `t=3` cases but did not
export the aborted step's counts. A new trace-only run will extract the
existing `stopped_step.nnz` and `stopped_step.dense_entries` from the native
report, using the same four `t=3` cases, process limits and raw-record rules.
The distinction is whether symbolic preprocessing exceeded `max_nnz=1000000`
or the reducer block exceeded the same dense-entry cap. A missing stopped
step or any other stop reason is a retained contrary observation. This is a
post-result probe; it does not replace or reclassify the first diagnostic.
