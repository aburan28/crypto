# Rootfinding 50x production follow-up (2026-12-04)

Status: implementation and measurement in progress. All prospective performance statements below are hypotheses, not results. [pcc:unverified]

## Acceptance target

On the real prime-field control `p = 2147483647`,
`E: y^2 = x^3 - 3x + 21`, `r = 2147487637`, factor-base size 640,
recover and independently verify the same planted logarithm as legacy
`rootfind-mitm:m=3` in at most `360.573 / 50 = 7.21146 ms` median ecbench
full-method wall time. The comparison keeps one target, all algorithm setup,
misses, relation collection, linear algebra, recovery, and verification in
scope. As for the historical ecbench baseline, process launch is outside this
interval; the reusable CUDA context start is retained and reported separately,
not hidden or amortized into the method result.
The exact frozen protocol and seed manifest will be committed before the
first affected timing run.

The prospective instruments are `p31-gpu-50x.json`, `seed-manifest.json`,
`job.sh`, `run_pod.sh`, `launch.sh`, and `protocol-v2.json`. Protocol v2
supersedes the unexecuted v1 record solely to bind the uploaded source archive
to its named instrument commit. The run has a USD 3.00 ceiling,
one A100 pod, no retry, a 3,600-second deadline, and four interleaved arms with
ten balanced measured pairs. A shared-pod result is L0 engineering evidence and remains
unverified even if its arithmetic crosses 50x; accepted promotion still needs
L2 or stronger isolation.

## Sources checked

The shared research KB was unavailable: `scripts/research-kb status` reported
that no `research-kb` executable was present. The fallback review covered:

- `research/rootfind_production_panel_20261126/README.md` and its frozen p31
  spec: the current local diagnostic is 360.573 ms for legacy MITM and
  73.510 ms for `rootfind-floor-batch-v1`; the unchanged CPU pipeline has an
  oracle-only ceiling of 46.60x, so the 50x target requires changing the
  fixed non-oracle floor too. [pcc:unverified]
- `research/rootfind_baseline_100x_20261117/{SURVEY.md,PLAN.md}`: batch
  inversion, x-only table build, CPU lanes, probe filters, threading, and
  rejected prefetch paths are already measured; the remaining high-leverage
  route is GPU offload.
- `research/ic_gpu_rootfind_ic_20261114/{RESULTS.md,VALIDATION_REVIEW.md}`:
  the A100 path preserved answers and counted ledgers in its scoped replay;
  relation-phase ratios were 21.4x--121.2x and full-method ratios were
  2.5x--43.5x against the then-current single-threaded CPU arm on different
  curves and factor-base sizes. Those values are not the p31 result.
- `research/ic_gpu_rootfind_la_20261115/RESULTS.md`: replacing dense reduced
  Gauss with `incremental-gauss-echelon` reduced the recorded linear-algebra
  wall by roughly one order of magnitude on the covered A100 workloads while
  retaining the same recovered value and row statuses. This makes the
  non-oracle floor a first-class part of the candidate.
- `research/ic_gpu_rootfind_pairs_20261115/RESULTS.md` and
  `research/ic_gpu_rootfind_setup_20261115/RESULTS.md`: device pair-table
  construction removes the CPU setup bottleneck, but host copies and launch
  overhead dominate at small sizes; the p31/A=640 run must therefore include
  cold setup rather than extrapolating a kernel throughput figure.
- `papers/rootfinding-decomposition/rootfinding_decomposition.tex`, related
  work and bibliography: Semaev summation polynomials, prime-field point
  decomposition, Montgomery batch inversion, and the distinction between a
  decomposition-stage gain and a complete solve.
- Amadori--Pintore--Sala, *On the discrete logarithm problem for prime-field
  elliptic curves*, ePrint 2017/609 / FFA 51 (2018): the prime-field relation
  collection and linear-algebra setting, including the repeated cost of
  failed point decompositions.
- Montgomery, *Speeding the Pollard and elliptic curve methods of
  factorization*, Math. Comp. 48 (1987): the batch-inversion method already
  used by the CPU and GPU sweeps.
- Jünger et al., *WarpCore: A Library for fast Hash Tables on GPUs*, IEEE
  HPEC 2020, and Awad et al., *Better GPU Hash Tables*, arXiv:2108.07232:
  cooperative/bucketed probes and bulk GPU-resident lookup are the relevant
  external design point. This study initially reuses the repository's
  validated static device table instead of introducing another hash contract.
- Magma handbook, `ModularSolution`: structured elimination is the external
  sparse-linear-algebra reference; the p31 candidate uses the repository's
  existing exact forward echelon implementation, with Magma comparison still
  owed if a new linear-algebra performance result is reported.

## Selected first candidate

Add a separately named `rootfind-gpu-batch-v1` identity with:

- a frozen candidate spec that requests `backend=cuda` and therefore fails
  closed when no CUDA device answers;
- device-built `m = 3` pair table;
- preferred native batch width 1024;
- exact CPU confirmation and re-addition of every reported hit;
- complete accounting for launched, split, unused, and post-hit work; and
- `incremental-gauss-echelon` for target-pinned linear algebra.

Historical `rootfind-subtract-gpu` semantics remain unchanged. The first
candidate is rejected unless its row sequence, recovered logarithm, charged
operations, and verification result match the legacy reference on every
paired run.

## Integration status

The versioned identity is wired into both `ic bench` and the ecbench prime
solver. It requests an explicit 1024-target framework batch, makes lane
`touch` a no-op only for the new identity, deduplicates native targets while
retaining one answer per input slot, and leaves the historical
`rootfind-subtract-gpu` identity on its existing touch queue. New native
counters report full-sweep and post-hit candidate work; existing framework
counters report launches, splits, and terminal-batch unused results.

The host-emulation correctness control passed all eight tests in
`tests/rootfind_batch_pipeline.rs`, including duplicate targets, invalid
scheduling before setup, and complete prime-field recovery with
`incremental-gauss-echelon`. This is a correctness result, not a CUDA timing
or a 50x performance result. [pcc:unverified]
