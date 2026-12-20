# Protocol: the index-calculus e2e optimization loop

Written 2026-12-15, before any timed run of this loop. Branch
`opencode/ic-e2e-perf-20261214`, PR #8352. Request: "work on optimizing the
crap out of the index calculus tooling e2e" (owner, via chat).

## Question

Can the cold end-to-end wall of the three frozen `ic workflow` ledger rungs
be lowered by engineering changes that keep every pinned counter and every
solution identical? The answer per round is keep-or-revert, never a claim
without the gate behind it.

## Frozen inputs

- Rungs: `docs/ic/params/k0n31.json`, `docs/ic/params/k0n41-subgroup-wide.json`,
  `docs/ic/params/k0n53-subgroup-wide.json` (parameter digests are pinned in
  the reference; a changed rung file changes the digest and is refused).
- Gate reference: `docs/ic/ci/ic-e2e-reference-v7.json`
  (frozen 2026-11-24 from CI host, commit `ffed75337e`).
- Harness: `scripts/ic_e2e_benchmark.py` (`run` then `check`), the same
  harness `.github/workflows/ic-e2e-benchmark.yml` runs on main.
- Baseline binary: release `ic` built from `origin/main` `77b62e9b1e`
  (this branch's merge-base), kept byte-identical under
  `research/ic_e2e_perf_20261215/baseline/`.

## Measurement rules (AGENTS.md §10 and the plan's loop)

1. One warmup run per binary is discarded (page faults, lazy statics).
2. A/A: the baseline binary runs 5 times; per-rung
   `ic_whole_process_seconds` spread is the noise floor. A difference
   inside the A/A spread is not a result.
3. A/B: baseline and candidate interleaved (ABAB…), at least five rounds,
   median and minimum reported. Same host, same directory-free cold runs
   (`ic workflow` refuses to overwrite; each run gets a fresh `--dir`).
4. The machine is shared with other agent sessions. Timed runs record
   whether other processes were active (`/proc/loadavg`, concurrent cargo
   or benchmark processes); contended runs are reported separately and
   never pooled with uncontended ones. `tools/isolated_bench.py` takes the
   exclusive lock where a command can use it.
5. Counters are the primary metric: every run's `check` against v7 must
   pass (status `complete`, 32/32 targets recovered and confirmed per rung
   by both methods, every pinned counter identical, pair-table tier pinned,
   wall ratio within tolerance, frozen crossovers still crossing).
6. Wall time is evidence, reported per phase (select / collect / logs /
   pair table / descent) from the report's own stage timings, never the
   headline unit.
7. Instruction counts (`perf stat`, or callgrind where perf cannot sample)
   are recorded for each candidate when wall time is inside the spread.

## Acceptance and stop conditions

- A change is kept only when the gate passes AND at least one rung's median
  e2e wall is below the baseline's A/A floor AND no other rung regresses
  beyond its own A/A spread. Otherwise it is reverted, with its numbers
  recorded as tried-and-dropped.
- One thing changes per round (the plan's rule). A round is a commit on
  this branch.
- The loop stops after three consecutive no-keep rounds, or when a fresh
  profile leaves no candidate above the noise, whichever comes first.
- Every round lands a row in `docs/ic/perf/OPTIMIZATION_PLAN.md` §5
  (before → after, layer moved, reference) and a session-log entry.

## Cost accounting

The gate's report already splits the IC interval into select, collect,
logs, pair table and descent; each round reports the phase it moved and
leaves the others unchanged by construction. No counter is renamed, moved
between phases or dropped; a change that moves a pinned counter changes the
algorithm and needs a deliberate `freeze` of a new reference beside the old
one, which this protocol does not do in-session.

## Sources checked (KB)

research-kb MCP `kb_status` ready (revision `d47bbc48`, last refresh
2026-11-20, `hybrid_current=false`). Queries and hits recorded in the
session-log entry of 2026-12-15T06:10Z and the PR #8352 body. The standing
prior art is `docs/ic/perf/OPTIMIZATION_PLAN.md` itself (log through
2026-09-30); no newer rung-optimization attempt was found.
