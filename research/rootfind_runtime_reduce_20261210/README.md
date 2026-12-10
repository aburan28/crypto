# Prime-field rootfinder runtime reduction (2026-12-10)

User directive, 2026-12-09: "work on the rootfinder algorithm for ecdlp for
prime fields in order to bring it down in runtime overall. I'm talking about
our custom one" — the lab's custom prime-field point-decomposition oracle
family (`rootfind-floor*`), the CPU arm of the `rootfind_50x_20261204`
programme.

Status: implementation complete, local diagnostics in progress on a shared
host. Every number here is `[pcc:unverified]`: one shared Threadripper, no
isolation admission, no independent replay yet. This is engineering
throughput work on the generic-decomposition track; charged `S` is unchanged
by construction and no claim tier is asserted.

## Instance and incumbent

Frozen public control (the `rootfind_50x_20261204` instance):

```text
p = 2147483647            (2^31 - 1)
E: y^2 = x^3 - 3x + 21    (a = 2147483644, b = 21)
r = 2147487637
G = (1391443431, 177979044)
factor base: prime-abscissa:size=640
```

Incumbent: `rootfind-floor-batch-v1:m=3` with `walk-prime-batch-8` targets
and `incremental-gauss` (the production panel candidate of
`research/rootfind_production_panel_20261126/`). On the EKS host that panel
measured 73.510 ms full method against 360.573 ms legacy MITM (4.905x); its
oracle-only ceiling was 46.60x, and the remaining CPU routes it named were
the CUDA identity (blocked here: no AWS credentials) and a faster fixed
floor. This study takes the threading route the panel's own lever-4 survey
flagged, re-measured on a larger host.

## Change

New versioned identity `rootfind-floor-batch-v2:m=3,threads=T`:

1. **Threaded pair-table prepare** —
   `PairTable::build_negation_folded_prime_batch_threaded`
   (`src/cryptanalysis/ic_boundary.rs`): abscissa rows over work-balanced
   contiguous chunks (row cost ∝ `a - ai`), sums buffered per (worker, part)
   and inserted into the cache-blocked parts layout in worker order, which
   is the serial builder's row-major order restricted to each part. Same
   keys, same first witnesses, same `build_ops` / `insert_attempts` /
   `index_lookups`; kind `negation_folded_prime_batch_threaded`.
2. **Parallel bloom build** — v2 prepare gathers the folded abscissae once
   and fills private word-Blooms on the workers, then ORs them; bit
   insertion is order-free, so the filter is bit-identical to the serial
   one (asserted in the identity test).
3. **Threaded batch probing** — `decompose_batch` splits the collector's
   batch into contiguous chunks that are multiples of 8 targets, one forked
   worker per chunk, each running the same 8-lane IFMA/scalar kernel in the
   same order as the serial path; per-worker ledgers merge into the
   caller's. `preferred_batch_size` is 256, so the pipeline pairs the
   identity with `walk-prime-batch-256`.

What v2 does **not** change: the search (every `R ∓ F_i`, same order, same
first witness), the charged ledger per target, the witness re-addition
verification, or v1 itself (byte-for-byte untouched; v1 remains the default
identity). What it does change: the target stream, because 256 synchronized
walk lanes draw different residuals than 8 — the same class of change the
`--fast` flag documents ("it changes the counted trial stream … so it is
opt-in"). Trial counts therefore differ between arms; recovered scalars are
identical and verified.

## Measurements (shared host; formal run uncontended)

Formal isolated A/B (`tools/isolated_bench.py run --cpus 2-11,34-43
--max-other-cpu 4 --settle 5`; host load 3.0 at start; `contended: false`
in `results/isolated2-conditions.jsonl`), 5 interleaved ABAB rounds × 5
repeats, seed 20261126, final code (`results/isolated2/`):

| arm | full method | prepare | relations | LA | verified | recovered |
|---|---|---|---|---|---|---|
| v1 (batch-8, serial) | 43.03 ms | 12.02 ms | 26.81 ms | 3.30 ms | yes | 20261127 |
| v2 (batch-256, 8 thr) | 22.98 ms | 10.44 ms | 8.36 ms | 3.45 ms | yes | 20261127 |

**1.87x overall; relations 3.21x; prepare 1.15x.** Per-round ratios
1.78–1.92 (median 1.89). Pinned contended runs of the same code give
1.14–1.67x depending on host load (the threaded arm degrades more as the
host fills); the pre-parallel-bloom code measured 1.75x in its own quiet
window (`results/isolated/`). Every run of both arms recovered and
independently verified scalar 20261127. All numbers `[pcc:unverified]`
until an independent replay.

The 2026-11-22 `THREADS_LEVER4.md` verdict (bandwidth-bound, 1.5–1.9x at 4
threads) was measured on a 4-vCPU Xeon VM; on this host the lanes path
scales to ~6.3x at 8 threads over 2048 targets
(`examples/rootfind_runtime_probe.rs`), because the tables stay L3-resident.

## Correctness gates

- `threaded_prime_batch_table_matches_the_serial_builder`
  (`src/cryptanalysis/ic_boundary.rs`): exhaustive key-by-key witness
  equality at 20 bits / 96 points for threads ∈ {1, 2, 3, 8, 64}; entries,
  insert attempts, charge and 512 random-target probe answers equal at
  p31 / 640.
- `floor_batch_v2_matches_v1_verdicts_witnesses_and_charge`
  (`src/cryptanalysis/ic_framework/rootfind_floor.rs`): verdicts, witnesses,
  charged adds/doubles, lookups, inversions, field ops and both bloom word
  arrays equal between v1 and v2 at three instance/thread configurations.
- `floor_batch_v2_threads_param_is_consistent`: the spec `threads` value is
  validated against the constructor; v1 still refuses it.
- End-to-end: every measured run recovers and verifies scalar 20261127.

## Open

- Formal paired A/B under `tools/isolated_bench.py` (or on a quiet host)
  before quoting a final ratio; the numbers above are interim diagnostics.
- Linear algebra (3.3 ms, ~20% of the v2 total) unexamined.
- The 50x acceptance target (7.211 ms median on the EKS host) is unchanged
  and still needs the fixed non-oracle floor and/or the CUDA arm moved.
- Session log and `docs/ACTIVE.md` line: the shared journal is held by
  another session (T-135); the working log is
  `research/rootfind_runtime_reduce_20261210/LOG.md` until it merges.

## Sources checked

- KB (`research-kb`, revision d47bbc48…, last refresh 2026-11-20, lexical):
  `paper:743d3d3e…` / `source:17a1b679…` "rootfinding_decomposition" —
  the lab's own rootfinding-decomposition paper (group-law replacement of
  the Gröbner solve for S₃), which frames this oracle family; no new
  mechanism claimed here, so no novelty search was needed.
- Repository: `research/rootfind_production_panel_20261126/README.md`,
  `research/rootfind_baseline_100x_20261117/{PLAN,RESULTS,THREADS_LEVER4}.md`,
  `research/rootfind_50x_20261204/README.md`,
  `docs/session-logs/2026-12-09.md` (rootfinder launcher entries).
- External literature: none new — the change is engineering (threading and
  cache layout) over the existing exact search, not a new algorithm.
