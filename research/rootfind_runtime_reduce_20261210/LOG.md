# Rootfinder runtime reduction — working log (2026-12-10)

Task: bring down overall runtime of the custom prime-field ECDLP rootfinder
(the `rootfind-floor*` production oracle family), per the user directive
"work on the rootfinder algorithm for ecdlp for prime fields ... our custom
one". Conductor task T-141 (7e849d6d-16f5-456a-9275-94db963f1845), branch
`opencode/rootfind-runtime-reduce-20261209`, worktree
`/home/adamburan/work/wt-rootfind-runtime-20261209`.

The shared journal (`docs/session-logs/2026-12-10.md`) and `docs/ACTIVE.md`
are held write_exclusive by T-135 (prime-field lead discriminators, active
session); this working log is merged into the shared journal and the ACTIVE
line added as soon as those free.

## Baseline (this host, L0, [pcc:unverified])

Host: AMD Ryzen Threadripper PRO 9975WX (Zen 5, AVX-512 + IFMA), 64 logical
cores, shared with other sessions. Frozen p31 control: `p = 2^31 - 1`,
`E: y^2 = x^3 - 3x + 21`, `r = 2147487637`, `G = (1391443431, 177979044)`,
factor base `prime-abscissa:size=640`, `--targets walk-prime-batch-8`,
`--linalg incremental-gauss`, seed 20261126, 5 repeats, `taskset -c 2-11`.

Incumbent production identity `rootfind-floor-batch-v1:m=3` (the best CPU arm
of the 2026-11-26 production panel; 360.573 ms legacy-MITM reference on the
EKS host, 73.510 ms floor-batch-v1 there):

| phase | wall (median of 3 interleaved rounds, 5 repeats) |
|---|---|
| full method | 38.4–38.6 ms |
| factor base | ~0.3 ms |
| oracle prepare (pair table + bloom + IFMA setup) | 11.4–12.2 ms |
| relation collection | 24.3–24.5 ms |
| linear algebra | 3.3–3.4 ms |
| verify | ~0 |

Trials 4120, relations 589, recovered scalar 20261127, verified.

Panel context (`research/rootfind_production_panel_20261126/README.md`):
oracle-only ceiling 46.60x on the EKS host; the 50x goal needs the fixed
non-oracle floor moved too; GPU route blocked on budget admission (no AWS
credentials in this environment — `aws sts get-caller-identity` fails).

## What was done

1. **Profiling** (`examples/rootfind_runtime_probe.rs`, new): on the frozen
   p31 control with A=640 —
   - bare serial pair-table build: 6.7–7.4 ms (409,513 entries);
   - full v1 oracle prepare: 10.7–11.2 ms;
   - collection scaling (2048 random targets, 14.9% hits, lanes-fork =
     per-worker `decompose_lanes` over contiguous chunks): 1 thr 4.7–5.9
     µs/target, 2 thr 1.8x, 4 thr 3.1x, 8 thr 6.3x, 16 thr 6.8x. The
     2026-11-22 `THREADS_LEVER4.md` verdict (bandwidth-bound 1.5–1.9x at 4
     threads) was measured on a 4-vCPU Xeon VM; on this 32-core Threadripper
     with L3-resident tables the lanes path scales to ~6.3x at 8 threads.
   - perf hardware counters are unavailable in this container
     (`perf_event_paranoid=4`), so phase walls come from the harness.
2. **Threaded pair-table builder** (`PairTable::build_negation_folded_prime_batch_threaded`,
   `src/cryptanalysis/ic_boundary.rs`): abscissa rows computed by `threads`
   workers over work-balanced contiguous chunks (row cost ∝ `a - ai`, so
   equal-work boundaries, not equal row counts), sums buffered per
   (worker, part) and inserted into the cache-blocked `parts` layout in
   worker order — within a part that is the serial builder's row-major
   order, so first-wins witnesses are preserved. Same keys, same first
   witnesses, same charged operations (`build_ops`, `insert_attempts`,
   `index_lookups`); kind `negation_folded_prime_batch_threaded`. Identity
   test: `threaded_prime_batch_table_matches_the_serial_builder`
   (exhaustive key comparison at 20 bits/96 points for threads in
   {1,2,3,8,64}; entries/attempts/charge/probe-answer equality at p31/640).
3. **`rootfind-floor-batch-v2:m=3,threads=T`** (`src/cryptanalysis/ic_framework/rootfind_floor.rs`):
   the v1 search with (a) the threaded table prepare and (b) `decompose_batch`
   split across T forked workers over contiguous chunks that are multiples of
   8 targets, so every worker runs the same 8-lane IFMA/scalar kernel in the
   same order; per-worker ledgers merge into the caller's.
   `preferred_batch_size` = 256, so the pipeline pairs it with
   `walk-prime-batch-256`. Wired into `ic bench` and `ecbench` (identity
   `rootfind-floor-batch-v2`, `threads` param validated against the
   constructor). Identity tests: `floor_batch_v2_matches_v1_verdicts_witnesses_and_charge`
   (verdicts, witnesses, adds, doubles, lookups, inversions, field ops equal
   to v1 at (20 bit, 96 pts, T=4), (20 bit, 96 pts, T=1), (24 bit, 160 pts, T=8)),
   `floor_batch_v2_threads_param_is_consistent`.
4. **End-to-end measurement** (3 interleaved ABAB rounds, 5 repeats each,
   same seed/target, `taskset -c 2-11`):

   | arm | full-method median | prepare | relations | trials | verified | recovered |
   |---|---|---|---|---|---|---|
   | v1 (batch-8, serial) | 38.4–38.6 ms | 11.4–12.2 ms | 24.3–24.5 ms | 4120 | yes | 20261127 |
   | v2 (batch-256, 8 thr) | 18.5–21.2 ms | 8.4–10.4 ms | 8.1–10.4 ms | 3840 | yes | 20261127 |

   Overall ≈ 2.0x on this host; both arms recover and verify the same
   planted scalar. The trial stream differs (256-lane vs 8-lane walk —
   different residuals, like the `--fast` flag's documented stream change);
   per-target charged work is the same kernel's.

## Later measurements (final code: balanced builder + parallel bloom)

Run B, final code, 5 ABAB rounds × 5 repeats, pinned `taskset -c 2-11`,
host load 65 (other sessions' builds): v1 full-method median 62.8 ms
(prepare 22.5, relations 34.1, LA 5.3); v2 49.4 ms (prepare 19.9,
relations 21.5, LA 5.5) → 1.27x at that load.
Run B′, final code, unpinned: v1 61.6 ms, v2 36.9 ms → 1.67x.
The threaded arm degrades more than the serial one as the host fills (8
threads competing with 50+ busy cores), so the ratio is load-dependent.
`results/isolated/` (via `tools/isolated_bench.py`, other-CPU ≤ 4, cpus
2-11,34-43) is the formal run; a quiet-window retry loop is staged in the
background. Every run of both code versions recovered and verified scalar
20261127.

Probe level with the final builder (loaded host): table serial 13.9 ms vs
threaded(8) 5.5–7.5 ms (≈2x); threaded(1) 10.8 ms — the parts layout alone
beats the single big map on this host; full v1 prepare 18.4 ms vs v2(8)
13.7 ms.

Linear-algebra lever tested and rejected: `--linalg structured-gauss` vs
`incremental-gauss` on v2 (3 repeats each, same load): LA wall 5.56 vs
4.96 ms — the incumbent wins the phase it owns; the full-method spread
(49.4 vs 56.5 ms) was run-to-run load noise, not the solver. No change;
`incremental-gauss` stays (it is also what the v1 arm runs).

Derived (not measured): in v2 the walk generation is plausibly about half
of the relation phase — probe-level lanes-fork cost is ~755 ns/target at 8
threads (2.9 ms for 3840 targets) against an 8–10 ms relation wall, and
v1's arithmetic implies ~1.2 µs/target of walk+guard+matrix overhead.
Speeding the 256-lane walk is the next relation-phase lever after the
isolated A/B settles.

## Formal isolated A/B (2026-12-10, uncontended)

`tools/isolated_bench.py run --cpus 2-11,34-43 --max-other-cpu 4
--settle 5`, host load 3.0 at start, `contended: false`
(`results/isolated2-conditions.jsonl`), 5 interleaved ABAB rounds × 5
repeats, seed 20261126, final code (balanced-chunk table builder +
parallel bloom gather):

| arm | full method | prepare | relations | LA | verified | recovered |
|---|---|---|---|---|---|---|
| v1 (batch-8, serial) | 43.03 ms | 12.02 ms | 26.81 ms | 3.30 ms | yes | 20261127 |
| v2 (batch-256, 8 thr) | 22.98 ms | 10.44 ms | 8.36 ms | 3.45 ms | yes | 20261127 |

**1.87x overall; relations 3.21x; prepare 1.15x.** Per-round ratios
1.78–1.92 (median 1.89). The earlier quiet-window run of the pre-parallel-
bloom code (`results/isolated/`) gave 1.75x with prepare 1.14x; the
parallel bloom gather (part-range iteration via
`PairTable::for_each_folded_key_in_parts`, private per-worker filters,
order-free OR) moved prepare to 1.15x in-pipeline and the full method from
24.59 to 22.98 ms. Both arms recover and verify scalar 20261127 on every
run. Charged `S` per target unchanged; the trial stream differs (256 vs 8
walk lanes) as documented.

## Decisions made

- Keep v1 byte-for-byte; v2 is a new versioned identity (the repo's identity
  culture: wall-only changes that move the target stream get their own name).
- Preserve first-wins witnesses exactly (work-balanced contiguous chunks +
  ordered parts merge) rather than accepting any valid witness: the ledger
  and replay comparisons key on witnesses.
- Threaded collection uses static contiguous chunks (multiples of 8) so each
  worker's 8-lane kernels are identical to the serial path's; dynamic
  scheduling was rejected because it would need per-entry row tags to keep
  the parts merge deterministic.
- GPU/50x route stays blocked (no AWS credentials here); CPU threading is
  the available lever this session.

## Open threads

- Machine load (other sessions; load avg 61 at 02:07 PST) makes wall numbers
  noisy: re-run the formal paired A/B with `tools/isolated_bench.py` (or when
  the host is quiet) before quoting a final ratio; keep the 3-round ABAB
  medians as the interim evidence.
- Lib-test build OOM-killed once (rustc 21.4 GiB anon RSS on a loaded host);
  retry `cargo test --release --lib` for the two new identity tests and the
  touched-module regressions (`rootfind_floor`, `ic_boundary` pair-table
  tests) when memory frees.
- Remaining setup cost: the bloom/canon-bloom build in v2 prepare is still
  serial (~410k inserts); parallelising it (order-free OR of bits) is the
  next lever if the numbers justify it.
- Linear algebra (3.3 ms, ~15% of v2 total) unexamined.
- Session log + `docs/ACTIVE.md` line + draft PR: blocked on T-135 holding
  both files; merge this log into `docs/session-logs/2026-12-10.md` and add
  the ACTIVE line when they free.
- `research/rootfind_50x_20261204/` acceptance target (7.211 ms median on the
  EKS host) unchanged; this work moves the CPU arm toward it.

## Errors

- `perf record` blocked (`perf_event_paranoid=4`, no PMU access) — phase
  walls come from the harness instead.
- First threaded-builder measurement showed only 1.27x at 8 threads: static
  equal-row chunks were work-imbalanced (row 0 costs ~15x row 639) and part
  sizing jumped a hashbrown size class; rewritten with work-balanced chunks
  and 7/8-load part capacity (measurement pending a quiet host).
- Lib-test binary OOM-killed during build (21.4 GiB RSS, shared host);
  second attempt succeeded (8m50s).

## Test results (2026-12-10, final code incl. parallel bloom)

`cargo test --release --lib`:

- `rootfind_floor::tests`: 8/8 pass, including
  `floor_batch_v2_matches_v1_verdicts_witnesses_and_charge` (which also
  compares both bloom word arrays) and
  `floor_batch_v2_threads_param_is_consistent`, plus the v1 regressions.
- `ic_boundary::tests::threaded_prime_batch_table_matches_the_serial_builder`:
  pass (exhaustive key equality at 20 bits/96 points for threads
  {1,2,3,8,64}; entries/attempts/charge/probe equality at p31/640).
- `ic_boundary::tests::cache_line*`: 5/5 pass.
- `rootfind::tests`: 11/11 pass (incl. `prime_rootfind_oracles_agree_with_mitm_on_an_abscissa_base`).
- `pair_table` filter: 19 pass, 2 ignored.

Clippy (`--release --lib --bin ic --bin ecbench`, target-cpu=native): no
errors or warnings on the touched modules.

