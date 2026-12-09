# Protocol: round v3 — probe-pass levers (BLOCK size, rolling prefetch, load factor)

Study ID: `crypto-prime-compact-prefetch-v3-20261209`
Protocol version: v1 (frozen 2026-12-09, before any run)
Branch: `research/prime-compact-prefetch-v3-20261209`, PR #7495.
Predecessor study (merged, PR #7491): `research/prime_compact_table_20261209/`
(its PROTOCOL.md §3 instances and §4 seeds are inherited unchanged; its
artifacts are the invariance references).
Policy: `isogeny-labs/experiment-seeds/v1`.

## 1. Question and hypotheses

The merged study measured (SUMMARY §5b): the 44-bit relations phase is
latency-serial — burst prefetch moved it from 125 to 102.5 ns/trial but the
predicted 35-45 ns/trial ceiling was not reached, and the best 44-bit run
(480.2 s) stays above the ledger's recorded hash range (228-280 s,
cross-study). Two mechanisms could explain the gap, and one table knob
targets the miss count itself:

- H1 (burst drop): the line-fill buffers admit only ~24 outstanding misses;
  a 1024-deep burst prefetch run drops most of them, so only the block head
  benefits. A **deeper block (4096)** does not fix the drop; a **rolling
  window (distance 64)** keeps the window fed instead of bursting — if H1
  holds, rolling beats burst at equal block.
- H2 (dependent-chain serialization): each probe's address depends on its
  own x_canon chain (~15 cycles) before the load issues; the OoO window
  holds only a limited number of such chains. BLOCK size does not change
  this; if H2 holds, all prefetch variants plateau near the same ns/trial.
- H3 (cluster lines): at load ~0.56 a miss pulls a cluster of neighbor
  entries; a **lower load factor (~0.28, 2x capacity)** reduces distinct
  lines touched per probe — helps where tables sit at the cache boundary
  (36 bit) and less where every probe misses to DRAM (44 bit).

Robin-hood insertion is NOT in this round: its benefit is bounded
worst-case probes, not average misses; the load-factor knob targets the
miss-relevant effect directly. Recorded as a scoping decision.

## 2. Arms (all compact-table, walks=2, same frozen seeds)

| arm | block | prefetch | load factor (capacity) |
|---|---|---|---|
| `burst_b1024` | 1024 | Burst | ~0.7 target (v1/v2 config; in-batch A/A reference) |
| `burst_b4096` | 4096 | Burst | ~0.7 |
| `roll_b1024_d64` | 1024 | Rolling(64) | ~0.7 |
| `lf28_burst_b1024` | 1024 | Burst | ~0.28 (2x capacity) |
| `lf28_roll_b1024_d64` | 1024 | Rolling(64) | ~0.28 |

Cells: 36 bit (B=3072) reps 1-2 x all 5 arms (10 cells, in-batch A/A drift
estimate from `burst_b1024` rep1 vs rep2); 44 bit (B=24576) rep 1 x all 5
arms (5 cells, ~8-10 min each). 44-bit `lf28` arms need ~17.2 GB table +
~4.8 GB dense echelon ≈ 22-23 GB RSS (host re-checked at launch).

## 2b. Amendment (2026-12-09, frozen before the 38/40-bit cells run): memory-feasible extension of H3 toward 44 bit

The 44-bit lf28 cells need ~23 GB RSS (17.2 GB table + 4.8 GB dense echelon)
and the host carries other sessions' ~25-30 GB: the first attempt thrashed
swap (VmSwap 20.4 GB, ~390 MB/s swap-in, 66% idle) and a detached retry is
still running. THP is `madvise` on this host, so the flat table gets no
hugepages — every random probe is a TLB miss on top of the cache miss.

To extend the load-factor evidence toward 44 bit WITHOUT the memory wall,
two intermediate rungs are added (exploratory, labelled as such), at the
ledger's tuned B for each (fb_size_by_bits, 2026-11-23 record):

| rung | p (frozen rule) | B | lf28 table | lf28 cell RSS ~ |
|---|---|---|---|---|
| 38 | largest prime < 2^38, ≡3 mod 4 | 4096 | 2^25 slots × 16 B = 537 MB | ~0.8 GB |
| 40 | largest prime < 2^40, ≡3 mod 4 | 6144 | 2^27 slots × 16 B = 2.1 GB | ~2.5 GB |

Arms per rung (rep 1): `burst_b1024` (in-batch reference) and
`lf28_burst_b1024`. No cross-study reference exists for these rungs; the
invariance check is the in-batch pair (identical counted outputs between the
two arms at the same seed — exact, same block size). The series 36 (268 MB,
−21..−32%) → 38 (537 MB) → 40 (2.1 GB) → 44 (17.2 GB, pending) maps the
load-factor lever against table size / cache regime. The 40-bit cell runs
only if host free memory allows (~2.5 GB); otherwise it is deferred and
recorded as blocked by host memory, never silently dropped.

## 2c. Amendment 2 (2026-12-09, frozen before the 38/40-bit hash cells run)

The 38/40-bit lf28 results (recorded in §2b before this amendment) show the
load-factor gain growing with table size (1.27-1.47× at 36 bit, 1.39× at 38
bit, 1.70× at 40 bit). The v1 study measured the incumbent hashbrown arm
ahead of the lf700 compact arm by 1.57-1.73× at 31/34/36 bit; with the
load factor corrected, the compact arm's 36-bit cold totals (6134-7237 ms)
are now within ~1.2× of the v1 hashbrown medians (5156-6209 ms). The open
question this amendment prices: **at what table size does the lf28 compact
arm overtake hashbrown?** Arms added at the same rungs (38, 40 bit, rep 1):
`hash_b1024` — the incumbent `graph_ic_dlp_walks` (std::HashMap, walks=2)
on the identical curve/target/seed. Extended to 36 bit reps 1-2 before
those cells ran (same pre-outcome discipline): the v1 study's hash medians
at 36 bit are cross-batch (load differs), and a same-batch 36-bit pair is
what makes the crossover series 36 -> 38 -> 40 internally comparable. Invariance: the hash arm shares the
walk sampler and seeds, so its counted outputs must equal the v1-style
reference at the same (rung, rep) — for these new rungs there is no prior
reference, so the check is internal consistency (verified d, full rank, 0
sign mismatches) plus the d-agreement between arms (same instance, unique
d). Labelled exploratory.

## 3. Instances and seeds (inherited, unchanged)

Rung 36: p = 68719476731, n = 16782299... (artifact-recorded), a = p-3,
B = 3072. Rung 44: p = 17592186044399 (2^44-17, the ledger anchor),
n = 17592192476281, a = p-3, B = 24576. Fixture seeds: master
`0e761e3d45cd37e06bcd83d9721067eebf465a09cbdea31900f5af1df97c7a39`,
derivation `prime-compact/fixture/v1` (PROTOCOL.md §4 of the predecessor
study; `ec_ic_graph::primecompact_fixture_seed`). Engine seed
`fixture ^ 0x1c1c1c1c`. No new seeds: the round re-runs the same cells with
different probe-pass configurations, so the v1/v2 artifacts are the paired
references.

## 4. Output-pinned invariance

Every arm's counted outputs (trials, hits, independent/dependent rows,
rank, sign mismatches, recovered d) must be EXACTLY equal to the v1 compact
artifacts at the same (rung, replicate) — `research/prime_compact_table_20261209/artifacts/rung36_rep{1,2}_compact_w2.json` and `rung44_rep1_compact_w2.json`. Prefetch/block/load changes must not touch the walk or the
relation logic. Any divergence = bug, recorded and investigated.

Alignment condition (found while freezing this protocol): the walk restart
cadence must coincide across block sizes for the streams to be identical —
`restart_every` must be a multiple of `block/walks` for every block used.
The production setting satisfies it (16384 = 16x1024 = 4x4096 = 256x64);
with a smaller restart interval the cadence differs per block size and the
walk streams legitimately diverge (observed: 12288 vs 20480 trials at
restart_every=512). All v3 cells use restart_every=16384.

Invariance semantics (refined while freezing): for the SAME-block arms
(everything except `burst_b4096`, which is the only 4096-block arm) the
counted outputs must be EXACTLY equal to the v1 compact references. For
`burst_b4096` the walk stream is identical (restart alignment above) but
the trial count is quantized to the block — rank is reached mid-block and
the loop completes the block, so trials/hits/rows may overshoot the 1024-
block reference legitimately (observed in the unit test: 20480 vs 19456);
that arm is compared on rank, recovered d, verification and zero sign
mismatches only.

## 5. Measurements and falsification target

Per cell: stage timers (factor_base, build, relations, elimination, LA,
verify, total), trials, hits, ns/trial of the relations sampling phase,
table capacity/bytes, peak RSS (VmHWM), loadavg before/after, arm order.

- **Improvement**: an arm's 44-bit cold total is below the in-batch
  `burst_b1024` reference by more than the drift measured as the
  `burst_b1024` rep1-vs-rep2 spread at 36 bit (scaled to the 44-bit cell by
  the batch drift observed between the v1 and v2 batches, ~±10%).
- **Frontier claim**: cold total < 280 s (the ledger's hash-arm upper bound,
  cross-study, labelled; different host and seeds).
- **Plateau verdict**: if no arm improves beyond drift at 44 bit, the
  data-structure/latency lever class is exhausted for this pipeline shape;
  the next round opens on the sub-linear k-SUM decomposition oracle (the
  ACTIVE.md pinned goal) — the only lever that moves the exponent.
- Inadmissible: rerolling v1/v2 results; same-host claims from cross-study
  numbers; counting a stage ratio as end-to-end.

## 6. Stop conditions

max_trials 6e9 per run; 30-minute per-cell wall cap (recorded if hit); RSS
monitored per cell (lf28 44-bit arms ~23 GB expected); shared non-isolated
host, one batch only.

## 7. Artifacts and replay

`research/prime_compact_prefetch_v3_20261209/`: PROTOCOL.md (this file),
artifacts/*.json (per-cell + summary), SUMMARY.md. Replay:
`cargo run --release --example prime_graph_ic_compact -- --v3 --out
research/prime_compact_prefetch_v3_20261209/artifacts` (the harness mode
added in PR #7495's successor commit on this branch). Development evidence:
no EKS, no VALIDATION.json, no leaderboard row; every number
`[pcc:unverified]`.

## Sources checked (KB / prior art)

- Merged predecessor studies: `research/prime_compact_table_20261209/`
  (PR #7491 — v1 matrix + v2 prefetch), `research/prime_3sum_graph_ic_20261208/`
  (PR #7385 — arity lever). research-kb revision `d47bbc4827ae4884b5df841f6110b2f2`
  (queries recorded in the predecessor protocols; this round adds no new
  mechanism family, so no new KB queries were run — recorded here per the
  KB-first rule's scope).
- `docs/ic/BOUNDARY_TARGETS.md` regime C (the ledger row this round's
  numbers feed).