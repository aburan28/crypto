# Iteration 2 — parallel walk chains and parallel sharded build (frozen protocol)

**Date frozen:** 2026-12-09, before any A/B outcome existed. Builds on
`research/prime_ic_online_20261209/PROTOCOL.md` (iteration 1, merged) and the
named follow-up of study `crypto-prime-compact-table-20261209` §5
(probe-miss latency is serial; the interleaved within-thread `walks` axis
measured null at ≤4%).

## Question

Two levers against the iteration-1 frozen config (serial pair-sum build +
mirror `collect_relations`, WALKS=4):

1. **Parallel walk chains** (`collect_relations_parallel`, workers W): each
   worker runs its own restart walk chain with its own rng stream and probes
   the shared read-only table; hit rows funnel into one sequential Echelon
   basis. Implemented and smoke-verified: workers=4 cuts the online phase
   ~2.9x at 48x32/31-bit (1.85 ms vs 5.39 ms, same seed, same d).
2. **Parallel sharded build** (next step): shard the pair-sum table across T
   threads (per-shard tables; queries probe all shards), attacking the
   53-64 ms single-thread build that dominates cold.

Arms (all re-run fresh, paired on identical frozen targets):

| arm | build | collector |
|---|---|---|
| INC | serial | mirror `collect_relations` (iteration-1 incumbent) |
| PW4 | serial | parallel, workers=4 |
| PW1 | serial | parallel, workers=1 (same-arm control) |
| SH4 | sharded x4 | parallel, workers=4 |

Instances: A = 24x24 @ 2^31-1, B = 48x32 @ 2^31-1; seeds 730001..730020 and
731001..731020 (the iteration-1 frozen seeds — pairing on identical targets).
Rho arm re-run per seed (5 reps) as the matched reference.

## Metrics and invariance

- Per arm per instance: median cold and online ms (phase-exclusive, same
  windows as iteration 1), median paired ratio to matched rho (distance to
  rho), median phase split.
- Invariance check for this arm (rng differs per worker index): identical
  recovered `d` across arms on the same target, `verified` + `fixture_match`
  on every row, identical rank target; counted trials/hits reported per arm
  (not expected to match across arms).
- A/A: PW1 re-run on seeds 730001-730003 (timer noise).
- Negative control: iteration-1 amended control (unreachable need_cols) on
  the PW arm must exit nonzero.

## Statistics, claims, limits

- Headline framing per AGENTS.md: ratios are distance remaining to rho; a
  cold median below 1 at an instance is a **cold win** (first for prime
  fields if it lands), an online median below 1 extends iteration 1. An arm
  is an improvement over the iteration-1 baseline when its median cold AND
  online drop with invariance holding; class = measured improvement, ratcheted
  in the next study's protocol.
- Every number `[pcc:unverified]`; no pcc ids; no benchrec record (no S3 on
  this host; iteration-1 precedent). Single host, one process per target,
  120 s + 1 GiB caps; hardware manifest in the session log.
- Stop rules: >2 failed targets per instance per arm stops that arm; no
  post-outcome parameter changes; amendments dated pre-outcome.

## Files

- `make_parallel_runner.py` -> `runner.rs` (generated; mirror prefix +
  `collect_relations_parallel` + rho + phase-exclusive main with `workers`
  arg). Sharded build lands in the same generator behind a `build` arg.
- Drive/verify: iteration-1 `run_online.py`/`verify_online.py` patterns
  (per-instance raw files under the 64 KiB bound; independent replay).

## Pre-A/B finding: table key convention (frozen before the A/B run)

The first sharded builder keyed tables with `curve.add(fb[i], fb[j]).x`;
that value leaves in a different field representation than the
`from_mont(x3)` key the probe side matches, so hits were coincidental and
rows wrong (`verified=false`, d mismatch, hit streams diverging from the
serial arm's from the first hit). The sharded builder now replicates
`build_pair_graph`'s flush formula exactly (slope numerator/denominator per
pair and the double case, `key = from_mont(x3)`, `inv(0)` garbage-key
behaviour included), which makes the sharded table content bit-identical to
the serial table: same seed, workers=1, 48x32 @ 2^31-1, both builds recover
d=1604390425 with trials=92160 and hits=101, verified + fixture_match true.
Serial build 50.2 ms vs sharded x4 37.3 ms; cold 55.8 vs 45.2 ms; the
4-table probe costs online ms (5.1 -> 7.2 at workers=1), the trade the
frozen A/B must price.
