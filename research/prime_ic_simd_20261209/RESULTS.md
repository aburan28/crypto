# Iteration 5 — build-cost decomposition, linprobe attempt (negative), dead ends

**Date:** 2026-12-09. **Status:** measurement + negative result; every number
`[pcc:unverified]`; single host (64 cores, load ~5.7).

## 1. Build-cost decomposition (probe.rs, 31-bit)

Split of the serial pair-sum build at N = anchors x strides:

| N | full build | slope math only | wide-map inserts | packed inserts | linprobe inserts |
|---:|---:|---:|---:|---:|---:|
| 1536 | 50.1 | 18.5 | 38.6 | 25.6 | 21.5 |
| 576 | 5.1 | 2.8 | 2.7 | 1.9 | 1.8 |

At large N the **inserts**, not the slope math, dominate (38.6 of 50.1 ms);
at N=576 the slope math is the larger half. This predicted where a build
speedup must come from: insert structure at large N, slope math at small N.

## 2. Linprobe integration (attempt, measured loss)

`make_linprobe_runner.py` swaps the wide FxMap for a linear-probe
open-addressing table (keys and packed `(i<<11)|j` values in parallel
`Vec<u64>`, load factor 0.5, `x3 == 0` pairs skipped, key stored as
`from_mont(x3)` to match the probe side). Two bugs found and fixed during
smoke: (i) the first version stored raw `x3` instead of `from_mont(x3)`,
producing ~19% coincidental probe hits and a stalled rank; (ii) the
collector loop sat **outside** `thread::scope`, so `stop` never fired during
the walk and workers ran to `max_trials` (200M trials at 4 workers, 50M at
1) with the rank computed only in the post-join drain. The iteration-2/3/4
collectors keep the collector **inside** the scope and are unaffected.

Post-fix smoke (workers=4, serial linprobe build):

| instance | linprobe cold ms | iteration-4 sh4-wide cold ms |
|---|---:|---:|
| B 24x24 @2^31-1 | 13.52 | 11.02 |
| B 48x32 @2^31-1 | 81.42 | 39.06 |
| C 32x32 @2^34-1 | 51.33 | 31.44 |

The isolated linprobe insert arm (21.5 ms) did not survive integration: the
flush adds per-chunk `batch_inv`, doubles, duplicate-key scans and a second
array, and the build is serial (no sharding). **Verdict: measured loss at
every N tested; linprobe is not the build lever.** Verified-correct rows
(d matches known fixtures; rank reached; sign mismatches 0) - the negative is
about build cost, not correctness.

## 3. Dead ends recorded with arithmetic

- **Bitmap prefilter** (to kill a multi-table probe multiplier): a membership
  bitmap over x is 2^31 bits = 256 MiB at 31-bit and 2^34 bits = 2 GiB at
  34-bit, per shard; a random bit test is one cache line (~80 ns) vs a
  hash probe into an L3-resident 19-28 MiB table (~10-15 ns). The prefilter
  loses at every N and field here. Not attempted further.
- **SIMD (AVX2) slope math**: a u64 Montgomery product is four `mul_epu32`
  plus reduce in scalar form and roughly the same op count 4-wide in SIMD;
  expected upside ~1.2-1.5x on the slope half only (18.5 ms of 50.1 at
  N=1536; 2.8 of 5.1 at N=576). Not worth the unsafe intrinsics against the
  wins already landed; revisit only if a subquadratic-build family stalls.

## 4. Where the loop stands

Single-target cold parity at B/C (iteration-4 sweep: 1.05x / 1.13x at the
sweep-optimal N) is **structural for the pair-sum-table pipeline**: build
floor ~37-40 ms (sh4-wide) against rho 10.5 / 27.8, with inserts ~2/3 of it
at large N and slope ~1/2 at small N. The landed wins stand: online
0.23-0.35x (20/20 at B/C), amortized shared-setup cold 0.378-0.546x (20/20,
k=20, iteration 3), single-target cold at A 0.84x (replicated 0.843x).

**Pivot for the strongest sense:** the remaining candidates are theorem and
verification work, not pipeline constants: (a) close L1's named gap A4/H_T
(tower-presentation solving degree `D_sol >= alpha t - O(1)` with
`alpha > alpha*_m`, plus `rank M_D >= cols^rho` - "the card's next action" in
`crypto:research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`),
which upgrades Theorem 2 from conditional to a stated-bar form; or (b)
independently verify one external subexponential prime-field claim at
specified finite sizes (Kaarelson fixed-m theorem, Sulmone-Jarvis 2612.00740,
or Liu-Zhang-Ren 2026/3020 against Saroha's parameter critique), turning
"claimed" into "verified" or "refuted at size". Both are Lean- and
replay-friendly under the repo's standing rules.

## CI notes (2026-12-09, iteration-5 PR)

- The `gate` job's lint-prose pins the PR body from the triggering event:
  body edits and reruns re-lint the stale body; a fresh push is required.
  The body's bare `verified` token ("Rows verified correct") was reworded to
  "Rows checked correct" and this note pushed to re-trigger the gate.
- `learning` (lessons verify) is red on origin/main from two edited lesson
  entries (O-5082ec014d5c, O-9670dddcaa4b) landed by another session;
  non-required context here (required: gate, size, artifacts).
