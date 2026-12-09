# Protocol: compact open-addressing pair-sum table vs std-HashMap (graph IC engine)

Study ID: `crypto-prime-compact-table-20261209`
Protocol version: v1 (frozen 2026-12-09, before any run)
Branch: `research/prime-compact-table-20261209`, PR #7425.
Policy: `isogeny-labs/experiment-seeds/v1` (`docs/experiment-seeds.md`).

## 1. Question and lead source

Boundary ledger regime C (prime fields), `end_to_end_dlp` next_target
(`docs/ic/BOUNDARY_TARGETS.md`, record 2026-11-23, `research/prime_ic_graph_20261123/`):

> "Dense, fast-probing table -> 46 bits" ... "required_next: table both denser
> (<=16 B/entry, no power-of-two slot inflation) and cheaper to probe than
> linear probing" ... "the 31-bit B sweep shows the O(B^2) pair-graph build,
> not the p/B trial count, is the dominant cost, so re-tune B for the larger
> p rather than scaling it blindly"

The 44-bit ceiling was set by `std::HashMap`: 302M entries -> 2^29 slots ->
~13.4 GB table / 17.9 GB peak, "most of the build wall" rehashing. The
just-merged 3-sum probe (PR #7385, `research/prime_3sum_graph_ic_20261208/`)
measured the pair graph's build at ~31-42 ns/entry and located build + probe
as the dominant phases.

Question: does a compact open-addressing pair-sum table (flat 16 B/entry,
exact pre-size, linear probing, engine FxHash; y dropped — the sign is
recovered by recomputing `fb[i]+fb[j]` on hits) lower the cold end-to-end
wall and peak memory against the incumbent `std::HashMap` pair graph at
identical instances, with counted operations invariant? Does the denser
table shift the optimal B at 31 bits? Does the 44-bit ceiling become
reachable on this host?

## 2. Arms (paired A/B)

- `hash` (incumbent baseline): `graph_ic_dlp` — unmodified engine code
  (`std::HashMap<u64, (u32,u32,u64)>`, FxHasher, pre-sized to entries).
- `compact` (candidate): `graph_ic_compact_dlp` — same pipeline with
  `CompactPairGraph`: flat `Vec<[u64; 2]>` (x_canon, i|j<<32), 16 B/entry,
  power-of-two capacity (the ledger's "no power-of-two slot inflation" is
  addressed by the entry size, not by non-pow2 indexing: 16 B/slot at the
  same 2^29 slots is 8.6 GB vs ~13.4 GB), linear probing, empty sentinel
  u64::MAX (canonical x < p < 2^63), keep-last collision semantics matching
  `.insert()`, build skips the y3 computation (x3 suffices as the key).
  Sign recovery on hits: recompute `fb[i]+fb[j]` (one group addition per
  hit; hits ~B per solve, negligible) — behaviorally identical to the stored
  y3 (same witness, same x by construction).

Both arms see only (curve, G, Q). The scalar d is a validation-only sidecar.

**Walk-interleaving axis (latency hiding).** The 44-bit per-trial cost
(~60-75 ns) is dominated by cache-missing table probes; more independent
Jacobian walk chains keep more memory requests outstanding. The incumbent
engine interleaves `WALKS = 2` chains (measured 2026-11-24: 22 -> 14.9 ns
per trial at WALKS=2 vs 1). This study adds the axis `walks in {2, 4}` to
both arms via `graph_ic_dlp_walks` / `graph_ic_compact_dlp(..., walks)`
(the incumbent functions are unchanged wrappers at walks=2). Invariance is
compared within the same walks value (the walk *sequence* depends on the
interleaving, so cross-walks counted outputs legitimately differ); each
arm at each walks value must still recover the instance's unique d.

Cells per (rung, replicate): {hash, compact} x {w2, w4} = 4, interleaved
order rotated per replicate (recorded per cell).

**Output-pinned invariance (per §10):** for each (rung, replicate, walks)
the two arms must produce identical trials, hits, independent/dependent
rows, rank, sign mismatches and recovered d (the walk sampler is
table-independent and the seeds are shared; collision semantics match;
sign recovery is equivalent). Any divergence is a bug, recorded and
investigated, never silently accepted.

## 3. Frozen instances (deterministic, no RNG)

Rungs b in {31, 34, 36}: p = largest prime < 2^b with p = 3 (mod 4) (the
31-bit rung reproduces the ledger anchor p = 2147483647, n = 2147487637);
a = p-3 ("a=-3", ladder fallback rule: a_try+1 mod p, <=64 steps, used a
recorded); b-coefficient via `find_prime_order_curve(p, a, 1, 4096)`; G =
first x >= 1 that lifts, canonical +/-y (ladder rule).

B (factor-base size): the ledger's tuned points — 31 -> 1536, 34 -> 2048,
36 -> 3072 (`fb_size_by_bits` in the 2026-11-23 record). Matched across arms.

Primary matrix: 3 rungs x 3 replicates x 2 arms = 18 cells (cold
single-target solve; setup charged in full).

Secondary (exploratory, labelled): 31-bit B-retune grid {hash, compact} x
B in {1536, 2048, 3072}, replicate 1 — tests the ledger's "re-tune B" target
enabled by the denser/cheaper build.

Stretch (attempt, retained if censored): 44-bit ceiling — p by the same
frozen rule (the ledger anchor is 2^44-17 = 17592186044399), B = 24576,
compact arm only, replicate 1, max_trials 6e9, 30-minute wall cap, RSS
monitored; an OOM/timeout is retained as a censored record, never rerolled.

## 4. Seeds (frozen before outcomes)

- Master seed (exact-width 256-bit hex):
  `0e761e3d45cd37e06bcd83d9721067eebf465a09cbdea31900f5af1df97c7a39`
  = SHA-256 of UTF-8 `isogeny-labs/crypto/prime-compact-table/2026-12-09/v1`.
- Fixture seed per (rung b, replicate r in {1,2,3}): unsigned big-endian
  first eight bytes of SHA-256 of ASCII `prime-compact/fixture/v1`, one 0x00
  byte, the 32 raw master bytes, p as u64 big-endian, rung b as u8,
  replicate r as u8. Implemented once in
  `crypto_lib::cryptanalysis::ec_ic_graph::primecompact_fixture_seed` and
  emitted by `examples/prime_graph_ic_compact.rs --manifest-only` into
  `seed-manifest.json` (committed before any solve run).
- Target sidecar: d_true = splitmix64(fixture_seed) mod (n-1) + 1 (the
  source-defined u64 SplitMix64 of `examples/prime_graph_ic_ladder.rs`);
  Q = [d_true]G.
- Engine/walk seed: both arms get GraphIcOptions.seed = fixture_seed ^
  0x1c1c1c1c; the walk sampler (restart draws, WALKS=2, restart_every = 1<<14,
  BLOCK = 1024) is table-independent -> both arms consume the identical walk
  sequence (paired streams; declared as such).
- Rho control: 3 independent Brent r-adding samples per (rung, replicate)
  (walk seeds 0x9e3779b97f4a7c15 ^ (rep * 0x100000001b3), rep in 0..3),
  median reported; arm-independent. Stretch 44-bit: 1 sample.
- No wall-clock, PID, host-identity or entropy-derived randomness.

## 5. Measurements per cell

Stage timers (factor_base, table_build, relations, linear_algebra, verify,
total; ms), table entries + collapsed + capacity + table bytes, trials,
hits, independent/dependent rows, trials_per_relation, rank, unknowns,
sign_mismatches, fb_logs_checked/verified, recovered_d, verified_dg_eq_q,
peak RSS (VmHWM), loadavg before/after, arm order, host manifest. Witness
verification: every hit re-added in the group; every recovered d checked
[d]G = Q in-process; rho agreement recorded. Failures/timeouts/caps/OOM
retained.

Accounting interval: cold end-to-end (instance -> verified scalar), all
target-independent setup charged in full. Counted operations are the
invariance check (must be identical between arms); wall and memory are the
metrics this study moves (the ledger's ceiling rows are wall/memory facts).
No vs_rho or crossover claim; rho reported beside as control only.

## 6. Pre-registered predictions and falsification target

- Build: compact skips y3 and pre-sizes exactly (no rehash): expect build
  wall <= incumbent, table bytes ~1.5x smaller at equal slots (16 vs ~25 B
  per slot incl. control).
- Probe: 16 B/entry = 4 per cache line vs ~2.6; at 31 bits (2^21 slots,
  ~34 MB compact) both arms' tables exceed L2 but the compact table's
  footprint is smaller; expect relations wall <= incumbent (smaller margin
  at 36 bits where the table is ~2x bigger).
- End-to-end: expect compact total <= hash total at all three rungs; a
  regression at any rung is recorded as measured (the probe phase can
  regress vs hashbrown's SIMD group probing — linear probing at load ~0.56
  is ~1.5-2.3 probes/lookup).
- Falsification target: the compact arm is a measured improvement iff its
  cold total wall is below the incumbent's at >=2 of the 3 rungs (paired,
  same seed) with exact output invariance and lower peak RSS; otherwise the
  result is negative and recorded as such (memory-only win still recorded).
- Inadmissible: changing B or seeds per arm; skipping verification;
  rerolling censored runs; quoting a stage ratio as end-to-end.

## 7. Stop conditions

- max_trials = 6e9 per run (44-bit stretch; ledger's 44-bit runs used
  3.26-3.87e9).
- Per-cell wall cap 30 minutes (stretch: 44-bit).
- Memory: 44-bit compact table ~8.6 GB + build overhead; host free memory
  and load recorded before the attempt; an OOM kill is retained as a
  censored record.
- Shared, non-isolated host: loadavg recorded per cell; numbers quoted from
  one batch only (ledger caveat).

## 8. Artifacts and replay

`research/prime_compact_table_20261209/`: PROTOCOL.md (this file),
seed-manifest.json (frozen, hash-pinned), artifacts/*.json (per-cell),
SUMMARY.md (table, ratios, invariance status, decision, next step).

Replay: `cargo run --release --example prime_graph_ic_compact --
--manifest-only` re-emits the seed manifest; the matrix re-runs from the
commands in SUMMARY.md. Development evidence on a shared host: no EKS
submission, no VALIDATION.json, no leaderboard row; every number labelled
`[pcc:unverified]` until an independent verifier checks it.

## 9. v2 amendment (2026-12-09, frozen before the prefetch cells run): block-level prefetch probe

The v1 matrix (SUMMARY.md §0-§4, committed before this amendment) left one
measured fact standing: at the 44-bit rung the relations phase is
latency-serial — 125 ns/trial ≈ walk (~30 ns) + one unoverlapped DRAM miss
per probe — and the walks=4 axis does not touch it (it interleaves walk
*generation*; the block probe loop is serial by construction).

**New arm `prefetch`**: the compact table with a block-level prefetch pass.
The 1024-point block structure makes probe addresses computable before
probing (the compact table exposes its slot address:
`idx = FxHash(x_canon) & mask`); the arm issues the block's prefetches
(`_mm_prefetch`, T0, x86_64; a compiled no-op fallback on other targets —
the artifact records which path was built) and then runs the identical
probe loop. Counted outputs must be identical to the compact arm at the
same seed and walks (the probe logic is unchanged; only address prefetching
is added).

Hypothesis: overlapping the block's misses moves the probe cost toward
bandwidth-bound; expected relations-phase ceiling ~35-45 ns/trial at 44 bit
(if the overlap materializes), i.e. a 2.5-3x relations-phase lever at the
frontier rung — the only measured path in this study that could put a
prime-field graph-IC 44-bit run below the ledger's recorded 228-280 s.

Cells (frozen before running): rung 36 (B=3072, reps 1-2, walks 2, arms
{compact, prefetch} — the L3-resident control where prefetch should be
neutral-to-small) and rung 44 (B=24576, rep 1, walks {2, 4}, arm prefetch;
the v1 compact numbers at these exact cells are the paired references, same
seed/instance). Rho controls unchanged. Falsification target: the prefetch
arm is a measured improvement iff its 44-bit cold total is below BOTH the v1
compact arm (574.6/557.2 s, same host, same seed) and the ledger's recorded
hash-arm range (228-280 s, cross-study, labelled); at 36 bit it must not
regress more than the A/A spread (the v1 compact cells serve as the control).
A null or negative prefetch result is recorded as such. Inadmissible:
rerolling v1's negative wall result; same-host claims from the cross-study
ledger numbers.

## Sources checked (KB)

- research-kb revision `d47bbc4827ae4884b5df841f6110b2f2` (last_refresh
  2026-11-20; ready=true; hybrid_current=false — lexical). Queries run in
  the predecessor session (PR #7385): "prime field index calculus triple sum
  3-decomposition"; "prime field ECDLP lead next target"; "LEAD-ICP prime
  open lead disposition". This study's lead is the same ledger row
  (`source:02ec742803942b6a2cd8502ada9ba99e`
  crypto:docs/ic/BOUNDARY_TARGETS.md, Regime C end_to_end_dlp), whose
  required_next names the denser table; the predecessor probe
  (research/prime_3sum_graph_ic_20261208/SUMMARY.md, merged via PR #7385)
  measured the table per-entry cost and located build+probe as dominant.
- Prior art read: `research/prime_ic_graph_20261123/` (the 44-bit ceiling
  record), `research/fp_ic_lanes_20261130/` (L2 B-retune of the Prime31
  pipeline — different engine), `examples/ic_3sum_lowmem.rs` (m=3 oracles,
  different engine).