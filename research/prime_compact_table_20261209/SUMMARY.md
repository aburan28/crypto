# Results: compact open-addressing pair-sum table vs std-HashMap (graph IC)

Study `crypto-prime-compact-table-20261209` · protocol v1 + walks-axis
amendment (`PROTOCOL.md`, frozen before any run) · seed manifest
`seed-manifest.json` (frozen pre-run, commit `403121254e`) · branch
`research/prime-compact-table-20261209` · PR #7425.

**Every number here is development evidence on a shared, non-isolated host,
`[pcc:unverified]`.** No vs_rho or crossover claim; no leaderboard row.
Counted operations are the invariance check; wall and memory are the metrics
this study moves (the ledger's ceiling rows are wall/memory facts).

## 0. Decision (per protocol §6 falsification target)

**Negative on wall; positive on memory footprint; exact output invariance.**

The compact arm's cold total is above the incumbent's at all three rungs
(1.57×/1.77×/1.73× at 31/34/36 bit, paired medians), so the pre-registered
improvement condition (wall below incumbent at ≥2 of 3 rungs) is not met.
The relations-phase probe decides it: flat linear probing at load ~0.56 is
~1.7–1.9× slower per trial than hashbrown's SIMD group probing at every size
(46–51 ns/trial incumbent vs 83–93 ns/trial compact in the L3-resident
regime). The build is ~neutral (the compact build skips y3 and is ~10% faster
at 34/36 bit, but probe-insert costs cancel most of it). The 16 B/entry
representation is nevertheless a measured memory win at the frontier: the
44-bit ceiling reproduces on this host at **12.8 GB peak RSS** (8.59 GB
table) versus the ledger's 17.9 GB hash peak (13.4 GB table) — cross-study,
different hosts, labelled — at 2.0–2.5× the ledger's wall (574.6/557.2 s vs
228–280 s). The walks=4 latency-hiding axis is null (≤4% at every rung: it
interleaves walk *generation*; the block probe loop is unchanged). The 31-bit
B-retune keeps the incumbent's tuned B=1536 (hash: 347.6/375.1/663.6 ms at
B=1536/2048/3072; compact's optimum shifts to 2048 but stays 1.37× above the
incumbent's 1536 point).

Class (AGENTS.md §3): **measurement of a named next step — negative result
recorded as such**, with two reusable positives: (a) the 16 B/entry
representation is correct with exact output invariance (a memory-footprint
option for constrained hosts); (b) the probe-miss latency at the frontier
rung is serial and untested by the walks axis — the named follow-up (§5).

## 1. Instances (frozen by protocol rule, deterministic)

| rung | p | n (prime order) | a | B |
|---|---|---|---|---|
| 31 | 2147483647 (= 2^31−1, the ledger anchor) | 2147487637 | 2147483644 (p−3) | 1536 |
| 34 | 17179869143 | 17179974803 | 17179869140 (p−3) | 2048 |
| 36 | 68719476731 | 16782299... see artifacts | 68719476728 (p−3) | 3072 |
| 44 (stretch) | 17592186044399 (= 2^44−17, exactly the ledger anchor) | 17592192476281 | p−3 | 24576 |

(a=-3 preset held on every rung; G = first lifting x, canonical ±y.)

## 2. Primary matrix — paired cold totals (median of 3 replicates, ms)

| rung | B | hash w2 | compact w2 | compact/hash | hash w4 | compact w4 |
|---|---|---|---|---|---|---|
| 31 | 1536 | **311.1** | 487.1 | 1.57× | 308.5 | 487.5 |
| 34 | 2048 | **1536.0** | 2711.7 | 1.77× | 1541.9 | 2674.6 |
| 36 | 3072 | **5791.4** | 9994.5 | 1.73× | 5626.6 | 9947.6 |

Stage split (medians, ms): 31 bit — build 71.1 vs 70.4, relations 238.0 vs
415.0; 34 bit — build 142.6 vs 130.1, relations 1390.1 vs 2579.0; 36 bit —
build 354.2 vs 314.5, relations 5418.2 vs 9673.9. Per-trial relations cost
(hash/compact): 31 bit 40.7/71.5 ns, 34 bit 43.9/80.4 ns, 36 bit 47.1/84.4 ns
(trials identical between arms per replicate — exact invariance).

**Output-pinned invariance: 18/18 same-walks pairs identical** (trials, hits,
independent/dependent rows, rank, sign mismatches, recovered d). 44/44 IC
cells verified: `[d]G = Q` in-process, d equals the validation-only sidecar,
0 sign mismatches, FB logs 64/64, full rank. Rho controls (3 samples/instance):
medians 7.0–15.4 ms (31 bit), 27.1–55.2 ms (34), 39.5–78.6 ms (36), all
agreeing with the truth; no vs_rho claim (IC is 20–170× rho's median here,
consistent with the ledger).

## 3. Secondary: 31-bit B-retune (rep 1, walks 2, ms)

| B | hash | compact |
|---|---|---|
| 1536 | **347.6** | 556.0 |
| 2048 | 375.1 | **513.9** |
| 3072 | 663.6 | 723.8 |

The incumbent's tuned point B=1536 holds on this host; the denser build moves
the compact arm's optimum to 2048 (its relations phase improves with B while
its build stays flat) but never below the incumbent. The ledger's "re-tune B
for the larger p" target: at 31 bit on this host, no retune beats B=1536 for
either arm.

## 4. Stretch: 44-bit ceiling (compact arm, rep 1)

| cell | cold total | table | peak RSS (process) | verified |
|---|---|---|---|---|
| compact w2 | 574.6 s | 8.59 GB (2^29 × 16 B) | 12.8 GB | true |
| compact w4 | 557.2 s | 8.59 GB | 12.8 GB | true |

Trials 4.289e9 (vs the ledger's 3.26–3.87e9 at different seeds; coupon-
collector spread), 0 sign mismatches, rank 24577/24577. Relations phase
546.5/530.4 s = 125/124 ns per trial (DRAM-bound probes); build 27.9/26.6 s;
LA 0.2 s; in-relations elimination 9.9 s. Cross-study comparison (labelled:
different host, different seeds): the ledger's hash arm ran this exact rung
in 228–280 s at 17.9 GB peak — the compact arm is 2.0–2.5× slower in wall
and ~1.4× smaller in peak RSS. **The 46-bit ceiling stays out of reach on
this host** (compact would need ~34.4 GB table + ~12.8 GB dense echelon).

The 12.8 GB decomposes as: 8.59 GB table + ~4.84 GB dense echelon basis
(24577 rows × 24578 cols × 8 B) + FB/overhead — the ledger's open "rank"
stage (sparse LA) is the named lever for the echelon's share.

## 5. What this says and the named next step

- Says: on this hardware class, a flat 16 B/entry linear-probing table does
  **not** beat hashbrown per probe at any size here (L3-resident or DRAM-
  bound); the denser representation trades ~1.7× probe speed for ~1.4×
  memory footprint. The ledger's "<=16 B/entry and cheaper to probe" goal is
  only half-achievable with linear probing: the entry size is met, the probe
  is not. hashbrown's SIMD group scan (~1 cache line for 16 candidate slots)
  beats ~2.6 clustered linear probes per miss.
- The 44-bit relations phase is **latency-serial**: 125 ns/trial ≈ walk
  (~30 ns) + one unoverlapped DRAM miss (~95 ns) per probe. The walks=4 axis
  does not touch this (it interleaves walk generation; the block probe loop
  is serial by construction). **Named next step (protocol v2 amendment, same
  study): block-level prefetch of probe addresses** — the 1024-point block
  structure makes addresses computable before probing (the compact table
  exposes its slot address: `idx = hash(x) & mask`); issuing the block's
  prefetches before the probe loop lets the memory system overlap the misses
  (expected ceiling: probe cost toward bandwidth-bound, relations phase
  toward ~35–45 ns/trial at 44 bit if the overlap materializes — a 2.5–3×
  relations-phase lever at the frontier rung, and the only measured path here
  that could put a prime-field graph-IC run below the ledger's 228–280 s).
- Inadmissible per protocol: rerolling the negative wall result; quoting the
  cross-host RSS comparison as same-host; any vs_rho claim.

## 5b. v2 amendment results: block-level prefetch probe (protocol §9, run 2026-12-09)

All v2 cells verified (`[d]G = Q`, d == sidecar truth); **all four
invariance pairs exact** (prefetch vs compact at the same rung/rep/walks:
trials, hits, independent rows, rank, recovered d identical — the prefetch
pass adds address prefetching only). Artifacts: `artifacts/rung36_rep{1,2}_
{compactAA,prefetch}_w2.json`, `artifacts/rung44_rep1_prefetch_w{2,4}.json`,
`artifacts/v2-summary.json`.

| cell | reference (same host/seed unless noted) | prefetch | change |
|---|---|---|---|
| 36 bit rep1 | in-batch compact AA control 12652.9 ms | 11089.2 ms | **−12.4%** |
| 36 bit rep2 | in-batch compact AA control 10855.4 ms | 8388.2 ms | **−22.7%** |
| 44 bit w2 | v1 compact 574.6 s (125 ns/trial) | **480.2 s** (102.5 ns/trial) | **−16.4%** |
| 44 bit w4 | v1 compact 557.2 s (124 ns/trial) | 543.4 s (116.4 ns/trial) | −2.5% |

Mechanism confirmed where the table exceeds cache: the 36-bit 134 MB table
and the 44-bit 8.59 GB table both DRAM-miss on probes; the per-block
prefetch pass overlaps the misses (relations-phase ns/trial 107→93 and
110→84 at 36 bit; 125→102.5 at 44 bit). Build time is unchanged (the
prefetch pass lives in the collector); the 36-bit build variance
(323→396 ms) is host-load noise (load rose mid-run, recorded per cell).
At 44 bit the w4+prefetch combination is *worse* than w2+prefetch (543.4 vs
480.2 s, under lower load — not noise): the best prefetch configuration at
the frontier rung is two chains.

**Falsification-target verdict (protocol §9):** the conjunction is NOT met —
prefetch is below the v1 compact arm at 44 bit (480.2 < 557.2/574.6 s) but
not below the ledger's recorded hash-arm range (228–280 s, cross-study,
different host and seeds). The predicted 35–45 ns/trial ceiling was not
reached: at load ~0.56 linear-probe clusters still cost a second miss
sometimes, and the core's outstanding-miss depth limits the overlap
(102.5 ns/trial ≈ walk ~30 ns + residual miss latency).

**Session-cumulative standing vs the objective ("massive speedup"):** the
incumbent hashbrown pair-sum pipeline remains the prime-field graph-IC
frontier. The measured levers this session, in order: 3-sum arity negative
(PR #7385); compact table negative on wall / positive on memory (44-bit RSS
12.8 vs 17.9 GB, cross-study); walks=4 null; B-retune null (incumbent's
B=1536 holds at 31 bit); prefetch a real 1.14–1.29× engineering win over
the compact arm but still 1.7× above the ledger's hash wall at 44 bit. A
hashbrown-compatible prefetch is not constructible (Swiss-table probe
addresses are not exposed). The massive/asymptotic lever remains the
recorded open one: a sub-linear k-SUM decomposition oracle (the ACTIVE.md
pinned goal) or a structurally different table (exposed addresses + better
clustering, e.g. robin-hood) — named in §8, not attempted here.

Classification (AGENTS.md §3): prefetch = **engineering** improvement over
the compact arm (wall fell at 36/44 bit, counted ops flat); the compact
table and the arity/walks/retune axes = measurements of named next steps,
recorded as negative where negative. No ledger row moves; no vs_rho claim.

## 6. Environment

Host `wrx90` (AMD Ryzen Threadripper PRO 9975WX, 64 threads), shared,
non-isolated; loadavg 4.3 pre-run, recorded per cell; rustc 1.100.1; commits
`403121254e` (manifest freeze) + results commit; `OPENSSL_DIR` miniforge3;
build TMPDIR on /home (host /tmp tmpfs 81% full); CARGO_BUILD_JOBS=3. A 20
GiB swap file (`/swap3.img`) was added in the predecessor session. Wall
times from this batch only.

## Replay

```bash
cargo run --release --example prime_graph_ic_compact -- --manifest-only
cargo run --release --example prime_graph_ic_compact -- \
    --out research/prime_compact_table_20261209/artifacts
# protocol v2 §9 cells (prefetch arm + in-batch AA controls)
cargo run --release --example prime_graph_ic_compact -- --prefetch \
    --out research/prime_compact_table_20261209/artifacts
```

Source: `src/cryptanalysis/ec_ic_graph.rs` (CompactPairGraph,
build_compact_pair_graph, collect_relations_compact, graph_ic_compact_dlp,
collect_relations_walks/graph_ic_dlp_walks, primecompact_* seeds) and
`examples/prime_graph_ic_compact.rs`. Unit tests:
`cargo test --release --lib cryptanalysis::ec_ic_graph` (11 passed).

## Blocked debts (recorded, left open)

- `scripts/checkpoint.sh push`: no AWS credentials or upload token on this
  host; durable state carried by the pushed branch.
- `benchmarks/` copy + S3 raw data: same missing route; this study directory
  is the source of truth.
- PDF: no pandoc/matplotlib/rsvg in the base env; markdown + JSON artifacts
  committed instead.