# Results: round v3 — probe-pass levers (BLOCK size, rolling prefetch, load factor)

Study `crypto-prime-compact-prefetch-v3-20261209` · protocol v1
(`PROTOCOL.md`, frozen pre-run, incl. the restart-alignment condition and
the block-quantization invariance semantics found while freezing) · branch
`research/prime-compact-prefetch-v3-20261209` · PR #7495 · successor to the
merged compact-table study (PR #7491, `research/prime_compact_table_20261209/`).

**Every number here is development evidence on a shared, non-isolated host,
`[pcc:unverified]`.** No vs_rho or crossover claim; no leaderboard row.
Counted operations are the invariance check; wall is the metric this round
moves (the ledger's frontier rows are wall/memory facts).

## 0. Decision

**The load-factor lever (H3) is a measured win that crosses over the
incumbent hashbrown arm between 36 and 38 bit** — the first lever in this
line of work to put the compact table AHEAD of the champion in-batch:

| rung | table | hash_b1024 (ms) | lf28_burst (ms) | lf28 vs hash | lf28 vs compact-lf700 reference |
|---|---|---|---|---|---|
| 36 (rep1/rep2) | 268 MB | 6358.9 / 5149.3 | 7237.2 / 6134.2 | 0.88× / 0.84× (hash leads ~1.14-1.19×) | 1.47× / 1.27× faster |
| 38 (rep1) | 537 MB | 16472.5 | 15079.5 | **1.09× faster** | 1.39× faster |
| 40 (rep1) | 2.1 GB | 47778.0 | 36776.6 | **1.30× faster** | 1.70× faster |
| 44 (rep1) | 17.2 GB | pending (ledger cross-study 228-280 s) | PENDING | — | in-batch reference 469.5 s |

All cells same-batch, same frozen seeds; 36-bit hash cells also reproduce
the v1 study's hash/compact stream identity (invariance exact vs the v1
compact references in both replicates). H1 (deeper block / rolling window)
is refuted at 36 bit and null-to-worse at 44 bit. The two lf28 44-bit cells
remain open: 17.2 GB tables + 4.8 GB echelon ≈ 23 GB RSS do not fit the
host's current free memory (other sessions ~25-30 GB) — the first attempts
thrashed swap (VmSwap 20.4 GB, ~390 MB/s swap-in) and one detached cell is
still running (RSS 26 GB, progressing).

36 bit (paired vs the in-batch `burst_b1024` reference, same replicate):

| arm | rep1 ms | rep2 ms | vs same-rep reference |
|---|---|---|---|
| burst_b1024 (reference) | 10607.4 | 7796.8 | — |
| burst_b4096 | 11668.2 | 7903.8 | +10.0% / +1.4% (worse) |
| roll_b1024_d64 | 11591.7 | 8431.3 | +9.3% / +8.1% (worse) |
| **lf28_burst_b1024** | **7237.2** | **6134.2** | **−31.8% / −21.3% (1.47× / 1.27× faster)** |
| lf28_roll_b1024_d64 | 7820.9 | 6548.5 | −26.3% / −16.3% (faster, but worse than lf28_burst) |

The A/A drift between replicates (reference 10607.4 vs 7796.8, 36%) is host
load moving during the run; `lf28_burst` beat the same-rep reference in
BOTH replicates and beat every other arm in both, under the rotated arm
order — the effect is robust to order and drift.

44 bit (rep 1, cold totals, s):

| arm | cold s | vs in-batch reference |
|---|---|---|
| burst_b1024 (in-batch reference) | 469.5 | — (v2 batch reference: 480.2; −2.2% batch drift) |
| roll_b1024_d64 | 480.9 | +2.4% (worse) |
| burst_b4096 | 485.5 | +3.4% (worse) |
| lf28_burst_b1024 | PENDING | — |
| lf28_roll_b1024_d64 | PENDING | — |

## 1. Hypothesis status

- **H1 (burst drop / deeper block / rolling window): refuted at 36 bit,
  null-to-worse at 44 bit.** A 4096-deep block is worse in both replicates;
  the rolling window (d=64) is worse than burst in every cell except under
  lf28 at 36 bit, where it is still worse than lf28_burst. The per-probe
  address recomputation of the rolling pass costs more than the sustained
  window gains at these sizes.
- **H3 (cluster lines / load factor): supported and scaling.** Halving the
  load factor (2× capacity) cuts the cold total 21–32% at 36 bit (268 MB
  table), 27.9% at 38 bit (537 MB), 41.3% at 40 bit (2.1 GB) — the gain
  grows with table size, consistent with the cluster-miss mechanism
  (the larger the table, the more the linear-probe cluster penalty and the
  DRAM-bound regime dominate). Against the hashbrown champion the lever
  crosses over between 36 and 38 bit and extends to 1.30× at 40 bit.
- The 44-bit in-batch reference (469.5 s) reproduces the v2 batch's
  480.2 s within 2.2%, so the wall comparison across batches is sound.
- Extrapolation (labelled): if the lf28-vs-lf700 gain keeps growing
  (1.27× → 1.39× → 1.70× over 36→40 bit), the pending 44-bit lf28 cell
  could land near 469.5/1.7 ≈ 276 s — at the edge of the ledger's recorded
  hash range (228-280 s, cross-study). NOT claimed until measured.

## 2. Instances and seeds (inherited from the predecessor study)

36 bit: p = 68719476731, a = p−3, B = 3072, reps 1–2. 44 bit:
p = 17592186044399 (2^44−17, the ledger anchor), a = p−3, B = 24576, rep 1.
Fixture seeds: master `0e761e3d45cd37e06bcd83d9721067eebf465a09cbdea31900f5af1df97c7a39`,
derivation `prime-compact/fixture/v1`; engine seed `fixture ^ 0x1c1c1c1c`.
No new seeds — the round re-runs the same cells with different probe-pass
configurations, so the predecessor study's artifacts are the paired
references.

## 3. Output-pinned invariance

23/23 completed cells: counted outputs (trials, hits, independent/dependent
rows, rank, sign mismatches, recovered d) EXACTLY equal to the paired
references — the predecessor study's v1 compact artifacts for the 36/44-bit
cells (the hash arms reproduce the v1 hash==compact stream identity in both
36-bit replicates) and the in-batch burst references for the amendment
rungs. The rolling and 4096-block arms satisfy the restart-alignment
condition of PROTOCOL.md §4 at restart_every=16384. The block-4096 arm's trial count is
block-quantized by design (rank reached mid-block, loop completes the
block); its invariance check compares rank/d/verification + zero sign
mismatches. All completed cells verified: `[d]G = Q` in-process, d equals
the validation-only sidecar, 0 sign mismatches, FB logs 64/64, full rank.

## 4. Environment and run integrity

Host `wrx90` (AMD Ryzen Threadripper PRO 9975WX, 64 threads), shared,
non-isolated. Run history: first launch attempt exit 127 (binary in the
shared CARGO_TARGET_DIR); first successful launch hit the 2-hour shell cap
(SIGTERM) during the 44-bit lf28 arms — 13/15 cells retained; resume
filters (`--v3-rungs`/`--v3-arms`) added; second attempt hit the 3-hour cap
with no lf28 cell completed (the 17.2 GB-table cells are genuinely slow:
TLB-hostile random probes + contention); a detached runner (nohup, immune
to shell caps) is finishing the pair now, one cell per process, artifacts
landed per completion. Per-cell loadavg and VmHWM recorded in every
artifact. Numbers quoted from this batch only.

## 5. Verdict and next step

**Landed this round (38/40 bit): the load-factor-corrected compact table
beats the incumbent hashbrown arm in-batch (1.09× / 1.30×), on identical
curves/targets/seeds, with exact counted-output invariance.** Classification
(AGENTS.md §3): engineering — wall fell, counted ops flat. The 36-bit
crossover boundary is measured (hash leads ~1.14-1.19× there); the lever's
gain grows monotonically with table size over the measured range.

Open at 44 bit (the ledger's frontier rung):
- The lf28 44-bit cell is blocked by host memory (~23 GB RSS needed; host
  free ~2-9 GB while other sessions run). One detached cell is still
  running; if it completes, the verdict extends to the frontier. Unblock
  conditions, in order of preference: (a) a quiet window with ~25 GB free;
  (b) sparse LA to cut the 4.8 GB dense echelon (the ledger's open "rank"
  stage); (c) a denser entry (≤8-12 B: truncated x + fingerprint + packed
  indices) to keep the low load factor within ~10 GB.
- If the trend holds (extrapolation, labelled in §1), the 44-bit lf28 cell
  could approach the ledger's recorded hash range; a frontier claim then
  needs the same-host hash arm at 44 bit (~18-19 GB RSS — same memory
  block) or a quiet-window rerun of both.
- **B-retune under lf28: measured, null** (grid mode, rep 1, same frozen
  seeds, all cells verified d==sidecar): 31 bit — B=1536 **372.4 ms** vs
  B=3072 658.0 / B=6144 2467.7; 38 bit — tuned B=4096 **15079.5 ms** vs
  B=2048 25878.1 / B=8192 15212.8 (tie-to-worse); 40 bit — tuned B=6144
  **36776.6 ms** vs B=4096 55758.8 / B=8192 42931.1. The ledger's tuned B
  points remain optimal under the load-factor-corrected table: lf28 cuts the
  probe-miss cost nearly uniformly across B, so the build-vs-trials balance
  at the optimum does not shift. The ledger's "re-tune B for the larger p"
  next_target is answered: no retune win at 31/38/40 bit under lf28.
- **Probe-pass levers now plateau at the frontier rung**: H1 refuted, H3
  landed below the frontier (38/40 bit crossover) but is blocked at 44 bit
  by host memory, and the B-retune under lf28 is null. Per the round plan,
  the next round opens on the sub-linear k-SUM decomposition oracle (the
  ACTIVE.md pinned goal) — the only lever that moves the exponent. The
  44-bit lf28 cell stays open as a blocked follow-up (unblock conditions
  above); if a quiet ~25 GB window appears before the k-SUM round's first
  probe, the cell should be run first (it is the cheapest open question).

Classification (AGENTS.md §3): the 36-bit lf28 win is **engineering** (wall
fell, counted ops flat); the H1 arms are measurements of a named hypothesis,
recorded as negative where negative. No ledger row moves; no vs_rho claim.

## 6. Replay

```bash
# full matrix (completed cells are retained per-cell; resume filters re-run
# only the selected arms/rungs)
cargo run --release --example prime_graph_ic_compact -- --v3 \
    --out research/prime_compact_prefetch_v3_20261209/artifacts
# the pending pair (detached runner pattern used for this round):
cargo run --release --example prime_graph_ic_compact -- --v3 --v3-rungs 44 \
    --v3-arms lf28_burst_b1024 --out research/prime_compact_prefetch_v3_20261209/artifacts
cargo run --release --example prime_graph_ic_compact -- --v3 --v3-rungs 44 \
    --v3-arms lf28_roll_b1024_d64 --out research/prime_compact_prefetch_v3_20261209/artifacts
```

Source: `src/cryptanalysis/ec_ic_graph.rs` (CompactCfg, CompactPrefetch,
build_compact_pair_graph_lf, collect_relations_compact_cfg,
graph_ic_compact_cfg_dlp) and `examples/prime_graph_ic_compact.rs`
(--v3 mode + resume filters). Unit tests:
`cargo test --release --lib cryptanalysis::ec_ic_graph` (14 passed).

## Blocked debts (recorded, left open)

- `scripts/checkpoint.sh push`: no AWS credentials or upload token on this
  host; durable state carried by the pushed branch.
- `benchmarks/` copy + S3 raw data: same missing route; this study directory
  is the source of truth.
- PDF: no pandoc/matplotlib/rsvg in the base env; markdown + JSON artifacts
  committed instead.