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

**Status: lf28 is a measured win at 36 bit; H1 (deeper block / rolling
window) is refuted at 36 bit and null-to-worse at 44 bit; the two lf28
44-bit cells are the open pair** (17.2 GB tables, ~22.7 GB RSS, genuinely
slow under contention — first resume attempt hit the 3-hour shell cap with
no cell completed; a detached runner is finishing them now).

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
- **H3 (cluster lines / load factor): supported at 36 bit** — halving the
  load factor (2× capacity, 268 MB table) cuts the cold total 21–32% at the
  L3 boundary. The 44-bit question (fully DRAM-bound, 17.2 GB table) is the
  open pair.
- The 44-bit in-batch reference (469.5 s) reproduces the v2 batch's
  480.2 s within 2.2%, so the wall comparison across batches is sound.

## 2. Instances and seeds (inherited from the predecessor study)

36 bit: p = 68719476731, a = p−3, B = 3072, reps 1–2. 44 bit:
p = 17592186044399 (2^44−17, the ledger anchor), a = p−3, B = 24576, rep 1.
Fixture seeds: master `0e761e3d45cd37e06bcd83d9721067eebf465a09cbdea31900f5af1df97c7a39`,
derivation `prime-compact/fixture/v1`; engine seed `fixture ^ 0x1c1c1c1c`.
No new seeds — the round re-runs the same cells with different probe-pass
configurations, so the predecessor study's artifacts are the paired
references.

## 3. Output-pinned invariance

13/13 completed cells: counted outputs (trials, hits, independent/dependent
rows, rank, sign mismatches, recovered d) EXACTLY equal to the predecessor
study's v1 compact artifacts at the same (rung, replicate) — including the
rolling and 4096-block arms (the restart-alignment condition of PROTOCOL.md
§4 holds at restart_every=16384). The block-4096 arm's trial count is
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

## 5. Verdict and next step (to be completed when the lf28 44-bit cells land)

- If `lf28_burst` beats the 44-bit in-batch reference (469.5 s) beyond the
  ~±10% batch drift: the load-factor lever generalizes to the DRAM-bound
  regime; the named next lever is the memory side of the same trade (lf28
  doubles the table to 17.2 GB / ~23 GB RSS — a denser entry, e.g. truncated
  x + fingerprint + packed indices at ≤8–12 B, could keep the low load
  factor within this host's memory).
- If it does not: the probe-pass lever class is exhausted for this pipeline
  shape at 44 bit (best remains ~470 s vs the ledger's 228–280 s hash
  range, cross-study), and the next round opens on the sub-linear k-SUM
  decomposition oracle (ACTIVE.md pinned goal) — the only lever that moves
  the exponent.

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