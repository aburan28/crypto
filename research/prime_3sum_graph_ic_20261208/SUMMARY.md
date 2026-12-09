# Results: triple-sum (3-decomposition) relation regime vs pair-sum graph (2-sum)

Study `crypto-prime-3sum-graph-20261208` · protocol v1 (`PROTOCOL.md`, frozen
before any run) · seed manifest `seed-manifest.json` (frozen pre-run; one
pre-outcome correction, commit `5249f8f05c`, recorded there) · branch
`research/prime-3sum-graph-20261208` · PR #7385 · Conductor T-55.

**Every number here is development evidence on a shared, non-isolated host,
`[pcc:unverified]`.** No vs_rho or crossover claim; no leaderboard row; no
VALIDATION.json. Counted quantities are the primary comparison; wall times
are practicality notes (load recorded per cell, see §6).

## 0. Decision (per protocol §6)

**The triple-sum lookup regime loses the paired cold end-to-end comparison at
every tested cell** (16/20/24-bit rungs at matched B = 64/160/400, plus the
pre-registered 24-bit crossover probe at B = 128/256): 22/22 IC cells
verified, and the 3-sum arm is 2.2×–138× slower cold at matched B. The
relation-yield gain is real (trials/relation improves 3×–68×, tracking the
B³/6p vs B²/2p density ratio), but it is outweighed everywhere in the tested
range by the dense table build (C(B+2,3) entries at ~52–127 ns/entry incl.
hash insert, vs B(B+1)/2 at ~31–42 ns/entry for the pair graph).

The pre-registered crossover prediction was **falsified in detail**: the model
predicted B* ≈ (12·p·ln B)^¼ ≈ 180–200 at p ≈ 2^24; the measured break-even
is B* ≈ 90–100 (§4). The direction (a crossover exists at small B) stands;
the model's constants were wrong (it priced a table entry at a trial's cost
and overestimated the 2-sum hit requirement). No "3-decomposition wins"
statement is made, per the ledger gate.

## 1. Instances (frozen by protocol rule, deterministic)

| rung | p | n (prime order) | a | b | G (canonical) | B (frozen ladder default) |
|---|---|---|---|---|---|---|
| 16 | 65519 | 65447 | 65516 (p−3) | 76 | (2, 25056) | 64 |
| 20 | 1048571 | 1048189 | 1048568 (p−3) | 44 | (2, 317355) | 160 |
| 24 | 16777199 | 16782299 | 16777196 (p−3) | 31 | (2, 5412647) | 400 |

p = largest prime < 2^b with p ≡ 3 (mod 4); a = p−3 preset held on all three
rungs (no coefficient fallback used). Targets: one public known-answer Q = [d]G
per cell, d from the frozen fixture seeds (validation-only sidecar).

## 2. Primary matrix — paired cold totals (median of 3 replicates, ms)

| rung | B | 2sum total | 3sum total | 3sum/2sum | 2sum build | 3sum build | 2sum rel | 3sum rel | tpr 2sum | tpr 3sum |
|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 64 | **0.32** | 3.24 | 10.1× | 0.06–0.12 | 1.84–3.00 | 0.16–0.18 | 0.58–0.73 | 47.3 | 15.8 |
| 20 | 160 | **1.24** | 63.5 | 51.2× | 0.38–0.45 | 58.8–63.6 | 0.69–0.75 | 1.37–1.55 | 89.0–95.4 | 6.4 |
| 24 | 400 | **9.87** | 1364.7 | 138.3× | 3.08–3.81 | 1352.7–1370.5 | 4.59–7.78 | 8.71–11.65 | 275.8–349.8 | 5.1 |

Per-replicate values in `artifacts/summary.json` and the per-cell records
(`rung<b>_rep<r>_<arm>.json`). Stage split: build = table build
(`pair_graph`/`triple_graph` timer), rel = relation collection (sampling +
elimination), la = linear solve. The 2sum arm's incumbent numbers reproduce
the boundary ledger's ladder behavior (tpr 89.0–95.4 at 20 bit vs the ledger's
89; 275.8–349.8 at 24 bit vs the ledger's 314).

Counted comparison (the primary unit): trials to full rank at matched B —

| rung | B | 2sum trials | 3sum trials | hits 2sum | hits 3sum | hit rate 2sum | hit rate 3sum |
|---|---|---|---|---|---|---|---|
| 16 | 64 | 3072 | 1024 | 180–201 | 749–773 | 0.061 | 0.74 |
| 20 | 160 | 14336–15360 | 1024 | 342–377 | 730–773 | 0.025 | 0.72 |
| 24 | 400 | 110592–140288 | 2048 | 1048–1308 | 1473–1504 | 0.009 | 0.73 |

3-sum hit rates (0.72–0.74) match the density model C(B+2,3)/p (0.70/0.66/0.64);
2-sum rates are below B(B+1)/2p because walked points are not uniform and the
pair graph collapses ~1–2% of sums. The 3-sum trial counts are block-quantized
(the solve finishes inside the first 1–2 blocks of 1024), so its tpr column is
a lower bound on the true density advantage; the 2-sum tpr matches the ledger.

Note the 3-sum arm's relation phase is *not* cheaper end-to-end at 24 bit
(8.7–11.7 ms vs 4.6–7.8 ms): the higher hit rate yields more dependent rows
(1473–1504 hits for 401 independent rows), and every hit pays an echelon push.
The yield gain lands in trials, not in elimination work.

## 3. Secondary probe — pre-registered 24-bit crossover (B ∈ {128, 256}, rep 1)

| B | 2sum total | 3sum total | 3sum/2sum | 2sum rel (tpr) | 3sum build |
|---|---|---|---|---|---|
| 128 | **11.33** | 24.75 | 2.18× | 10.76 (2603.7) | 23.99 |
| 256 | **11.76** | 257.48 | 21.9× | 10.24 (1163.5) | 254.89 |

Exploratory (single replicate), labelled as such per protocol. The 2-sum
relations phase is roughly flat-to-falling in B over 128→400 (tpr falls as
B² while the hit requirement grows only ~B·ln B), while the 3-sum build grows
as B³ at 90–127 ns/entry.

## 4. Measured break-even (derived, not measured directly)

3-sum build cost per entry (incl. stage-1 pairs + stage-2 triples + insert):
52 ns (B=64) → 67 ns (B=128) → 88 ns (B=160) → 90 ns (B=256) → 127 ns
(B=400). Setting build(B) = 2-sum relations(B) at p ≈ 2^24 gives break-even
B* ≈ 90–100 (build(96) ≈ 11 ms ≈ rel(96) ≈ 11 ms), versus the pre-registered
prediction B* ≈ 180–200. The prediction's two constants were both wrong in the
same direction: a table entry costs ~2–3× a walk trial (bigger value, more
collision handling), and the 2-sum hit requirement is below (B/2)·ln B trials
at these densities. [DERIVED-UNCERTIFIED — fit from the measured cells above;
the native commands that would certify a direct break-even measurement are
matched-B runs at B ∈ {80, 96, 112} on p = 16777199.]

## 5. Verification (all cells)

- 22/22 IC cells: `verified_dg_eq_q = true`, recovered d equals the
  validation-only sidecar, `sign_mismatches = 0`, factor-base logs 64/64
  verified, full rank (65/161/401/129/257 per cell).
- 3-sum witnesses re-added in the group on every hit (engine group-level
  self-check), mirroring the incumbent's check.
- Rho controls (9 Brent r-adding samples per instance, identical public
  point): medians 0.030–0.045 ms (16 bit), 0.096–0.176 ms (20 bit),
  0.606–0.842 ms (24 bit). One anomaly retained: `rung20_rep2` produced 8/9
  verified samples (`all_agree_d_truth = false` for that cell's control); the
  IC arms are unaffected (both arms verified there). No vs_rho claim is made
  at any size (IC is 10×–1700× rho's median here, consistent with the ledger).
- Failures/timeouts/caps: none hit (max_trials 5e7 cap never approached;
  largest cell 1.38 s).

## 6. Environment

Host `wrx90` (AMD Ryzen Threadripper PRO 9975WX, 64 threads), shared and
non-isolated; loadavg 5.25–5.39 around the run (recorded per cell); rustc
1.100.1; commit `5249f8f05c` (+ artifacts commit); `OPENSSL_DIR` from
miniforge3; CARGO_BUILD_JOBS=2. A 20 GiB swap file (`/swap3.img`, sudo) was
added before the test build because the host OOM-killed a 12.8 GB rustc
codegen (recorded in the session log; system change, reversible). Wall times
from this batch only; a contended rerun would drift (ledger caveat).

## 7. What this does and does not say

- Says: at matched B, in the generic-decomposition track, raising the
  decomposition arity to 3 via a dense lookup table does not pay for its
  B³/6 build at any B tested here (64–400) on p ≈ 2^16–2^24. This quantifies
  the boundary ledger's 2026-10-06 decomposition-row expectation ("2-decomp
  stays faster at these sizes; the density is the input for the larger-B
  design") on the graph engine's own triple-lookup variant, with the yield
  gain isolated (it is real: tpr 3×–68×) and the build cost isolated (it
  dominates: 1352–1370 ms of the 1365 ms median at 24 bit).
- Does not say: that 3-decomposition is useless (the S4 3-decomposition
  density at larger B remains the ledger's design input); that a compact
  table cannot shift B* (a ≤16 B/entry table with batched inserts would cut
  the 90–127 ns/entry — the build, not the arithmetic, is the cost); anything
  about sizes ≥ 31 bit (untested here; there the 3-sum table is combinatorially
  out of reach — B=1536 gives ~6·10^8 entries — while the ledger's 2-sum
  ladder runs to 44 bit).

## 8. Next step (named, per the success criterion)

The measured lever is the table, not the arity: at 24 bit B=400 the 2-sum arm
spends 3.1–3.8 ms building 80,200 entries (~42 ns/entry) and 4.6–7.8 ms
collecting 110k–140k trials (~32–55 ns/trial). The ledger's companion next
targets remain open and are now quantified against each other:
(a) re-tune B for larger p on the 2-sum engine (its relations phase falls with
B while its build stays B²); (b) a denser/cheaper table (≤16 B/entry, no
pow2 slot inflation) to move the 44→46-bit ceiling; (c) the sub-linear
k-SUM decomposition oracle (ACTIVE.md pinned goal) — the only route that
changes the exponent rather than the constant. This probe's own follow-on, if
the arity question is revisited: compact-table 3-sum at B ∈ {80, 96, 112} on
p = 16777199 to measure B* directly (§4).

## Replay

```bash
# frozen seed manifest (pre-run freeze; re-emits identically)
cargo run --release --example prime_graph_ic_3sum -- --manifest-only
# full matrix (primary + secondary probe), writes artifacts/
cargo run --release --example prime_graph_ic_3sum -- --secondary \
    --out research/prime_3sum_graph_ic_20261208/artifacts
```

Source: `src/cryptanalysis/ec_ic_graph.rs` (build_triple_graph,
collect_relations_3sum, graph_ic_3sum_dlp, prime3sum_fixture_seed) and
`examples/prime_graph_ic_3sum.rs`. Unit tests:
`cargo test --release --lib cryptanalysis::ec_ic_graph` (8 passed).

## Blocked debts (recorded, left open)

- `scripts/checkpoint.sh push`: no AWS credentials or upload token on this
  host, and this script version has no Git transport → `gate` fails; durable
  state carried by the pushed branch instead (blocker stated on PR #7385).
- `benchmarks/` copy + S3 raw data + progress-report regeneration for this
  run: blocked by the same missing S3 route; the study directory here is the
  source of truth.
- PDF of the report + figure: no pandoc/matplotlib/rsvg in the base env of
  this host; SVG figure + this report committed instead, PDF debt recorded.