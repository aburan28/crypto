# Amadori (APS) scale study — run report, 2026-12-17

**Status:** local Rust run report; all numbers below are `[pcc:unverified]`.
No PCC claim, leaderboard row or speed claim is made; no deployed-curve
attack; no M31 evidence; the inventory signature is a seal, not custody.
Wall-clock and `time -v` figures are host observations for the frozen memory
band check and the frontier declaration, not benchmark claims; the
counted `cold_total` figures are deterministic operation counters, not host
speed. The 52-bit probe, the 48-bit calibration and the 56-bit panel are
feasibility/scaling measurements under the frozen protocol, not a ranking
against any reference arm.

**Tracking PR:** isogeny-labs/crypto#8537 (branch
`opencode/aps-scale-56-64-20261217`).
**Protocol:** `experiments/EXP-AMO-SCALE-PROTOCOL.md`, frozen at
`778edf60eb`, amended pre-run at `8c9b150955` (amendment 1: driver reality,
P2 anchor relabelled) and at `e1a04a7642` (amendment 2: K-D discharged,
two-point fit, recomputed projections, 60-bit gate closed).
**Records:** `runs/scale-20261217/probe48/` (48-bit calibration, loose),
`runs/scale-20261217/probe/` (52-bit probe, committed as `.json.xz`),
`runs/scale-20261217/panel/rep{0,1,2}/` (56-bit panel, committed as
`.json.xz`; seals, `run-summary.json` and the `time -v` logs plain, per
amendment 2 §5).

**Host:** `wrx90`, AMD Ryzen Threadripper PRO 9975WX (64 CPUs online),
Linux 7.0.0-48-generic x86_64, `MemTotal` 143,171,256 kB (136 GiB).
Isolation: every invocation ran under `exp compute` (cgroup cap 44 GB;
binding parent `experiments.slice` `memory.max` = 42,949,672,960 B =
42.95 GB). Durable jobs `g3-scale-20261217` (panel) and
`g3-replay-panel-20261217` (replay phase).

**Fixture (all panel runs):** `A3-56`, `p = 72057594037927931`,
`a = −3 mod p`, `b = 60`, `r = 72057594202405003`, `g = (2, 795920743654909)`,
generator spec `a3(bits = 56, residue_mod_4 = 3)`, `base_size = s = 21,564`.

## 1. Summary of outcomes

| run | size | s | entries s²/4 | peak RSS (measured) | attempts (hybrid) | cold_total | wall (time -v) | outcome |
|:--|:--|--:|--:|--:|--:|--:|--:|:--|
| calibration `probe48` | 48-bit | 5,392 | 7,268,416 | 1,978,812 KiB = 2.03 GB | 4 | 1,671,737,760 ns | 7:03 | found; native censored |
| probe `probe/` | 52-bit | 10,784 | 29,073,664 | 7,887,328 KiB = 8.08 GB | 11 | 19,828,241,376 ns | 25:11 | found; native censored |
| panel rep 0 | 56-bit | 21,564 | 116,251,524 | 31,499,216 KiB = 32.26 GB | 14 | 109,857,692,684 ns | 2:01:06 | found; native censored |
| panel rep 1 | 56-bit | 21,564 | 116,251,524 | 31,438,664 KiB = 32.19 GB | 8 | 62,775,825,496 ns | 1:34:37 | found; native censored |
| panel rep 2 | 56-bit | 21,564 | 116,251,524 | 31,502,592 KiB = 32.26 GB | 22 | 172,633,515,764 ns | 3:11:15 | found; native censored |

Every invocation exited 0 under its 6 h wall cap. In every replicate the
hybrid arm found ≥ 1 verified informative relation (`found_informative =
true`, `censored = false`), the join arm reproduced the hybrid verdict, and
the native arm was censored at 1 attempt with `cold_total` ≈ 27–33 s
(rep 0: 29,266,663,232 ns; rep 1: 26,801,359,972 ns; rep 2: 30,139,136,446
ns; probe: 32,781,748,754 ns; calibration: 34,520,619,374 ns).

The panel job's own unit cgroup reported `MemoryPeak = 32,332,787,712 B
≈ 32.33 GB` across the whole job; the per-invocation GNU `time -v` logs
above remain the authoritative record (an earlier "below band" observation
was a sampling artifact of the table-build burst between samples; zero
`oom`/`max` events at slice and service level, `NRestarts = 0`).

## 2. Memory scaling: the two-point fit is confirmed at a third point

Amendment 2 froze the two-point fit through the 48-bit and 52-bit
measurements: `RSS(s) ≈ 9.1 MiB + 277.5 B × s²/4` (B = 277.5 B/entry =
0.271 KiB/entry; the single-point probe estimate 277.8 B/entry with F = 0
agreed within 0.2%). The 56-bit panel is the third, independent point
(prediction fixed before the panel ran, §3 of amendment 2):

| size | s | entries s²/4 | projected peak RSS | measured (KiB → GB decimal) | error |
|:--|--:|--:|--:|--:|--:|
| 48 | 5,392 | 7,268,416 | 2.027 GB | 1,978,812 KiB = 2.026 GB | 0.01% |
| 52 | 10,784 | 29,073,664 | 8.077 GB | 7,887,328 KiB = 8.077 GB | 0.01% |
| 56 rep 0 | 21,564 | 116,251,524 | 32.269 GB | 31,499,216 KiB = 32.255 GB | 0.04% |
| 56 rep 1 | 21,564 | 116,251,524 | 32.269 GB | 31,438,664 KiB = 32.193 GB | 0.24% |
| 56 rep 2 | 21,564 | 116,251,524 | 32.269 GB | 31,502,592 KiB = 32.259 GB | 0.03% |

All five invocations land within 0.25% of the projection, and every panel
invocation is inside the amendment-2 sanity band [26, 40] GB. The
entry-proportional term dominates: the fit's fixed term (≈ 9.1 MiB) is
invisible at every measured size.

**Unit note (carried from amendment 2):** GNU `/usr/bin/time` `kbytes` is
KiB (`ru_maxrss` on Linux); the earlier session shorthand "≈ 271 B/entry"
conflated KiB with decimal B — the corrected figure is 277.5 B/entry, and
every verdict that used 271 holds unchanged at 277.5.

## 3. Timing observations (descriptive; no speed claim)

Per-attempt hybrid `cold_total` is constant within a replicate to the
nanosecond scale across arms and replicates:

| run | attempts | cold_total (ns) | per-attempt (s) |
|:--|--:|--:|--:|
| calibration 48-bit | 4 | 1,671,737,760 | 0.4179 |
| probe 52-bit | 11 | 19,828,241,376 | 1.8026 |
| panel rep 0 | 14 | 109,857,692,684 | 7.8470 |
| panel rep 1 | 8 | 62,775,825,496 | 7.8470 |
| panel rep 2 | 22 | 172,633,515,764 | 7.8470 |

The 56-bit per-attempt cost is 7.847 s in all three replicates (spread
< 0.001%), inside the frozen P2 band [5, 200] s. Cold cost is dominated by
the counted informative search; wall time is dominated by the pair-table
builds (s²/4 inserts per attempt), which are not inside `cold_total` — the
same cold-vs-wall pattern as the 52-bit probe (cold ≈ 20 s, wall ≈ 25 min).

Hybrid-vs-join `cold_total` parity is descriptive here (no acceptance
criterion rides on it at scale): |hybrid − join| = 1,365 ns (rep 0),
1,412 ns (rep 1), 1,585 ns (rep 2) — ≤ 1.6 µs, ≈ 1e-8 relative, the same
arm-identity as the RH panel measured at 31–48 bits.

**P2 wall clause — recorded deviation.** The frozen P2 clause "wall median
per replicate ≤ 2 h" is exceeded by the median invocation wall
2:01:06 (rep 0) by 66 s (0.9%); rep 1 (1:34:37) is inside, rep 2
(3:11:15) is over. The per-attempt clause holds as quoted above, and the
6 h cap holds for every invocation (F1 acceptance is unaffected). The
deviation is recorded here per the protocol's own deviation rule; the
frozen text is not rewritten. The frozen wall model rested on the
falsified 88–96 B/entry era estimate and did not account for the
three-arms-per-invocation structure (the P2 anchor relabelling in
amendment 1 addressed only the per-attempt anchor).

## 4. Determinism

The 48-bit calibration rerun reproduces the independently replayed merged
`rh-20261216` A3-48 rep 0 hybrid record exactly — `attempts_used = 4`,
`costs.cold_field = 1,671,737,630`, `costs.cold_group = 130`,
`costs.cold_total = 1,671,737,760 ns`, byte-for-byte on the counted fields
— so the calibration point of the fit is the same computation as the
merged panel, with peak RSS the only new observable. The panel fixture is
the deterministic `prime_fast::find_a3_curve(56, 3)` generator, not a
literal; every record carries the generator spec so the replay tool
regenerates the curve from the spec alone.

## 5. K-rule evaluation and the frontier declaration

- **F1 holds**: hybrid completed all 3 replicates at 56 bits within the
  6 h cap, each with ≥ 1 verified informative relation.
- **K-A does not fire**: no replicate was capped, OOM'd or failed; zero
  `oom`/`max` events.
- **K-B fires**: F1 holds and the 60-bit gate is closed by measurement
  (amendment 2 §3–4: the gate requires `B_probe × s60²/4 ≤ 37.4 GB`, i.e.
  `B_probe ≲ 80 B/entry` at `s60 ≈ 43,116`; measured B = 277.5 B/entry,
  projected 60-bit peak 128.9 GB ≫ 37.4 GB and ≫ the 42.95 GB effective
  cap). **The 56-bit frontier is declared**; 60-bit hybrid/join is blocked
  pending a space-reduced/streaming table implementation (separate future
  goal; not a cap raise). 64-bit (projected ≈ 516 GB) remains blocked as
  frozen. No 60-bit run was scheduled.
- **P2 holds on the per-attempt clause** (7.847 s ∈ [5, 200] s, constant
  across replicates); the wall clause is over by 0.9% — deviation recorded
  in §3. **P4 holds**: attempts per case ∈ [2, 32] at every executed size
  (8, 11, 14, 22 observed; 4 at calibration).
- **Band check passes**: per-invocation peak RSS ∈ [26, 40] GB for all
  three replicates (§2).

Machine-RAM note (deviation from the frozen text, recorded): amendment 2
cites "91G machine RAM"; the measured `MemTotal` on this host is 136 GiB
(146 GB decimal). No verdict changes — the 60-bit projection (128.9 GB) is
bound first by the 37.4 GB frozen gate and the 42.95 GB effective cgroup
cap, and the 64-bit projection (≈ 516 GB) exceeds both readings.

## 6. Storage, seals and replay (amendment 2 §5)

Records over GitHub's 100 MB limit are committed as `<name>.json.xz`
(`xz -9 -k`; originals never rewritten): each 56-bit record is 231,025,9xx B
loose and ≈ 45.7 MB compressed (ratio ≈ 5.05×), under the limit. Seals
(`RECORDS.sha256`, `INVENTORY.json`, `inventory.key`), `run-summary.json`
and the `time -v` logs are always plain. `probe48/` is committed loose.
S3 transport (`tools/artifacts`) is unavailable on this box (no AWS
credentials) — declared deviation; checkpoints travel via a git ref and
records via the git transport.

Replay semantics: `aps_receipt_replay <DIR>` scans `*.json` entries (the
`.xz` siblings are ignored by the scan), checks `RECORDS.sha256`, then
per-record A1–A5 verification (pair-table rebuild dominates) and the
signed inventory. For `.xz` directories the hydrated bytes must match the
seals exactly (`xz -d`); replay then runs in the hydration directory
(probe precedent: both probe replay tests PASS, `RESULT: PASS (3 verified,
0 skipped, 0 failed)`).

**Replay phase (R1/R2 acceptance).** Durable job
`g3-replay-panel-20261217` (started 2026-12-18T01:08:52Z) replays
`panel/rep0` → `rep1` → `rep2` → the hydrated form of `panel/rep0`
(rep0's three committed `.xz` blobs `xz -d`-hydrated into a fresh dir
with byte-identical seals, proving the `.xz`-only committed form
replays; technique per the probe's hydrated-dir precedent),
stop-on-failure, on the merged tree. The `.xz` blobs are staged outside the
sealed directories during the phase (the inventory scan rejects unrecorded
files) and moved back before the records commit. Results:

- `panel/rep0`: RESULT: PASS (3 verified, 0 skipped, 0 failed) — 2026-12-18T01:08:52Z→13:56:18Z (12h47m, box under swap pressure), seal `RECORDS.sha256: OK (5 entries)`, inventory `INVENTORY.json: OK`
- `panel/rep1`: RESULT: PASS (3 verified, 0 skipped, 0 failed) — →17:46:59Z (3h50m), seal OK (5 entries), inventory OK
- `panel/rep2`: RESULT: PASS (3 verified, 0 skipped, 0 failed) — →22:59:32Z (5h13m), seal OK (5 entries), inventory OK
- hydrated rep0 dir: RESULT: PASS (3 verified, 0 skipped, 0 failed) — 22:59:32Z→2026-12-19T05:14:35Z (6h15m), seal OK (5 entries), inventory OK; the hydrated bytes matched the seals exactly (verified at hydration time)

Phase total: 2026-12-18T01:08:52Z → 2026-12-19T05:14:37Z, exit 0.
The join arm is intrinsically ~4–5× heavier than the hybrid arm
(~17.5 GB peak RSS per record), and box swap pressure during the phase
stretched the walls; all twelve records verified with zero failures.

## 7. Negative, failed and inconclusive findings (included by rule)

- **K-D fired on the probe and P1 is falsified**: probe implied
  B = 277.8 B/entry ∉ [40, 200] and peak RSS 7.89 GB > 4.0 GB; the frozen
  88–96 B/entry model under-measured by ≈ 2.9–3.1× at 52 bits. Discharged
  by amendment 2 (recompute + amend before any panel run), as the protocol's
  own K-D procedure requires.
- **The P5 band [8, 13] GB was superseded pre-panel** (amendment 2 §4): the
  amended expectation 32.25 GB ± band [26, 40] GB is what the panel measured.
- **The earlier "below band" RSS reading was a sampling artifact**, not a
  failure: the table-build burst peaked between samples; the cgroup unit
  peak (32.33 GB) and the per-invocation `time -v` peaks (32.19–32.26 GB)
  agree with the fit.
- **The 60-bit gate is closed by measurement, not by a failed run**: no
  60-bit invocation exists; the block is the projection under the measured
  B (K-B), declared in amendment 2 and re-affirmed by the panel outcome.
- **The 91G machine-RAM figure in the frozen text does not match the
  measured `MemTotal`** (136 GiB); recorded in §5, no verdict changes.

## 8. Pointers

- Frozen protocol + amendments:
  [`experiments/EXP-AMO-SCALE-PROTOCOL.md`](../experiments/EXP-AMO-SCALE-PROTOCOL.md)
  (K-rules §"Frontier acceptance", fit §"Calibration measurement",
  storage §5).
- Records: [`probe48/`](probe48/), [`probe/`](probe/),
  [`panel/rep0/`](panel/rep0/) … [`panel/rep2/`](panel/rep2/) (each with
  `RECORDS.sha256`, `INVENTORY.json`, `inventory.key`, `run-summary.json`,
  sealed records; 56-bit records committed as `.json.xz`).
- RSS logs: `probe48-rss-time-v.txt`, `probe-rss-time-v.txt`,
  `panel-rep{0,1,2}-rss-time-v.txt` (siblings of the run directories).
- Replay tool: `src/bin/aps_receipt_replay.rs`; verification core
  `src/cryptanalysis/aps_receipts.rs` (A1–A5), `pair_workload` recomputation.
- Visual record: [`RUN_VISUAL.svg`](RUN_VISUAL.svg) (graph source),
  `RUN_VISUAL.png` (150 dpi render), `RUN_REPORT.pdf` (this report + graph);
  copies in [`benchmarks/20261217-aps-scale-56bit-panel/`](../../../benchmarks/20261217-aps-scale-56bit-panel/).