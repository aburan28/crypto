# Durable ecbench re-expression of the resgcd m=3 oracle-cost comparison

**Date:** 2026-12-10 · **Harness:** `ecbench` · **Status:** diagnostic
size sweep, **not** a `vs_rho` claim. All rows runner-checked (`[k]G = Q`)
and replay-audited bit-identical.

## What this is and why

The PKM Vélu-chain resgcd m=3 lead was measured with the separate `ic bench`
cost model as a single t=14/18-bit per-call snapshot (half+NTT 2937 G/call,
grid 5866 G/call, ratio 0.50). That run is ~4–6 h per oracle call, so it fits
neither the 80-min isolab cap nor this container's restart cadence, and it was
wiped by container restarts four times. This note re-expresses the same
oracle-cost comparison inside `ecbench` as a bounded, **verified**,
**replay-audited** `ic.pipeline` size sweep that completes **locally in
minutes**, removing the durability problem for the small-cell regime.

## Method

- ecbench `ic.pipeline` → `solve_ic_prime` builds the same
  `ic_framework::pkm_semaev` oracle the `ic bench` cost model uses (same code
  path; counts comparable). No Rust change.
- Factor base `prime-isogeny:t=T,seed=0,aux=ordinary`; targets `walk`; bound by
  `max_trials` with **no** wall budget (`solver_budget_seconds=0`) so each run
  is deterministic and replay-reproducible (a wall budget makes rows
  non-replayable; exhausted rows are not replayable either — only completing,
  verified solves are).
- Arms per cell: `rho.negation` (floor); `pkm-semaev:m=3` with
  `engine=resgcd`, `+gcd=half`, `+mul=ntt`, `+gcd=half,mul=ntt`; and
  `engine=exhaustive` (the grid reference).
- Cells (t : bits), `prime_search` seed 101, 2 targets each:
  4:14, 5:15, 6:16 (all six arms); 7:17, 8:18 (rho + resgcd+½+ntt + grid).
- Per-call field mults = relations-phase
  `(pkm_resgcd_tree_fp_mults + pkm_resgcd_gcd_fp_mults)/targets_tried`
  (grid: `pkm_grid_fp_mults_uncharged/targets_tried`).
- Every cell passed `ecbench verify --replay-all` (`identical`, 0 problems);
  receipts in `sessions/cell_t*/replay_receipt.json`.

## Results — per-call field multiplications

| t | bits | grid | resgcd | resgcd+half | resgcd+ntt | resgcd+½+ntt | resgcd+½+ntt / grid |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 4 | 14 | 7,440 | 66,609 | 67,905 | 66,609 | 67,905 | 9.13 |
| 5 | 15 | 51,232 | 418,384 | 422,512 | 418,384 | 422,512 | 8.25 |
| 6 | 16 | 378,944 | 2,722,143 | 2,736,542 | 2,722,143 | 2,736,542 | 7.22 |
| 7 | 17 | 2,912,384 | — | — | — | 18,384,296 | 6.31 |
| 8 | 18 | 22,831,360 | — | — | — | 127,461,441 | 5.58 |

(First target per cell; the second target gives per-call within ~0.6%.)

![per-call scaling](percall_scaling.png)

## Findings

1. **The re-expression works and is durable.** Every arm runs as an
   `ic.pipeline` oracle, every row verifies, every cell replays bit-identical.
   The whole sweep runs in minutes locally, so it cannot be wiped by a restart
   — the durability problem is solved for this regime.

2. **At small sizes the grid is cheaper than resgcd** (ratio 9.13 at t=4). This
   is the *opposite* of the t=14 snapshot (0.50) and is expected: the grid's
   advantage is at small factor bases.

3. **half-GCD and NTT are overhead at small t, not speedups.** resgcd+half /
   resgcd(classical) = 1.019, 1.010, 1.005 at t=4,5,6 (half is 0.5–2% *more*);
   resgcd+ntt = resgcd exactly (1.000). They are asymptotic optimisations whose
   constant overhead only pays off at large polynomial degree (large |V|); at
   t ≤ 6 they do nothing. The t=14 win of resgcd+½+ntt over classical therefore
   comes from a regime above t=8 that these cells do not enter.

4. **Exponent difference — the crossover mechanism.** Log-linear fits of
   per-call cost vs t: grid ≈ **7.46× / t-step** (slope 2.01), resgcd+½+ntt ≈
   **6.59× / t-step** (slope 1.885). The grid's per-call cost grows faster in t,
   so resgcd+½+ntt must eventually overtake it. The measured ratio falls
   monotonically 9.13 → 8.25 → 7.22 → 6.31 → 5.58 across t=4→8, in the direction
   of the t=14 crossover — independent, replay-audited corroboration of the
   `ic bench` result's direction.

## Limits (honest scope)

- **The crossover itself is out of small-cell reach.** A linear-in-t fit of the
  log-ratio predicts crossover (ratio = 1) at t ≈ 22 and ratio ≈ 2.64 at t=14,
  whereas the merged `ic bench` t=14 is 0.50. The small-cell trend therefore
  *undershoots*: the half/NTT speedups accelerate above t=8, which these cells
  do not capture. Reaching t ≈ 12–14 costs ~hours per call again (t=8 already
  takes 129 s; each +1 t is ~6.6×), i.e. the same wall as the original run, now
  at the verified-solve level. ecbench removes the durability problem for small
  cells; it does **not** make the decisive t=14 crossover point cheap. That
  point still needs the durable-host path (unreachable from this session) or
  the merged `ic bench` snapshot, which remains the evidence for the crossover.
- **|V| is not monotonic in (t, bits)** for `prime_search` curves (|V| = 99,
  115, 77, 551 at t=4..7), so the t-based exponent fits carry curve-to-curve
  noise. A cleaner sweep would fix |V| with explicit curves.
- **GAE / wall are not cross-arm comparable** (per-arm `ns_per_add`
  calibration differs); only the counted field multiplications are compared
  here. This matches the audited caveat on the t=14 snapshot.
- Small cells are overhead-dominated: index calculus is far above the rho floor
  at every cell (S/floor ≫ 1), as expected at these sizes; this says nothing
  about the asymptotic vs-rho question, which the lead verdict already settles
  (resgcd costs more than rho).

## Verdict

The lead verdict is unchanged: the resgcd m=3 oracle costs more than rho. This
note adds a durable, verified, replay-audited foundation at t=4–8, measures the
per-call cost structure reproducibly, shows half/NTT are asymptotic (overhead
at small t), and quantifies the exponent gap that drives the eventual
resgcd+½+ntt vs grid crossover — while stating plainly that the crossover point
itself (and the t=14 snapshot it confirms) remains expensive to reach in any
harness.

## Provenance

- ecbench binary SHA-256 `7025df2570c70dd64a4e29ab20b6919846c54a0c5318b27da938a8d971bbf154`,
  built from crypto `53670cb7e6` (origin/feat/sharp-knuth-dy6gjd); the same
  oracle surface exists on `main`.
- Raw evidence: `sessions/cell_t{4..8}_b{14..18}/` (session.json, records.jsonl,
  spec.json, plan.json, host.json, replay_receipt.json). Summary:
  `percall_summary.tsv`; derived numbers: `analysis.json`.
