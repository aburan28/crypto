# learnbound: the C1 learning-run charge (dev, not frozen)

Status: **dev, not frozen**. Nothing here is a protocol result. Every number is [pcc:unverified].
Three p1009 targets (t0000–t0002 of the l1c1-cost run, their recorded collect and stream seeds), arm `l1c1`, HOOKS=1.

## What `f4_record` does beyond the counted F4

`f4_fp::f4_record` is the production F4 (`f4_with_arithmetic`, `TraceMode::Record`). Its pair-row reduction and its
RREF go through `count_ops`, so they are already charged through the jv_bitops hooks (inside `nagao`; 713,517 field
ops for the t0000 learning run [pcc:unverified]). The one uncounted extra is `tracked_rref_contributors`, called once
per F4 step on the copied nonzero reduced pair rows (dense over the free columns). It is a second, column-by-column
Gauss–Jordan with contributor bitsets, used only to select which pair rows enter the trace.

`learning_bound` charges `steps·(R·C·rank + R·rank·⌈R/64⌉)` with R = 231, C = 255 (the whole F4 matrix: reducers,
pair rows and all columns), giving 6·(231·255·231 + 231·231·4) = 82,922,994 multiply-adds. The tracked RREF's actual
input is 261 rows × 453 columns summed over the 6 steps (at most 74 × 101), with rank 141 in total.

## Measured (instrumented copy of f4_fp.rs, `f4_fp.dev.patch`)

| target | frozen bound | full RREF exact (madds + norm + Fermat) | trimmed RREF exact | OR words |
|---|---|---|---|---|
| t0000 | 82,922,994 | 314,749 | 228,515 | 5,202 |
| t0001 | 82,922,994 | 314,565 | 228,186 | 5,200 |
| t0002 | 82,922,994 | 314,382 | 228,313 | 5,194 |

So the bound is about 263× the work done [pcc:unverified]. In bitops that is 1.1278e11 charged against 4.28e8 counted
(full RREF) or 3.11e8 (trimmed).

- **C (accounting only):** the same tracked RREF, charged by its exact count. Descent window: t0000 0.793, t0001 0.915,
  t0002 0.764 of A. About −1.124e11 bitops per target, which is about 6.7% of the 1.677e12 end-to-end mean. **This is
  accounting**: the same work, counted more tightly. It is not an improvement under the owner rule.
- **D (algorithmic):** `LEARN_RREF=trim` eliminates only over the pivot row's nonzero entries right of the pivot. The
  entries left of the pivot are provably zero in rows r..n, so every value, pivot and contributor set is unchanged.
  This saves about 86k multiply-adds (1.17e8 bitops) per target: 0.9997 of C's descent, about 0.007% end to end
  [pcc:unverified]. That part is algorithmic, and negligible.
- A fused alternative, which tracks contributors inside the production `rref32_deferred`, would save at most the
  remaining 3.1e8 bitops. It would also change the trace, because the incremental elimination order gives different
  contributor sets, so it is not identity-preserving. It was not prototyped.

## Identity

- A (frozen `l1c1_cost_counted`, rerun here) equals the frozen run's `arm-l1c1.primary.counted.det.json`
  byte for byte on all three targets (`det.sha256.txt`).
- B (dev binary, default env) equals A byte for byte, so the instrumentation does not perturb the arm.
- A, B, C and D have identical rows, scalar, solution chain (`chain_at_end`), accepted_at, tau, tau1, processed and
  trace tallies. Every counted component except `learning_bound` is also identical (`compare.json`). The trace's
  SHA-256 is the same in full and trim mode (`learndev.jsonl`, 50c259e7…), and is the same on all three targets.

## Files

`f4_fp.dev.patch`, `l1c1_cost.dev.patch` (applied to the l1c1-cost build tree), `runall.sh`, `compare.py`,
`compare.json`, `learndev.jsonl`, `det.sha256.txt`.
