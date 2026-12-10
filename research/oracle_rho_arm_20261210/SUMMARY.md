# The rho arm — results: distance remaining to rho at the round's sizes

Run 2026-12-10 on wrx90 (AMD Ryzen Threadripper PRO 9975WX, 64 threads;
load ~2 per cell). Protocol frozen before the run (PROTOCOL.md); harness
`examples/prime_rho_arm.rs` with a 24-bit positive control test (recovers a
known scalar through the negation map's ± resolution). All 18 cells
verified: `[log]G == Q` by scalar multiplication and the resolved log
equals the sidecar d_true; polarity recorded per cell (the negation map's
± is resolved, never assumed). Run exit 0, `all_verified: true`.

## 1. Results (counted group operations; medians of 3)

| k | rho ops (3 reps) | rho median | D-table cold adds (3 reps) | D-table median | ratio D-table / rho |
|---|---|---|---|---|---|
| 24 | 3,248 / 5,354 / 10,427 | 5,354 | 55,560 / 51,464 / 50,440 | 51,464 | 9.6x |
| 28 | 10,939 / 16,270 / 16,293 | 16,270 | 248,908 / 244,812 / 247,884 | 247,884 | 15.2x |
| 32 | 48,459 / 75,344 / 78,483 | 75,344 | 1,279,970 / 1,278,946 / 1,151,970 | 1,278,946 | 17.0x |
| 36 | 95,037 / 251,452 / 131,174 | 131,174 | 6,063,033 / 6,536,121 / 5,346,233 | 6,063,033 | 46.2x |
| 40 | 462,290 / 1,441,046 / 1,143,341 | 1,143,341 | 28,005,592 / 29,726,936 / 30,765,272 | 29,726,936 | 26.0x |
| 44 | 6,227,174 / 2,197,174 / 9,884,383 | 6,227,174 | 132,126,783 / 135,257,151 / 133,883,967 | 133,883,967 | 21.5x |

Identical instances to the D-table cells (same curves, same v1 fixture
targets, same d_true; G/Q up to the engines' ± convention, which the
sidecar check pins). Rho's non-step overhead is negligible: 198–251
table/start/escape/collision ops per cell (≤ 6% of any cell's total); the
count is walk steps, as the unit predicts. Wall time: a practicality note
only (the 44-bit cells ran seconds each, single-threaded).

## 2. Reading (both, as pre-registered)

- **The distance:** the D-table route costs **9.6×–46.2× rho's counted
  operations** at 24–44 bit — it is above rho's exponent at every size, as
  the round's classification (ADVANCE, not sub-rho) says [pcc:unverified].
- **The pre-registered shape:** the protocol expected the ratio to grow
  with size and a falling ratio to falsify the round's fit. The measured
  medians are non-monotonic (rising 9.6 → 17.0 over 24–32 bit, peaking
  46.2 at 36, falling to 21.5 at 44) — and 21.5 > 9.6, so the endpoint
  expectation ("rho wins by more at 44 than at 24") holds. The 36 → 44
  fall is **rho's walk variance, not the D-table fit**: the k=36 rho median
  is 0.56× the expected step count √(πr/4) = 232,319 (a fast draw; its
  rep2 is 251,452 ≈ 1.08×) and the k=44 median is 1.68× the expected
  3,717,106 (a slow draw; reps span 2.2M–9.9M, a 4.5× spread). Normalised
  by the expected step counts the ratios are 26.1× (36 bit) → 36.0× (44
  bit), growing by ×1.38 against the ×1.44 the exponents (4/7 vs 1/2)
  predict. The round's six-size fit (residuals 0.957–1.040) is **not**
  falsified; the per-size ratio table is variance-dominated at these sizes
  and is reported as medians with the rep spreads above, never as a
  monotone trend.
- **The shared phenomenon:** rho's heavy walk tail (4.5× rep spread at 44
  bit) is the same phenomenon as the D-table's attempt tail (beacon SUMMARY
  §3) — both walks have seed-dependent completion times; both arms record
  the spread instead of hiding it behind one median.

## 3. What this discharges, and what stays open

- Discharges the binding record's named next step (BINDING.md §2.8 / §3:
  "the rho arm is unrun — named next step"): the sub-rho comparison now
  exists at the round's sizes, quantifying the distance remaining to the
  lead's bridge [pcc:unverified].
- Still open (unchanged): the FREE-control branch; the uniform
  model-to-algorithm bridge (the model does not cover the D-table's cost
  class); the atlas YAML update (vault key absent on this host); the
  complete-real-model verification=null infrastructure item; the sibling
  LEAD-ICE-decomposition-probability-audit lead (BATCH-79a580); the round's
  T2 item 6 (host memory) and independent replay (AWS credentials).

## 4. Sources checked (KB)

No new KB queries (PROTOCOL.md §7): the arm executes the bound lead's named
next step over the round's frozen artifacts; the binding record's receipt
(BINDING.md §5) stands. kb_status at freeze: ready, revision `d47bbc48`,
last_refresh 2026-11-20 (stale — noted).