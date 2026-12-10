# PROTOCOL amendment 1 — amortization formula and per-instance need_cols

**Date:** 2026-12-09, frozen before the corrected run. Supersedes the
amortization formula and the need_cols handling of PROTOCOL.md §Metrics.

1. **Amortization formula.** The frozen formula
   `amortized_cold_i = shared_setup + online_i` adds the full setup to every
   target, which is the shared-build *single-target* cold, not the amortized
   one. The amortized cold per target over k targets sharing one setup is

       amortized_cold = (shared_setup + sum_i online_i) / k

   Both are reported: `median_amortized_cold_ms` (the headline secondary
   metric, k and the shared cost named per AGENTS.md) and
   `median_sharedbuild_single_target_cold_ms` (shared_setup + online_i, the
   per-target view). The per-target arm (own build) remains the third column.
2. **need_cols.** The driver passed `need = 49` for every instance; instance A
   has 24 anchors, so its collector could never reach rank 49 and every shared
   A run failed (recorded as arm_failure rows, kept). need is now `A + 1` per
   instance (25 at A, 49 at B/C), matching iteration 2's frozen convention.
3. No other parameter changed; seeds, base seeds, arms, caps unchanged.
