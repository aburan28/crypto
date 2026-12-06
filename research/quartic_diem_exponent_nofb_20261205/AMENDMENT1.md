# Amendment 1 (freeze 1b): C0 re-defined; secondary FPM quantity added [pcc:unverified]

Date: 2026-12-06. Made after Panel A was run and its C0 failed under the original definition (`c0_original.json`, `c0_diff.md`), before any q = 262147 solver run and before any stage-1 fit was used.

**Order slip, disclosed.** I edited `analyze.py` and ran `analyze.py stage1` (which regenerated `c0.json`, `stage1.json`, `prediction.json`, `PREDICTION.md`) before writing this file, against the instruction to write it first. Nothing here depends on 262147 data (none exists); the slip is only in the order of files.

## Cause of the original C0 failure (supplied by the coordinator, who verified it)

`src/cryptanalysis/plane_quartic_pic.rs` was optimised after the parent study, in commits c4d59e13df (2026-12-03, "Optimize sparse solves and divisor arithmetic for plane quartics") and 26dc1327b0 (2026-12-05, "Skip redundant equations in plane-quartic Picard reduction"): rank-bounded kernel tests (`forms_through_rank`), `gen_square` instead of a full product, `complete_reduced`, `residual_conic` reusing products, Barrett `mulu`. Outputs are identical; only the counted F_q multiplications of the Picard arithmetic fell (about 30%). The parent's `source.sha256` never hashed this file, which is why its source check flagged only three files. I did not verify the commits myself (no git use here).

## Amended C0

C0 is identity with the parent's rows on the fields that enter the fitted cost and the certificate: certified, ok, recovered, group_ops, rel_mul, rel_add, la_mul, la_add, idx_lookups, idx_inserts (so native_all and GAE at w = 1, 0.1, 0), relations, rels_by_lp, decomp_trials, attempts, core_rows, core_cols, core_nnz, idx_points, fb_samples, la_fallbacks, la_fallback_rescues, la_fallbacks_skipped, sq_dim, sq_nnz, t_secret, r, order. `cantor_mul` (= pic_mul) and `cantor_inv` are removed from C0 and reported separately as "Picard arithmetic cost, instrument-dependent".

Result on Panel A, from `c0_original.json` (the original mismatches name only `cantor_mul` on 160 rows and `cantor_inv` on 34) and confirmed by the amended `c0.json`: **amended C0 holds, 160 of 160**; original C0 fails, 0 of 160, and is reported as failed. Picard counter new/parent over all rows 0.704.

## Other changes to `analyze.py` (freeze 1 file kept as `analyze_freeze1.py` in the scratchpad)

1. `PIC_FIELDS` and the Picard summary in `c0.json` (`original_C0_holds`, `picard_rows_differing`, `picard_cantor_mul_ratio_new_over_parent`).
2. New quantity `fpm` = cantor_mul + 10 cantor_inv + rel_mul + la_mul (R13-A style field-multiplication total). **Secondary and instrument-dependent** (the Picard counter changed with the code); fitted, predicted and its exponent reported, not scored by Q1-Q5.
3. Integrity and scorecard inputs report both C0 verdicts.
Q1 is now: amended C0 holds (and the original C0 failure is reported as such).

The amended `analyze.py` and this file are hashed into `frozen.sha256` (freeze 1b). PROTOCOL.md is unchanged; this amendment supersedes its section 3 C0 definition and the stop rule for the Picard fields only.
