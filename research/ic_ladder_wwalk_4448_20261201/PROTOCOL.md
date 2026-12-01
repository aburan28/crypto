# Protocol: the ladder panel's 44- and 48-bit cells, after widening the wwalk packing

Frozen 2026-12-01 before any data. Owner request (this session): "1-3", item 1: extend the
w-walk ladder to 44 and 48 bits. Parent study: [`../ic_ladder_wwalk_ksum_20261115`](../ic_ladder_wwalk_ksum_20261115/PROTOCOL.md)
(frozen 2026-11-15, amendment A1). Its test sessions P44 and P48 were refused at plan time:
`wwalk: coefficients up to 26397693883 do not fit the 32-bit packing` (`results/test/P44.log`).
Its train sessions T44, T48 and the selected parameters `results/params/params-{44,48}.json`
exist and are reused unchanged.

Scope (owner rules): generic prime curves, one target charged cold, no multi-target, no weak
families. Track: generic decomposition, bounded by √r; distance to matched rho is reported,
not gated. Every figure `[pcc:unverified]`; no leaderboard row.

## Code change (A2), storage only

`src/cryptanalysis/ic_boundary.rs`, `WalkTable`: the coefficient pair `(u, v)` was packed as
`(u << 32) | v` in a `u64`; it is now `(u << 64) | v` in a `u128` (map value and the
`collisions` list), and the plan check allows coefficients below `2^62` (`TW_COEF_BITS`, the
width `TargetWalk` already uses). `src/cryptanalysis/ecbench/methods.rs` plans the plain walk
with the same width. No group operation, key, walk step, jump or random draw changes, so the
counted cost of every run that fit before must be identical.

## Gate G0 (identity, before any new cell)

Re-run the parent's committed 36-bit test spec (`results/test/P36/spec.json`) restricted to its
w-walk arms (`wwalk-c1`, `wwalk-c2`, `wwalk-c2-aa`, `wwalk-c2-x06`) and `rho-neg`, all 48
measured runs, with the new binary. **Pass:** each arm's mean S at w = 0, 0.1 and 1 equals the
parent's `results/analysis/results.json` value exactly (same 48 runs, deterministic counted
cost). A mismatch stops the study; the change is reverted.

## The new cells

`SIZES="44 48" node make_specs.mjs test` in the parent directory, with the committed params,
gives the frozen test specs P44, P48 (arms, targets, seeds and rounds exactly as registered on
2026-11-15). Run on one RunPod CPU pod (owner-approved route of the parent study; this session's
owner request), ecbench built on the pod from a hash-checked archive of this branch's commit;
`verify --replay-all` at 44 bits and `--replay 60` at 48 bits, as the parent's `pod/run.sh`.

## Predictions (the parent's registered L1/L2 predictions, applied to 44 and 48 bits unchanged)

- **L1.** Paired S(wwalk-c2) / S(rho-neg) in [1.75, 2.15] at w = 0 and w = 0.1, ≤ 2.45 at w = 1;
  wwalk-c2 / ksum5 ≤ 0.25. Kill: ratio > 2.5 at ≥ 40 bits, or wwalk/ksum5 > 0.40.
- **L2.** ksum6 and ksum7 below ksum5 (interval upper ends < 1 at w = 0.1); kill if the upper end
  is ≥ 1.
- **N1 (new, scaling).** The wwalk-c2 / rho-neg ratio does not trend down across 36 → 48 bits:
  the 48-bit point estimate is ≥ 0.9 × the 36-bit one (1.66). A ratio that keeps falling would
  be a constant-factor trend worth a longer ladder; a flat one confirms the plateau.

## Reporting

`README.md` with G0, the cells' band tables, paired ratios with bootstrap intervals, the
predictions table and the distance to rho at every weight; raw sessions out of Git (artifact
policy), SHA-256 in the README.
