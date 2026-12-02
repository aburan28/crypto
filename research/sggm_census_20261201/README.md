# `sggm_census`: implementation and first run (2026-12-02)

**Kind.** Tool + first census. **Spec.** `SPEC.md` in this directory (1,323 lines). **Binary.**
`src/bin/sggm_census.rs` (3,065 lines). **Snapshot.** `check-20261202.json` (the `--check`
output, which also carries the full 122-row census).

## What it does

Reads the committed IC records the spec names — the leaderboard
(`docs/ic/leaderboard.json`), the six ecbench session arms
(`research/ecbench_factor_bases_20261013/sessions/`), the browser yield mirror, and the
boundary ledger only when asked — and writes `sggm-census/v1` JSON. δ is a fraction of
subgroup labels: `δ_capacity = min(1, h·Σ_j C(B+j−1,j)/N)`, `f = relations/attempts`,
`δ_used = max(δ_capacity, f)`, and `1/δ_used` is compared with `√N`. A `kill` means the
lab's mapping of ePrint 2026/384 to EC IC gives no sub-`√N` bound; it is not a statement
that the arm is dead, and not a theorem about ECDLP (the bin prints this in `definitions`
and `--help`).

## Checks

- `cargo test --bin sggm_census`: **7 passed**, 0 failed. A perturbed golden table makes
  `--check` exit 3 (negative control).
- `sggm_census --check`: **exit 0**; 8 checks, all `ok`. The `audit_table` check matches
  **116/116** overlapping ids (188/188 with `--include-derived`, 194/194 with
  `--include-derived --include-capacity-only`) against the golden
  `research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json` on
  `delta_used` and `inv_delta` to 1e-12 (208 audit rows); the `manual_arithmetic` check
  reproduces the fp10 and prime20 by-hand values; the session/yields checks match row for
  row.

## First census

| field | value |
|:--|:--|
| rows | 122 (116 leaderboard + 6 sessions) |
| kills | 5 (all session arms; 0 leaderboard) |
| permissive | 72 |
| vacuous | 36 |
| batch-secondary | 9 |
| provisional / censored-zero / no-data | 0 / 0 / 0 |

The 5/6 session kills and the 0 leaderboard kills reproduce the spec's dry run (§3.5).

## Recorded deviations from the spec

1. **Session status.** §4.3 keeps only the success-status rows, but §3.2/§4.8 require six
   arms and the two `koblitz17-algebraic` arms are committed as `exhausted` (200 attempts,
   0 relations). The bin accepts the success status or `exhausted` when both counters are
   present and flags `record_status_exhausted`. Filtering them would leave four arms and
   three kills, contradicting `summary.kills = 5`.
2. **Session scan universe.** The session reader is scoped to
   `research/ecbench_factor_bases_20261013/sessions/` to preserve the landed 122-row
   default; a whole-`research/` scan would pull in later ecbench arms.
3. **`mapping_assumption`.** Stated once in `definitions.mapping_assumption` rather than
   as a per-row flag (the spec's sample row has `flags: []`).
4. **Yield mirror.** Equal mirror rows are skipped by default; `--check-overlap` keeps them
   with a `mirror_duplicate` flag; disagreements flag both rows `source_disagreement`.
5. **`bound_group_ops_A` sample.** The spec's sample row prints `20.285...` (which is
   `sqrt_N_over_A`), while §4.4 defines `min(sqrt(N/A), 1/delta)`; the bin emits the stated
   minimum (`12.6615` for fp10) and treats the sample as a transcription error.
6. **`f = 0` with no capacity.** The guard table says `provisional`; the verdict table defines
   `censored_zero` for this case. The bin emits `censored_zero`, with no finite `1/delta` and
   the one-sided `fraction_upper_95`.
7. **Boundary rows.** The reconstructed value stays in `fraction` and `delta_measured` is
   null, matching the golden `table.json`.
8. **Summary counter.** `summary.skipped_schema` exposes the required skip count.

## Reproduction

```text
cargo build --bin sggm_census
target/debug/sggm_census --check --out research/sggm_census_20261201/check-20261202.json
target/debug/sggm_census --format table
```

Built and run at `c8bcaecacef` (the `--check` snapshot records the commit; `repo.dirty` is
true there because the bin was still untracked at run time).
