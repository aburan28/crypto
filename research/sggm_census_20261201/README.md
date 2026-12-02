# SGGM delta-census: implementation specification and dry run (2026-12-01)

**Kind.** design specification written from committed records by one research sub-agent; read-only,
no run of a new tool. **Card.** `backlog/XP-20261201-sggm-delta-census`. **Full text.**
[`SPEC.md`](SPEC.md) (1,323 lines: definition, data sources, coverage, Rust bin design, checks).

## The definition, corrected

In every committed definition found, delta is a **fraction**, not an exponent: the fraction of
group labels constrained by the SGGM operation (ePrint 2026/384, Def. 3.1 as recorded in
`research/lit2026_w3_ggm_audit_20261011/README.md:40-42`), or the measured fraction
`f = relations/attempts`; the operative bound is `delta = max(delta_capacity, f)` with
`delta_capacity = min(1, h·Σ_{j=1..m} C(B+j−1,j)/N)`. `1/delta` is the SGGM group-operation
coefficient compared with `sqrt(N)`: an arm with `1/delta > sqrt(N)` has no exponent-level
advantage over rho in that model, because `min(sqrt(N), 1/delta) = sqrt(N)`. The card's original
phrase "decomposable-fraction exponent" has no committed definition; the exponent-shaped
`delta_exp = −ln f / ln N` is a separate descriptive field and is excluded from the kill test.

## Most of T23 already exists

`examples/lit2026_w3_ggm_audit.rs` computes `delta_used` and `inv_delta` for 208 configurations
(the 2026-10-11 audit). The proposed `sggm_census` bin is a productisation: the corrected
definition, session-record arms, an exponent field, provenance, and a `--check` mode that
regression-tests every overlapping row against
`research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json`.

## Dry run over committed records (derived by the spec author, not recomputed here)

- 122 leaderboard recipes, 116 measurable: **0 primary kills**; 44 rows sit at the `delta = 1`
  cap and 72 below it; the smallest `1/delta` is 1.0 and the largest 437.8. Nine batch rows are
  tagged `batch_secondary`.
- Of six direct-record session arms, **five are killed**: `ic-p20-glv` and all four
  `koblitz17-algebraic` arms; `ic-p20-abscissa` is permissive.
- Independent check: `records.jsonl` and `data.json` both give 22,946 attempts and 82 relations
  for `ic-p20-abscissa` after excluding warmups; the hand calculation gives
  `delta_used = 0.003812050274969`, `1/delta = 262.326`, and the `fp10` row matches the audit's
  `0.07897934386391253` / `12.66153846153846` exactly.

## What it changes

The kill test bites on small-base exploratory arms, not on the leaderboard rows, which is the
opposite of what "cheapest kill test for every IC row" suggested. The instrument is nearly built;
the remaining work is the bin itself plus the corrected definition.

## Limits

One agent's reading at `crypto` `c85b2ff` (2026-11-25) and GitHub `main` on 2026-12-02; the
dry-run numbers are derived from the committed `table.json` and were not independently
recomputed here; the census is not built.
