# The rho arm: distance remaining to rho at the k-SUM round's sizes

Frozen 2026-12-10, before the run. Follow-up to the binding record
`research/oracle_arity_bridge_20261210/BINDING.md` (PR #7642, merged
`90ab6ef5f8`), whose named next step is the rho arm: the sub-rho
comparison that would advance the lead's open bridge from "verified
candidate, complete charged cost" to the lead's full discriminator. Task
line: the leads-triage follow-up; conductor lease under the triage task.

## 1. Question

The D-table route's measured cost law (setup ≈ B⁴/2 + sublinear walks,
six-size fit 0.5692 ≈ 4/7) beats the incumbent IC decomposition baseline
(fullprobe 2SUM) by 6.98×–21.87× in-batch and reaches the ledger's 44-bit
frontier rung with 26.9×–31.4× fewer adds (cross-study, labelled) — but
its exponent 4/7 is above rho's 1/2, so it is NOT sub-rho and the ratio to
rho grows with size. This arm measures that distance at the round's sizes:
the counted group operations of rho versus the D-table's counted cold adds
**on identical instances** (same curves, same fixture targets, same
d_true; the generator/target agree up to the engines' sign convention,
which leaves the DLP solution invariant — the sidecar check pins it).

## 2. Frozen inputs

- Curves: the round's six L1-family curves (`L1_CURVES` of
  `examples/prime_ksum_dtable.rs`; the 44-bit anchor via the ladder
  fallback b=95, prime order n = 17592192476281).
- Targets: the round's v1 fixture seeds — the frozen manifest
  `research/ksum_oracle_round_20261209/seed-manifest.json` (frozen
  2026-12-09 before any solve run). The rho arm introduces no new seeds;
  d_true = splitmix64(fixture) mod (r−1) + 1 and Q = [d_true]G are the
  same per-cell targets the D-table cells solved (rep 1–3).
- Generator: the first x ≥ 2 that lifts (the round's convention), built
  under `prime_fast::FastCurve::lift_x` (same curve equation and lifting
  convention as the round's engine; the y-sign convention differs, which
  changes G by ± — the recovered log is invariant and is checked against
  the sidecar).
- Rho RNG seed: fixed 1 (recorded; `RhoConfig::tuned(r)`'s own default).
  Rho's walk randomness is independent of the D-table's walk stream —
  different algorithms; the instance is the target.

## 3. Reference and unit

- Reference: `prime_fast::rho_parallel` with `RhoConfig::tuned(r)`
  (threads = 1, negation map, look-ahead, windowed cycle escape, stride
  starts, unlimited steps) — the wall reference named in AGENTS.md §12;
  its counted ops are 1.03× `rho.negation`'s within [0.98, 1.08]
  (`research/tuned_gae_20261020/`). The counted distance measurement uses
  this configuration and records its settings per cell.
- Unit: group additions/doublings — `total_steps` plus the complete
  `RhoOpCounts` breakdown (table build incl. the G+Q sum, initial and
  restart starts, escape doublings, collision checks). Canonicalisations,
  hashes and table lookups are unpriced per §5a on both arms: the
  D-table's cold adds likewise count group operations only (its hashing
  and lookups are unpriced too). The comparison is therefore a counted
  group-operation ratio with both arms' unpriced work named, not a
  wall-clock claim.
- Wall time: recorded per cell as a practicality note only.

## 4. Verification (per cell)

`[log]G == Q` by scalar multiplication in `FastCurve` arithmetic, and
`log == d_true` (the sidecar). The negation-map reference recovers the
logarithm up to sign (Q = ±[log]G): the harness resolves the polarity,
records it per cell (`negation_map_polarity`), and applies the literal
checks above to the resolved log. A cell that fails either check is
recorded as failed, never dropped. Rho returns no result (None) within
unlimited steps: recorded as censored/failed with the step budget.

## 5. Acceptance and stop conditions

- Success: verified recovery on all 18 cells (6 sizes × 3 reps); the
  ratio table rho_ops / D-table_cold_adds (medians of 3) is recorded per
  size. This is a distance measurement, not a claim: every prose result
  carries [pcc:unverified]; no exponent claim, no T2 promotion, no
  leaderboard row.
- The expected shape is recorded before the run: the ratio grows with
  size (rho's 1/2 against the D-table's 4/7), so the table is expected to
  show rho winning by more at 44 bit than at 24 bit — a ratio falling
  with size would falsify the round's fitted exponent and is recorded as
  such.
- Stop: rho is fast at these sizes (≈ 1.3√r operations, 5k–5.4M); no
  cap is set (max_steps = 0). A cell exceeding 30 minutes wall is killed
  and recorded as censored.

## 6. What this is not

Not a sub-rho result (the D-table is above rho's exponent at every size —
that is what this arm measures). Not a new experiment for the round's
classification (the round's ADVANCE stands on its own instances). Not a
leaderboard/benchmark row (no VALIDATION.json machinery; the numbers live
in this directory and the PR). The binding record §2.8's "rho arm unrun —
named next step" is discharged by this protocol's run, with the result
recorded in `SUMMARY.md` here.

## 7. Sources checked (KB)

No new KB queries: this arm executes the bound lead's named next step with
the round's frozen artifacts; the binding record's receipt (BINDING.md
§5) stands. kb_status at freeze: ready, revision `d47bbc48`, last_refresh
2026-11-20 (stale — noted; the work relies on committed artifacts).