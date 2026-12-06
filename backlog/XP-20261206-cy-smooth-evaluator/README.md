# XP-20261206-cy-smooth-evaluator

This backlog card formalises the queue behind the §2 evaluator named
in PROPOSAL.md §8 of the cy_smooth proposal (PR #7031, MERGED) and
in item 1 of FOLLOWUP.md of the proposal's follow-up index (PR
#7037, MERGED).

## What it asks

Does the cynthia-invariant triple predicate
`(cynthia(P) : (φ(P)(α mod 2^w), φ(P)(β mod 2^w), x(P) mod p))`
return a higher smooth fraction than a random-base control on the toy
p_17, p_19, p_23 calibration trio for the y² = x³ − 3x + 40
prime-field E(F_p) family at the chosen B = 2^17 sized dictionary,
under

```
|µ_cynthia − µ_random| ≤ c · 1/√B + ε
```

with c = 2 and ε = 0.05 (PROPOSAL.md §4)?

The §4 Scoped Research Without a PCC Claim posture (AGENTS.md)
predicts the modal outcome is null. The card's decision value:
a genuine cynthia smoothness gain opens the lane under the lead
atlas; a null outcome at the calibration only closes it.

## State

- PR #7031 (proposal, MERGED) — the §4 null prediction,
  falsifiable boundary, cost ledger (§6), reproducibility
  contract (§5).
- PR #7037 (FOLLOWUP.md index, MERGED) — items 1–5 of next-session
  work.
- PR #7044 (Rust §2 harness, src/bin/cy_smooth.rs, MERGED) —
  CSV input, JSON verdict, three unit tests on the canonical
  p_127 toy fixture (y² = x³ + x + 7, r=109, G=(1,3),
  Q_target=(11,98), B_0=16). The predicate body is a stub
  returning Verdict::None.
- PR #7046 (comparative note vs PR #6960, MERGED) — establishes
  the lab's posture on "two probes, two nulls" for the lesson
  index.

The status below is `blocked` because the §2 harness cannot
produce a PCC-* claim until the live cynthia-tower arithmetic
lands and re-records the every-nonzero-scalar unit test against
an expected per-d verdict table.

## What the next session must do

1. Implement the live cynthia-tower arithmetic in
   `src/bin/cy_smooth.rs::evaluate_f(&Input) -> Verdict`:
   Frobenius-eigen triple over the Tate module at width w ≥ 1,
   on the curves listed in PROPOSAL.md §3, with the false-positive
   bound B_0.
2. Re-record `every_nonzero_scalar_evaluates` to assert a per-d
   expected-output table (NOT a uniform verdict), so an uneven
   verdict distribution across `d ∈ {1, …, r-1}` becomes the §2
   conformance check.
3. Land a frozen seed manifest at
   `research/minmax_m3_smoothness_survey_20261206/seed_manifest.toml`
   per `research/experiment-seeds.md`
   (`isogeny-labs/experiment-seeds/v1`): eight seeds per call
   site, two held out as the validation pair, one A/A-validated
   seed each. Preserve failed seeds.
4. Run the §2 evaluator on the canonical toy p_127 fixture,
   then on the calibration trio p_17, p_19, p_23 at B = 2^17.
   Charge every phase in the §5a priced band (setup, query,
   witness, rank, target descent); report the µ̂_cynthia vs
   µ̂_random statistic.
5. If the calibration null holds, record falsification in the
   proposal's open-threads ledger; **do NOT** extend to a larger
   p_i (mirroring the PR #6960 lesson). If the calibration gain
   holds, file a separate follow-up proposal to apply the same
   predicate to the next-tier p_41 and p_53 trio on the same
   y² = x³ − 3x + 40 family.

## Resources and accounting

Per `resources` in `card.json`, the planned footprint matches the
§8 / §5a priced ledger from PROPOSAL.md §6. Costs are bounded at
the calibration class; AGENTS.md §5 bands (0, 0.1, 1 GAE plus a
calibrated `w_cal`) are charged against the same arm.

## Ledger and traceability

| item | where |
|---|---|
| PROPOSAL.md | `research/minmax_m3_smoothness_survey_20261206/PROPOSAL.md` |
| FOLLOWUP.md | `research/minmax_m3_smoothness_survey_20261206/FOLLOWUP.md` |
| comparative note | `research/novel_smoothness_k3_vs_section_20261206/README.md` |
| §2 harness | `src/bin/cy_smooth.rs` |
| cargo entry | `Cargo.toml` `[[bin]] name = "cy_smooth"` |
| precedent lead | `LEAD-ICP-algebraic-membership-factor-base` (closed_obstructed) |
| precedent audit | `research/factor_base_designs_20261015/NOVELTY_AUDIT.md` |
| precedent null | `research/p31_frontier_revalidation_20261204/NOVELTY.md` |
| sibling novelty | `research/smooth_p_plus_one_20261123/REPORT.md` (PR #6913, 713 records published) |
| calibration policy | `proposals/research/experiment-seeds.md` (`isogeny-labs/experiment-seeds/v1`) |
| status | this `XP-20261206-cy-smooth-evaluator/card.json` |

## Notes for `backlog validate`

- The cross-card dependencies (`blocked_on`: pr:7044, xp:,
  branch:, note:) describe concrete prereqs the next session
  verifies before promoting the card to `ready`.
- The card's `cairn.mode` is `objective`: the calibration trio is
  an objective-mode scan, not a lab lease.
- The repo's `cargo build --release --bin cy_smooth` requires
  Rust 1.98 (lab pin); the runtime's 1.93.1 toolchain was the
  blocker for local `cargo check`, recorded in the session log.
  CI is authoritative.
