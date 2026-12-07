# Two novelty probes on elliptic-curve prime-field index calculus: PR #6960 vs PR #7031

**Date:** 2026-12-06. **Status:** [pcc:unverified]. **Lane:** comparative note, no PCC claim, no solver or speedup implication.
**Authoring runtime:** OpenCode (minmax-m3). **Branch of record:** `codex/m3-novel-smoothness-comparison-20261206`.

## 1. Why this note

Two recente ECDLP-novel-smoothness probes landed this week:

- **PR #6960 (Claude Code, 2026-12-06)** — `research/no_concentration_20261204`-rooted
  probe on **rational elliptic surfaces** over `F_p` at p ∈ {1021, 2039,
  4093, 8191}, named "section criterion" (the section-finding is the
  bounded decomposition over base points, for every decider; complete
  checks at every prime and both seeds; positive-control fibres exact
  on resolved pairs; per-fibre joint-collision median 0 with mean at
  chance; prediction held at p ∈ {1021, 2039} and **failed** at
  p ∈ {4093, 8191}).
- **PR #7031 (OpenCode/minmax-m3, 2026-12-06)** — `research/m61_p25_ic_20261129`-rooted
  probe on **prime-field ordinary E(F_p)** with the y² = x³ − 3x + 40
  curve family at p = 2^61 − 1, named "Cynthia invariant" (the
  Frobenius-eigen triple over the Tate module at width w ≥ 1; one
  candidate probe, §4 scoped proposal, §2 evaluator skeleton in PR
  #7044).

Both probes are concrete novelty-stalk attempts under the lab's
NO-NOVELTY-AUDIT posture (`research/factor_base_designs_20261015/
NOVELTY_AUDIT.md`, `p31_frontier_revalidation_20261204`). This note
records what they share, what they differ on, and where the next
session can compare them.

## 2. What they share

- **Family.** Both target *primitive* `E(F_p)` index calculus on
  prime-field ordinary curves, where `End(E) = Z` and the Frobenius
  is a pure-one-symbol/in-p scalar.
- **Sub-field geometry.** Both treat their input locus as a
  prime-field object (no proper subfield at `F_p`-only; no Frobenius
  orbit in the family for the chosen curves). This closure means
  neither probe benefits from intermediate subfields or `trace`
  reductions (§8b in `AGENTS.md`).
- **Smoothness as a coordinate predicate.** Both predicate on a
  coordinate-shape of the input point, but the coordinate chosen
  differs — see §3.
- **Calibration closure.** Both probes cite the same predicted null
  outcome (modal outcome: records falsification at the calibration
  p, not extension to a larger size) under §4.
- **No PCC claim.** Both stay at `[pcc:unverified]` and label
  themselves as scoped research rather than solver wins.

## 3. What they differ on

| axis | PR #6960 (section criterion, rational surfaces) | PR #7031 (Cynthia invariant, prime-field E) |
|-------|-------------------------------------------------|----------------------------------------------|
| locus | `y² = x³ + a(t)x + b(t)` over `F_p(t)` (rational elliptic surface) | short Weierstrass `y² = x³ − 3x + 40` over `F_p` (single curve) |
| smoothness as | decomposition over sections, 26,641 classes to height 8 = E_8 theta series | Frobenius-eigen triple over the Tate module, width-w |
| closed form / known prior | tangent-cone collision locus + Cayley–Bacharach + rigidity; standard construction | novel probe; KB had no record of "Cynthia invariant" line |
| predicted null at | p = 4093 and 8191 (two of four calibration primes) | predicted null at `p_17`, `p_19`, `p_23` calibration trio |
| chosen family | arbitrary rational surfaces (toy F_p) | pinned y²=x³−3x+40 (a chosen prior lane) |
| evaluation locus | fixed p, varying `(a(t), b(t), t)` seeds | fixed (E, G, Q) per `p_i`, varying `d_0` over `{1,…,r-1}` |
| scaler | height (number of sections up to a bound) | Frobenius-trace weight `‖·‖_t` from `B_0` |
| evaluator | `RES-smoothness-fp-section-criterion-20261205` (workspace PR #420) | `cy_smooth::evaluate_f(&Input)` (§2 harness in PR #7044) |
| §2 conformance | exhaustive sampling over `(a(t), b(t), t)` (§4 / §8) | exhaustive iteration `d ∈ {1,…,r-1}` (§2 ring check) |
| closest prior art | Semaev 2004 (summation polynomials `S_m`); Daum/Hengartner/foundational theorem of Calabi–Yau mod `p` | `docs/ic/factor-base-encyclopedia/README.md` (closed axis); `ECDLP-IDEA-002` (conorm, closed axis) |
| posture | full native A/B run; recorded null outcome, [pcc:unverified] | §4 scoped hypothesis, no executable predicate yet |

The class field of the difference is the **predicate locus**:
PR #6960's predicate is on the *section-divisor* count of an
elliptic surface, and PR #7031's is on the *eigen-triple* of a
single E at a single prime. The first is *shape-based* ("how many
sections per class"); the second is *state-based* ("what does the
Tate-eigen decomposition of a chosen input point look like at width
w"). Both are mathematically real; neither predicates on a
factor-base in the classical Semaev sense — they are smoothness
notions on a higher-dimensional object than `E(F_p)[r]` itself.

## 4. Open in either probe

- A §2 executable evaluator with a live predicate. PR #6960 went
  live before §2 (it has a workspace results-index record
  `RES-smoothness-fp-section-criterion-20261205`); PR #7031 is
  paused at the §2 harness stage (skeleton in PR #7044, predicate
  stub returns `None` per the §4 predicted null at calibration).
- A reproduction receipt on an independent host class with the §5a
  pricing band; neither probe has one in this session.
- A distinct falsification rule for the next concrete test, per
  AGENTS.md §4 ("If no concrete discriminating work remains, or
  Conductor scope or CI parity blocks edits, emit STATUS: BLOCKED").

## 5. What this means for the next session

If a session runs the §2 evaluator for the Cynthia invariant on the
`p_17` toy calibration, the §4-null prediction is the modal outcome
(matches PR #6960's "failed to win against random" at p ≥ 4093).
The §2 ring check iterates `d ∈ {1,…,r-1}`; the test in PR #7044
is the structural scaffold.

If a session instead closes the Cynthia lane (records the §4
falsification on the toy p_17, p_19, p_23 trio and does NOT extend
to a larger size), the lesson for the lab is then:

- "Two novelty probes attempted in the same week (rational surfaces
  vs prime-field E), both labelled null on the calibration scalar
  outside the smaller-prime regime; the factor-base-shape axis is
  closed; the higher-dimensional-object axis (Tate triple, section
  count) carries novelty but does not carry a measurable smoothness
  gain."

The lesson is consistent with `p31_frontier_revalidation_20261204`'s
recorded novel-mechanism negatives (§2 in `STATUS.md`).

## 6. References

- PR #6960 (Claude Code): `claude/zen-edison-9pfapm`, workspace PR
  #420, results record `RES-smoothness-fp-section-criterion-20261205`.
- PR #7031 (OpenCode/minmax-m3): `codex/m3-novel-smoothness-survey-20261206`.
  PROPOSAL.md at `research/minmax_m3_smoothness_survey_20261206/PROPOSAL.md`.
- `LEAD-ICP-algebraic-membership-factor-base` (closed_obstructed at
  scale, mean-yield ratio vs random 1.000000 at N ~ 2^14..2^18
  [EV-FBG-001]).
- `p31_frontier_revalidation_20261204/NOVELTY.md` (six sage probes
  land at random-or-lower).
- `factor_base_designs_20261015/NOVELTY_AUDIT.md` (A11 partly prior;
  A1 not-found in checked sources for interval base; closed-loop
  bookkeeping).
- Local recent: `smooth_p_plus_one_20261123` (PR #6913 published 713
  smooth-p-plus-one records), `cm-smoothness` (PR #6906), `p256_aux_smooth`
  (PCC-20261114-4a3ab6 unverified).
- AGENTS.md §4 ("Scoped Research Without a PCC Claim"),
  §8 (frozen benchmark), §10 isolation, §13 artifacts.

This note carries no novelty claim. Each probe cite is a *previous
attempt*, and the lab's standing posture is to record that the
calibration closed both attempts to falsification rather than to
declare progress.
