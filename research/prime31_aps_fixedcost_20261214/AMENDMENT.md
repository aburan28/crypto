# APS fixed-cost lane · protocol amendment

Status: **draft, not admitted**. Amends the same-target equal-core protocol
(`../aps_parallel_equal_core_20261124/PROTOCOL.md`) with a fixed-cost
tuning lane that precedes the next equal-core comparison. No timing result
and no expenditure authorization here.

## Question

The V2 equal-core run [pcc:PCC-20261214-8277e4] lost on the registered
48-target prime31 panel: queued APS median cold wall 3.855 ms vs folded
rho 2.863 ms at four physical cores. Two follow-up measurements localized
the gap:

- Phase accounting (PHASE_ACCOUNTING_20261214): ~87% of the APS median wall
  is fixed overhead (robust intercept 3.362 ms); the S3 work phase is ~7%.
  The loss is a fixed-overhead difference, not S3 throughput.
- Source-phase measurement (SOURCE_PHASE_20261214): the V2 source path alone
  costs a median 1.093 ms — ~60% of the queued-path native fixed cost and
  about equal to rho's entire native solve. Process startup (~2 ms) is
  common to both arms and not addressable inside the cold-call protocol.

The gap to close is ~0.77-1.0 ms. Overlapping source generation with
consumption has a ~1.0 ms ceiling, but the runbook's unconditional
pair-index inversion screen (3.9-4.1x the observed pair work, ~+1.2 ms at
the measured 10.16 ns/pair slope) cancels it: naive streaming is a wash.

## Priced inputs (2026-12-14, existing modes, no code change)

1. **Uniform size sweep** (`--size-sweep`, sized-walk path with round
   resampling, 12 targets; [SIZE_SWEEP_EVIDENCE_20261214.json](SIZE_SWEEP_EVIDENCE_20261214.json)):
   all five sizes (768-3072 points/partition) solved 12/12 within their
   round caps; the small sizes pay in rounds (768: 18 total rounds vs 12)
   and pair work (6.6M vs 1.7M total pairs), not in misses. Wall medians
   bottom out near 1536-2048 points/partition. Caveat: this prices the
   size/success trade-off structure on a different path with resampling;
   the V2 queued path is single-attempt, so its success economics are the
   prototype's question, not the sweep's.
2. **Profile-shape confirmation** (`--unequal-confirm`, profile-source +
   precomp path, 24 targets, all recovered in one round;
   [UNEQUAL_CONFIRM_EVIDENCE_20261214.json](UNEQUAL_CONFIRM_EVIDENCE_20261214.json)):
   V2's `[384,384,16384]` is the **fastest shape tested** — 10.33 ms median
   vs 20.50/19.63 ms for `[256,256,32768]` and 36.02 ms for the balanced
   `[1536,1536,1536]`, which needs 14x the pair queries (271,872 vs 19,008
   median). The shape is locally tuned; changing it is not a lever. The
   untested direction is scaling the whole unequal profile down (e.g.
   `[192,192,8192]`), which trades ~0.6 ms of source cost against
   single-attempt hit probability.

## Priced levers (updated)

1. **Conditional or lazy inversion.** Ceiling ~1.0 ms; premium unknown
   until prototyped. First construction candidate.
2. **Source size.** The shape evidence says the current profile is
   well-tuned; a uniform shrink is untested in the unequal direction and
   its risk is single-attempt success (3/240 exhausted today). Secondary.
3. **Index build and verification split.** Measured without new code, from
   the committed V2 records plus `worker_reports[].worker_wall_ns`: of the
   1.825 ms native cold-wall median, ~1.09 ms is the source phase, ~0.43 ms
   the consumption span (median max-worker wall; worker sum 1.23 ms), and
   ~0.30 ms the residual prepare + verification + queue coordination. The
   residual is only ~16% of the native fixed cost — little room there. The
   overlap ceiling is correspondingly ~0.7-1.0 ms against a ~0.78 ms native
   gap: feasible but tight, so the premium of conditional inversion decides
   the lane. Caveats: the source figure is the adjacent-path panel
   measurement on a shared host, and the worker-wall span is a proxy that
   excludes queue coordination.

## Experiment sequence

1. Land this amendment with the sweep evidence. (Done in this PR.)
2. Measure the index-build vs verification split of the residual native
   fixed cost. (Done without new code: derived in lever 3 above from the
   committed V2 records and worker wall reports.)
3. Prototype the chosen lever(s) on the archived development 48 Q
   (development and replay controls only).
4. Parity and A/A controls on the modified binary, mirroring the V2
   runbook's admission steps.
5. Only if the prototype wins on development: register a new V3 held-out
   panel (registered exactly like V2, disjoint from development and V2) and
   run the full equal-core comparison under this amendment. The V2 panel
   stays closed; no V2 target is re-admitted for a tuned binary.
6. Decision rule as in the protocol: an admitted wall ratio >= 1 is a
   loss; an interval including 1 is unresolved; no crossover claim without
   complete panels, verified answers, independent replay and the frozen
   paired statistic.

## Admission requirements for any performance run

- New binary hash and a recorded source-law change (profile, inversion
  policy, anything else moved inside the thread-count contrast).
- The same four-physical-core / 2 GiB / 30 s envelope for both arms, with
  the same-host A/A control reviewed before admission.
- Frozen held-out panel, finite per-call budgets, sample size, arm
  rotation, analysis digest and stop rule before the main run.
- Preregistration as a pcc claim before the first V3 run when a speedup is
  claimed (claim tier per docs/ic/SUCCESS_CRITERIA.md).

## Stop rule

If no lever closes the gap on development, record the blocker and stop;
the V2 result stands and the equal-core question is closed for this panel.
Every timeout, failure and censored call is retained; no target is ever
replaced.
