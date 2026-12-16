# Frozen protocol: GAG presentation planning on split-graph fixtures

Version 1, frozen 2026-12-11 before any measurement run. `[pcc:unverified]`

## Question and competing hypotheses

`research/prime_field_new_leads_20261210/REPORT.md` §5: GAG/Holant-style
planning changes the polynomial/tensor presentation before elimination. The
planner chooses variable groupings, contractions and shared subexpressions
using public structural data. The useful possibility is not a new relation
distribution; it is a cheaper exact evaluator for the same decomposition
predicate and witness set. The sibling study
(`crypto-autoresearcher:research/gag_presentation_matched_20261031`,
vault-locked on this host) records a 0.110x monolithic matrix-cell ratio, a
0.308x representation-count ratio, a 0.842x linear-extension time ratio and
a 0.933x nonlinear time ratio at fixed scope `[pcc:unverified]`. Whether
that survives lifting, misses, recovery and full-chain charging is the
question.

- **H1 (planning advantage):** on identical split-graph (secant) and Semaev
  (dense) systems, the selected GAG presentation brings total chain cost —
  presentation search plus construction plus every downstream phase — to at
  most 0.90 of the monolithic incumbent throughout the pricing band, with
  identical solution sets and rank.
- **H0 (representation-only gain):** the matrix-cell reduction survives only
  as a representation count; total cost after lifting, misses and recovery
  is at or above the incumbent, or planning/representation construction
  overwhelms the solver gain. Retained as engineering, not a new ECDLP route.
- **H2 (control equivalence):** the random-presentation control with matched
  support costs the same as the selected presentation; any gain comes from
  the support change, not from planning.

This is a two-summand relation-oracle component on the merged split-graph
fixtures. It does not test higher-arity relation collection, independent-row
yield, the PKM tower, or an end-to-end comparison with Pollard rho.

## Frozen inputs

- The merged split-graph systems of PR #7713
  (`research/prime_split_graph_triangular_20261210/`): the ladder of
  `research/prime_factor_base_degree_20261031/parallel_20261031/ladder`
  under frozen seed 315; F83, F101, F127 at graph degrees 3, 4, 5; nine
  `systems.json` files; 14,040 systems; per cell the candidate, low-x and
  hash-x bases, every finite target, one dense (Semaev) system and all four
  secant sign systems. The F17 theorem fixture is development calibration,
  not part of the scientific population.
- Forbidden discovery inputs (the #7713 list, verbatim): producer pair
  references, secret scalars, precomputed target pair tables, coordinate
  cubes, saved F4 bases. The planner reads only public curve, target,
  factor-base, graph and polynomial fields of `systems.json`; it reads
  `expected_roots` only after constructing a target's roots, for exact
  comparison.
- Growing sizes: at least four field sizes beyond the fixed fixture, frozen
  at run time with the same ladder generator; one-system planning measured
  separately from reused planning, with the number of targets sharing setup
  stated.

## Mechanism and access status at freeze

- The GAG planner implementation lives in the vault-locked sibling study
  (`gag_presentation_matched_20261031`) and the atlas lead
  `LEAD-ICE-gag-contraction-planner`; both are VLT1 ciphertext on this host
  (vault locked, no KEY). The implementer must unlock the vault or
  reconstruct the planner from the primary source (Gao–Shaikh–Kissinger;
  Springer paywall was an acquisition gate per the 2026-11-01 log). This is
  recorded as an access blocker, not silently worked around.
- Corrections adopted (2026-11-01 session log): GAG semantic completeness is
  not a complexity lower bound; the Cai–Chen tractability test is the
  three-condition Block Orthogonality / Mal'tsev / Type Partition
  dichotomy, not simply affine support.

## Arms (identical systems, targets and solver backend)

1. **Monolithic incumbent:** the merged split-graph triangular extractor
   (#7713) on the secant systems; the same-base dense extractor on the
   Semaev systems.
2. **Selected GAG presentation:** the planner's chosen presentation, charged
   in full.
3. **Random-presentation control:** a random presentation with matched
   support size, charged in full.

## Semantic bridge (machine-checked, both directions)

- **Lift:** every candidate solution of the presented system is evaluated on
  the original system exactly in F_p; zero violations.
- **Representability:** every original witness (the fixture's
  `expected_roots`, read after construction) is represented by at least one
  candidate of the presented system.
- **Identity:** identical solution sets per cell (root-set equality) and
  identical independent rank under both presentations.
- **No secrets:** the planner input digest excludes every secret field; a
  mutation control plants a secret into the planner input and must change
  the digest.

## Full-chain instrumentation (per cell, per arm)

Presentation search time and node count; tensor/network construction (cells,
bytes); all X-coordinate candidates; failed searches; lift enumeration;
triangular recovery; sign recovery; exact relation checks; independent rank;
the #7713 discovery tuple (candidates, indexed lookups/inversions, additions,
multiplications); matrix-cell ratio and representation count against the
incumbent; wall and CPU time at the stated isolation. Every phase cost is
charged; none is netted out.

## Gates

- **Structural gate:** identical solution sets and rank; no target-secret or
  planted-index planner input; total candidate/reference cost at most 0.90
  throughout the §5a pricing band (w = 0, 0.1, 1 GAE, plus the calibrated
  weight where one exists), the reference being the monolithic incumbent
  arm.
- **Kill criteria (REPORT.md §5, verbatim):** the 0.110x cell reduction
  disappears after lifting and misses; planning or representation
  construction overwhelms the solver gain; semantic conversion introduces
  extra fibers whose enumeration restores the incumbent cost; or only
  wall-clock constants move while total relation/query complexity is
  unchanged — in the last case retain the result as engineering, not as a
  new ECDLP route.
- An exponent discussion additionally requires the presentation-search and
  witness-recovery growth laws over the growing sizes, and only when the
  structural gate passes.

## Resources and seeds

- Local backend, one logical CPU per timed cell (the #7713 admission); the
  host is shared — no overlap with heavy compiles or the PKM-tower cells
  (the 2026-12-11 OOM lesson).
- Seed manifest frozen before any run: ladder seed 315 (fixture), planner
  search seed, control permutation seed, per-size target seeds; every logical
  random stream recorded (experiment-seeds policy).
- Counted operations are the metric; wall time is a practicality note.
  Cross-arm ratios use S = total operations / sqrt(n) with the same unit
  vocabulary and the §5a band.

## Sources checked (KB)

- research-kb rev d47bbc48 (refresh 2026-11-20, stale by three weeks;
  recorded): queries "GAG presentation planning Holant", "Gao Shaikh Kissinger
  Holant contraction planar", "holant problem complexity holographic",
  "contraction planner graph tensor network ECDLP presentation",
  "LEAD-ICP-split-graph-secant-presentation" — 0 hits (the lead and sibling
  are VLT1 vault ciphertext, not indexed as text).
- Repository: `research/prime_field_new_leads_20261210/REPORT.md` §5;
  `research/prime_split_graph_triangular_20261210/{PROTOCOL.md,protocol.json,REPORT.md}`
  (merged PR #7713); `docs/session-logs/2026-11-01.md` (the GAG atlas rows,
  the Cai–Chen correction, the paper-acquisition gate);
  `docs/ic/graph-algorithms/report.typ` (catalog context).