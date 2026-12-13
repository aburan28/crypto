# Resume: crypto @ claude/p-plus-1-ecdlp-smoothness-od82cf (PDP cold-mechanism cross-unit winner, PR #8038)

<!-- Written for a fresh session with none of this conversation. The p+1
     smoothness effort this branch previously carried landed in PR #8030
     (merged 2026-12-13); this note describes the effort that followed it. -->

## Goal
Pinned goal (PDP cold-mechanism scaling). Close the gap PR #7923 left open: its
density-1 cold winner is "unresolved across units" because the both-lazy arm's
`r_seen` membership is a linear scan charged in full (23M-427M point comparisons
per median query) while its rival arms look membership up in a `BTreeMap`, which
charges nothing (full split reports exactly 3 comparisons per median query at
every rung while its left table grows from 60,936 to 227,528 states). Price
membership the same way for every arm and report what survives.

## Lead / hypothesis
Two separable defects: D1 implementation (the linear scan) and D2 accounting
(unpriced `BTreeMap` membership). Under commensurate charging the comparison-unit
inversion is predicted to disappear (P3, P4) with the witness and the arithmetic
unchanged (P1, P2), which is what makes the change bookkeeping and not mechanism.

## Spec
`research/pdp_cold_unit_resolution_20261213/PROTOCOL.md`, frozen at 07eac45b7c
before any measurement code existed. Instrument `native/` (Rust): `ChargedSet`
(open addressing, first-wins, every comparison counted), `lazy_both_query_charged`,
`split_query_charged`. Baseline arms are the merged crate's own functions, reached
by a path dependency on `research/prime_pdp_cold_scaling_bigger_20261212/native`,
never a copy.

## State (2026-12-13, work landed)
PR #8038 is ready for review with auto-merge on (head 99eab0eda7); workspace PR #750
merged with the results record RES-pdp-cold-unit-resolution-20261213. ACTIVE ticked,
session log written, lessons recorded (L-682a7ee2b015, L-5201e7ca3938, O-f4c27c2d832a).
Measured 2^24 and 2^26 at multiplier 4 (primary, replicate, A/A) and the multiplier-2
cell: all controls hold, P3 and P4 hold, P5 fails as the units still disagree, and the
cross-unit gap falls from the published 7.8e6x to 1.79x (2^24) and 2.50x (2^26).
Outstanding: the 2^28 rung only, recorded as gap G1 in records/GAPS.md, with its curve
discovery still enumerating in the background.

## Earlier state
PR #8038 open (draft; ACTIVE line committed alone first). Protocol frozen and
committed. Crate builds, 4/4 tests pass, including the two equivalence tests
(charged arms reproduce the merged arms' witness and arithmetic on a toy cell).
Curve discovery at p=16777259 takes 146 s and returns a=3, b=7, order=16773749,
which matches PR #7923's receipt exactly.

## Runs in flight
None. Measurement runs from the built binary
(`native/target/release/pdp-cold-unit-resolution run ...`), foreground where it
fits the command cap, otherwise backgrounded with the hook's documented
`CHECKPOINT_SKIP=` bypass (the S3 checkpoint push cannot succeed in this
container: upload token expired 2026-11-12, no AWS identity).

## Stop and success conditions
Done when: the ladder cells that are feasible are measured with P1-P5 decided,
every infeasible cell recorded as a named gap with the exact resource that broke,
records committed with SHA256SUMS, NOTE/REPORT + figures + PDF written, session
log appended, ACTIVE line ticked, PR #8038 ready with the run report
(rh1-f33478c69ab0e9c4, claude-opus-5, medium), and a workspace results record.
Blocker to record: S3 checkpoint push impossible here.

## Next steps
1. Watch PR #8038 to merge; fix any CI failure or review it causes.
2. If the 2^28 curve lands (append its (p, a, b, order) line to records/curves.csv),
   run the three multiplier-4 passes at p = 268435459, rerun figures/analyze.py and
   figures/make_figures.py, and update REPORT.md and records/GAPS.md G1. That is a
   follow-up PR if #8038 has already merged; no conclusion depends on it.
3. Nothing else is outstanding for this effort.
