# Close the 2^52 density at the full 400M budget

Task T-672, 2026-12-13. PR #8089. Recursive follow-up of T-671 (PR #8088).

## Design

Per-target fresh processes (LADDER_TARGET + LADDER_MERGE) at the 400M-step
phase-1 budget for all 10 targets of the 2^52 rung (p=4503599627370517,
b=32764); the merge assembles the rung JSON. The lean scanned-right history
(one HashMap<Pt, u64>, packed indices) keeps each process near ~19GB.

Verification (declared before running): (1) density 1.00 with every witness
re-checked by exact group law; (2) per-target adds identical to the 200M run
for the phase-1 targets; (3) 20/20 tests.

## Measurements (group-addition units, `[pcc:unverified]`)

| target | found | adds | matches 200M run |
|---|---|---|---|
| 0 | yes | 251380793 | identical |
| 1 | yes | 544418711 | identical |
| 2 | yes | 475403318 | identical |
| 3 | yes | 83473383 | identical |
| 4 | yes | 153241051 | identical |
| 5 | yes | 394314509 | identical |
| 6 | yes | 717223835 | new (was the missed target) |
| 7 | yes | 363945931 | identical |
| 8 | yes | 379127814 | identical |
| 9 | yes | 242330554 | identical |

**Density 1.00** (10/10), every witness re-checked by exact group law; the
merge reports verified true and median adds 379127814. All nine phase-1
targets are bit-identical to the 200M run -- the budget change moved only
the missed target, exactly as declared. Target 6's 717223835 adds match the
isolated 400M measurement of PR #8088.

## Decision

The 2^52 density is closed at 1.00 with a stable phase-1 path. Class:
engineering [pcc:unverified] -- a budget change plus process structure; no
new mechanism. The frontier question moves to 2^56: the phase-1 budget must
scale with the group, and the phase-2 rebuild (~1.9G states even lean) is
infeasible, so the next rung is a phase-1 density measurement with named
gaps, as at 2^52.

## Caveats

- Group-addition units; wall times from the run markers are practicality
  notes, not the metric.
- Deterministic at fixed budget; per-target JSONL + merge structure as in
  PR #8087.

## Reproduction

```
cd research/prime_pdp_252_closure_20261213/native
for t in 0..9: LADDER_RUNG=0 LADDER_TARGET=$t PHASE1_BUDGET=400000000 cargo run --release
LADDER_MERGE=1 cargo run --release   # writes raw-result-lean.json
```
